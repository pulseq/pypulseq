"""The order of the readout lines of a sequence: Pulseq labels to mr2 acquisition indices.

`ReadoutLayout` sorts the acquisitions (readout lines) of a sequence by their labels into mr2's
`(other, coils, k2, k1, k0)`, for simulated data and for trajectories alike.
"""

from __future__ import annotations

import itertools
import math
from collections.abc import Callable, Mapping
from functools import cached_property
from typing import TYPE_CHECKING

import ismrmrd
import numpy as np
import torch
from mr2.data import AcqIdx, AcqInfo, KHeader, KTrajectory, SpatialDimension
from mr2.data.acq_filters import DEFAULT_IGNORE_FLAGS, is_image_acquisition
from mr2.data.enums import AcqFlags
from mr2.data.KData import KDIM_SORT_LABELS, OTHER_LABELS

from mr1._warn import warn

if TYPE_CHECKING:
    from mr1.seq.sequence import Block, Sequence

ACQ_IDX_FIELDS = {
    'LIN': 'k1',
    'PAR': 'k2',
    'AVG': 'average',
    'SLC': 'slice',
    'ECO': 'contrast',
    'PHS': 'phase',
    'REP': 'repetition',
    'SET': 'set',
    'SEG': 'segment',
}
"""Pulseq counters and the `mr2.data.AcqIdx` fields they become."""

ACQ_FLAGS = {
    'NAV': AcqFlags.ACQ_IS_NAVIGATION_DATA,
    'REV': AcqFlags.ACQ_IS_REVERSE,
    'NOISE': AcqFlags.ACQ_IS_NOISE_MEASUREMENT,
    'REF': AcqFlags.ACQ_IS_PARALLEL_CALIBRATION,
}
"""Pulseq flags and the ISMRMRD acquisition flags they become, as KomaMRI does; ``REF`` with ``IMA`` is
``ACQ_IS_PARALLEL_CALIBRATION_AND_IMAGING``. Other labels do not reach the simulation."""

AcquisitionFilter = Callable[[ismrmrd.Acquisition], bool]
"""Decides from its flags and indices whether an acquisition belongs in `KData`, as in `mr2.data.KData.from_file`."""


def label_values(blocks: Sequence | list[Block], acquisitions: list[int]) -> dict[str, torch.Tensor]:
    """Replay the label operations; get the labels at the given blocks.

    Returns the counters of `ACQ_IDX_FIELDS` by AcqIdx name and, if any flag of `ACQ_FLAGS` is used,
    the ISMRMRD acquisition flags as ``'flags'``.
    """
    names = {*ACQ_IDX_FIELDS, *ACQ_FLAGS, 'IMA'}
    used = {label.label for block in blocks for label in block.labels if label.label in names}
    state = dict.fromkeys(used, 0)
    wanted, values = set(acquisitions), {}
    for i, block in enumerate(blocks):
        for label in block.labels:
            if label.label in used:
                state[label.label] = label.value if label.operation == 'SET' else state[label.label] + label.value
        if i in wanted:
            values[i] = dict(state)
    labels = {
        ACQ_IDX_FIELDS[name]: torch.tensor([values[i][name] for i in acquisitions])
        for name in sorted(used & ACQ_IDX_FIELDS.keys())
    }
    if used & ACQ_FLAGS.keys():
        labels['flags'] = torch.tensor([_flags(values[i]) for i in acquisitions])
    return labels


def _flags(state: Mapping[str, int]) -> int:
    """Get the ISMRMRD flags of a label state."""
    flags = AcqFlags.ACQ_NO_FLAG
    for name, flag in ACQ_FLAGS.items():
        if state.get(name):
            flags |= flag
    if state.get('REF') and state.get('IMA'):
        flags ^= AcqFlags.ACQ_IS_PARALLEL_CALIBRATION | AcqFlags.ACQ_IS_PARALLEL_CALIBRATION_AND_IMAGING
    return flags.value


def _accepts(criterion: AcquisitionFilter, labels: Mapping[str, torch.Tensor], n: int) -> list[bool]:
    """Apply an mr2 acquisition filter to `n` acquisitions with these labels."""
    if criterion is is_image_acquisition:
        if 'flags' not in labels:
            return [True] * n
        return (labels['flags'].bitwise_and(DEFAULT_IGNORE_FLAGS.value) == 0).tolist()
    fields = {'k1': 'kspace_encode_step_1', 'k2': 'kspace_encode_step_2'}
    accepted = []
    for i in range(n):
        acquisition = ismrmrd.Acquisition()
        for name, value in labels.items():
            if name == 'flags':
                acquisition.flags = int(value[i])
            else:
                setattr(acquisition.idx, fields.get(name, name), int(value[i]))  # ty: ignore[missing-attribute]
        accepted.append(bool(criterion(acquisition)))
    return accepted


GRID_TOLERANCE = 1e-2
"""How far a trajectory sample [encoding grid units] may lie beyond a grid boundary, e.g. on a ramp."""


def encoding_matrix(trajectory: KTrajectory) -> SpatialDimension[int]:
    """Get the matrix a trajectory encodes on its grid: per axis, the smallest grid covering every sample.

    Only k-space coverage counts, so readout oversampling, line counts and readout lengths do not.
    For integer (Cartesian) axes, the size covers ``round(k) + M // 2`` in ``[0, M - 1]`` (even for
    FFT-centered ranges like ``-N//2 .. N//2 - 1``).
    """
    matrix = []
    for k in (trajectory.kz, trajectory.ky, trajectory.kx):
        k = k.detach().double()
        if torch.allclose(k, k.round(), atol=GRID_TOLERANCE):
            lo, hi = round(float(k.min())), round(float(k.max()))
            size = max(1, -2 * lo, 2 * hi + 1)
        else:
            size = max(1, 2 * math.ceil(float(k.abs().max()) - GRID_TOLERANCE))
        matrix.append(size)
    return SpatialDimension(*matrix)


class ReadoutLayout:
    """Sorts the acquisitions (readout lines) that pass a filter by their labels into `(other, coils, k2, k1, k0)`.

    Acquisitions of different lengths cannot be stacked; then all samples form one line.
    """

    def __init__(
        self,
        sizes: tuple[int, ...],
        labels: Mapping[str, torch.Tensor],
        encoding_fov: SpatialDimension[float],
        acquisition_filter_criterion: AcquisitionFilter | None = is_image_acquisition,
        acq_info: Mapping[str, torch.Tensor] | None = None,
    ) -> None:
        """Initialize the layout.

        Parameters
        ----------
        sizes
            Number of samples of each acquisition, in time order.
        labels
            Labels of each acquisition, see `label_values`.
        encoding_fov
            Encoding field of view [m].
        acquisition_filter_criterion
            Which acquisitions to include, as in `mr2.data.KData.from_file`; None for all.
        acq_info
            Further fields of `mr2.data.AcqInfo` of each acquisition, e.g. ``acquisition_time_stamp`` [s].
        """
        if not sizes:
            raise ValueError('The sequence has no ADC samples after its first RF pulse')
        self.sizes, self.labels, self.encoding_fov = sizes, dict(labels), encoding_fov
        self.criterion = acquisition_filter_criterion
        self.selection: torch.Tensor | None = None
        """Indices of the samples of the accepted acquisitions, or None for all."""
        if acquisition_filter_criterion is not None:
            accepted = _accepts(acquisition_filter_criterion, labels, len(sizes))
            if not any(accepted):
                raise ValueError('No acquisition passes acquisition_filter_criterion')
            if not all(accepted):
                starts = [0, *itertools.accumulate(sizes)]
                kept = [i for i, a in enumerate(accepted) if a]
                self.selection = torch.cat([torch.arange(starts[i], starts[i + 1]) for i in kept])
                sizes = tuple(sizes[i] for i in kept)
                labels = {name: value[kept] for name, value in labels.items()}
                acq_info = None if acq_info is None else {name: value[kept] for name, value in acq_info.items()}
        uniform = len(set(sizes)) == 1
        self.samples = sizes[0] if uniform else sum(sizes)
        self.order: np.ndarray | None = None
        """Acquisition of each line `(other, k2, k1)`, or None if all samples form one line."""
        if not uniform:
            warn(
                f'Acquisitions have different lengths {sorted(set(sizes))}; all samples form one line without labels. '
                'Simulate acquisitions of different lengths (e.g. navigators) separately.'
            )
            return
        # Plain arrays, and the header only on demand: this also runs inside `torch.func` transforms, where
        # mr2's data classes cannot be created.
        lines = len(sizes)
        idx = {name: np.asarray(value.tolist(), dtype=np.int64) for name, value in labels.items() if name != 'flags'}
        idx.setdefault('k1', np.arange(lines))
        self._idx = idx
        self._flags = np.asarray(labels['flags'].tolist()) if 'flags' in labels else np.zeros(lines, dtype=np.int64)
        self._info = dict(acq_info or {})
        # As `mr2.data.KData.reshape_by_idx`: k2 and k1 if every combination of the other labels (and k2) has
        # the same number of lines; sorted by k1, then k2, then the other labels. Unlike there, combinations
        # of the other labels with different numbers of lines never split into k2 and k1.
        zero = np.zeros(lines, dtype=np.int64)
        other = np.stack([idx.get(name, zero) for name in OTHER_LABELS])
        per_other = np.unique(np.unique(other, axis=1, return_counts=True)[1])
        with_k2 = np.concatenate((other, idx.get('k2', zero)[None]))
        per_other_and_k2 = np.unique(np.unique(with_k2, axis=1, return_counts=True)[1])
        if len(per_other) == 1 and len(per_other_and_k2) == 1:
            n_k1 = int(per_other_and_k2[0])
            n_k2 = int(per_other[0]) // n_k1
        elif len(per_other) == 1:
            n_k2, n_k1 = int(per_other[0]), 1
        else:
            warn(f'Combinations of the labels {"/".join(OTHER_LABELS)} have different numbers of lines; lines stay 1D')
            n_k2 = n_k1 = 1
        self.order = np.lexsort([idx.get(name, zero) for name in KDIM_SORT_LABELS]).reshape(-1, n_k2, n_k1)

    @cached_property
    def header(self) -> KHeader:
        """Header of the sorted data; its matrices are placeholders, see `encoding_matrix`."""
        fov = self.encoding_fov
        lines = 1 if self.order is None else self.order.size
        matrix = SpatialDimension(1, lines, self.samples)
        header = KHeader(recon_matrix=matrix, encoding_matrix=matrix, recon_fov=fov, encoding_fov=fov)
        if self.order is None:
            return header
        order = self.order

        def sort(values: np.ndarray | torch.Tensor) -> torch.Tensor:
            """Sort values of each acquisition into `(other, coils, k2, k1, k0)`."""
            return torch.as_tensor(values).cpu()[torch.as_tensor(order)][:, None, :, :, None]

        idx = AcqIdx(**{name: sort(value) for name, value in self._idx.items()})
        info = {name: sort(value) for name, value in self._info.items()}
        header.acq_info = AcqInfo(idx=idx, flags=sort(self._flags), **info)  # ty: ignore[invalid-argument-type]
        return header._reduce_repeats_()

    def reshape(self, values: torch.Tensor) -> torch.Tensor:
        """Reshape values `(adc samples, channels)` of all acquisitions to `(other, channels, k2, k1, k0)`."""
        if self.selection is not None:
            values = values[self.selection.to(values.device)]
        channels = values.shape[1]
        if self.order is None:
            return values.T.reshape(1, channels, 1, 1, -1)
        lines = values.reshape(-1, self.samples, channels)  # (lines, k0, channels)
        return lines[torch.as_tensor(self.order, device=values.device)].permute(0, 4, 1, 2, 3)

    def as_trajectory(self, k: torch.Tensor) -> KTrajectory:
        """Sort k-space positions `(samples, (z, y, x))` [1/m] into a trajectory in units of the encoding grid."""
        k = k * torch.tensor(self.encoding_fov.zyx, dtype=k.dtype, device=k.device)
        kz, ky, kx = self.reshape(k).unbind(1)
        return KTrajectory(kz[:, None], ky[:, None], kx[:, None])
