"""mr2 k-space trajectories of sequences, and gradients from trajectories."""

from __future__ import annotations

from typing import TYPE_CHECKING

import torch
from mr2.data import KTrajectory, SpatialDimension
from mr2.data.acq_filters import is_image_acquisition

from mr1.seq.layout import AcquisitionFilter, ReadoutLayout, label_values

if TYPE_CHECKING:
    from mr1.seq.sequence import Sequence


def trajectory(
    seq: Sequence, acquisition_filter_criterion: AcquisitionFilter | None = is_image_acquisition
) -> KTrajectory:
    """Get the k-space trajectory at the ADC samples as `mr2.data.KTrajectory`, in units of the encoding grid.

    Like ``mr2.data.traj_calculators.KTrajectoryPulseq``, but exact (see `Sequence.calculate_kspace`,
    block rotations included) and without a file: k [1/m] times the encoding FOV of the ``FOV``
    definition, with the readout lines sorted by their labels.

    Parameters
    ----------
    seq
        The sequence, with a ``FOV`` definition.
    acquisition_filter_criterion
        Which acquisitions to include, as in `mr2.data.KData.from_file`; None for all.
    """
    layout = readout_layout(seq, acquisition_filter_criterion)
    return layout.as_trajectory(seq.calculate_kspace().k_adc.T.flip(-1))  # (samples, (z, y, x)) [1/m]


def readout_layout(
    seq: Sequence,
    acquisition_filter_criterion: AcquisitionFilter | None = is_image_acquisition,
    first_block: int = 0,
) -> ReadoutLayout:
    """Get the layout in mr2's k-space of the ADC samples from block `first_block` on, see `trajectory`."""
    fov = seq.fov
    if fov is None:
        raise ValueError("The trajectory needs the encoding FOV: set the sequence's FOV definition")
    adcs = [(i, block.adc) for i, block in enumerate(seq.blocks) if block.adc is not None and i >= first_block]
    sizes = tuple(adc.num_samples for _, adc in adcs)
    return ReadoutLayout(sizes, label_values(seq.blocks, [i for i, _ in adcs]), fov, acquisition_filter_criterion)


def traj_to_grad(
    k: torch.Tensor | KTrajectory,
    raster_time: float = 10e-6,
    fov: SpatialDimension[float] | None = None,
) -> tuple[torch.Tensor, torch.Tensor] | tuple[SpatialDimension[torch.Tensor], SpatialDimension[torch.Tensor]]:
    """Get gradients and slew rates that follow a trajectory sampled on a raster, like ``pypulseq.traj_to_grad``.

    The gradient between consecutive samples is their difference over the raster time; the slew
    rate is the difference of consecutive gradients, averaged onto the gradient samples.

    Parameters
    ----------
    k
        Trajectory [1/m] with time along the last dimension, e.g. `(3, samples)`; or a
        `mr2.data.KTrajectory` in units of the encoding grid, sampled along each readout line `k0`.
    raster_time
        Spacing of the samples [s].
    fov
        Encoding field of view [m], to convert a `KTrajectory` to 1/m.

    Returns
    -------
        Gradients [Hz/m] and slew rates [Hz/m/s], one sample shorter than `k` along time. For a
        `KTrajectory`, as `mr2.data.SpatialDimension` of tensors `(*other, coils, k2, k1, k0 - 1)`.
    """
    if isinstance(k, KTrajectory):
        if fov is None:
            raise ValueError('A KTrajectory needs the encoding FOV to convert it to 1/m')
        shape = k.shape
        pairs = [
            _differentiate(component.expand(shape) / size, raster_time)
            for component, size in zip((k.kz, k.ky, k.kx), fov.zyx, strict=True)
        ]
        gradient = SpatialDimension(*(g for g, _ in pairs))
        slew = SpatialDimension(*(s for _, s in pairs))
        return gradient, slew
    return _differentiate(torch.as_tensor(k, dtype=torch.float64), raster_time)


def _differentiate(k: torch.Tensor, raster_time: float) -> tuple[torch.Tensor, torch.Tensor]:
    gradient = k.diff(dim=-1) / raster_time
    slew = gradient.diff(dim=-1) / raster_time
    averaged = torch.cat((slew[..., :1], (slew[..., :-1] + slew[..., 1:]) / 2, slew[..., -1:]), -1)
    return gradient, averaged
