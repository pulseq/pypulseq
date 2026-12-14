"""Inputs of the PDG engine: the flat per-voxel properties."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import TYPE_CHECKING, Literal

import torch

from mr1._warn import warn

if TYPE_CHECKING:
    from mr1.model.inflow import LongitudinalInput

SINC_EDGE_OFFSET = 0.5
"""Half-step offset of the smoothed `'sinc'` voxel cutoff [cycles/m]."""
SINC_EDGE_STEEPNESS = 100.0
"""Steepness of the smoothed `'sinc'` voxel cutoff [m/cycles]."""


VoxelShape = Literal['sinc', 'box', 'point']

VoxelMotion = Callable[[torch.Tensor], torch.Tensor]
"""Positions [m] `(times, voxels, 3)` of the voxels at times [s] `(times,)` from the center of the first pulse.

Shaped pulses also ask for the start of the first pulse: a negative time."""


@dataclass(frozen=True, eq=False)
class Voxels:
    """Everything the main pass needs per voxel, flattened to `(voxels,)`.

    Built by `mr1.SimPhantom.voxels`. Positions and k-space use
    (z, y, x) order and SI units.
    """

    m0: torch.Tensor
    """Equilibrium magnetization (real or complex): the unit of the magnetization of the voxel."""
    r1: torch.Tensor
    """Longitudinal relaxation rate [1/s]."""
    r2: torch.Tensor
    """Transverse relaxation rate [1/s]."""
    r2dash: torch.Tensor
    """Reversible dephasing rate [1/s]."""
    d: torch.Tensor
    """Apparent diffusion coefficient [m²/s]."""
    b0: torch.Tensor
    """Off-resonance [Hz]."""
    b1: torch.Tensor
    """Relative (complex) transmit field, in the engine's sense of rotation: the conjugate of a field whose
    phase adds to Pulseq's pulse phase (see `mr1.pdg.lowering`)."""
    pos: torch.Tensor
    """Position [m], `(voxels, 3)`."""
    coil: torch.Tensor
    """Receive sensitivity, complex `(coils, voxels)`."""
    nyquist: torch.Tensor
    """Highest spatial frequency of the voxel grid [cycles/m], `(3,)`."""
    voxel_shape: VoxelShape = 'sinc'
    """Intra-voxel dephasing model."""
    component: torch.Tensor | None = None
    """Tissue component index `(voxels,)` when maps have multiple leading tissue components, else None."""
    shift: torch.Tensor | None = None
    """Chemical shift [Hz]: an off-resonance that, unlike `b0`, belongs to the pool, so magnetization that
    exchanges to another pool continues with the shift of that pool. None: no shift."""
    initial: torch.Tensor | None = None
    """Longitudinal magnetization at the first pulse, relative to `m0` (real). None: 1, relaxed."""
    equilibrium: torch.Tensor | None = None
    """Longitudinal magnetization at thermal equilibrium, relative to `m0` (real). None: 1.
    With `m0` as the unit of the magnetization, hyperpolarized voxels have ``initial = 1`` and ``equilibrium = 0``."""
    exchange: torch.Tensor | None = None
    """Exchange rates between pools [1/s], `(pools, pools, spatial voxels)`: ``exchange[p, q]`` is the rate from
    pool ``q`` to pool ``p``, the diagonal a loss rate of each pool (e.g. washout). The voxels are then ordered
    `(pools, spatial voxels)` and all pools of a spatial voxel share the unit `m0`. None: independent voxels."""
    transmit: torch.Tensor | None = None
    """Transmit field of each channel relative to `b1`, complex `(channels, voxels)`, in the engine's sense of
    rotation like `b1`: a pulse with RF shim weights ``w`` sees ``b1 · Σ_c w_c · transmit[c]``, one without a shim
    ``b1 · Σ_c transmit[c]``. None: a single channel of 1."""

    diffusion_tensor: torch.Tensor | None = None
    """Diffusion tensor components (zz, yy, xx, zy, zx, yx), (6, voxels), in m²/s."""

    @property
    def diffusion_rates(self) -> torch.Tensor:
        """One or six diffusion rates per voxel."""
        return self.d[None] if self.diffusion_tensor is None else self.diffusion_tensor

    integration_weight: torch.Tensor | None = None
    """Cell volumes [m³] `(voxels,)` in density mode. Readout only; `m0` shares these over slice samples."""
    inflow: LongitudinalInput | None = None
    """Input with flattened values `(knots, voxels)`, in longitudinal magnetization per second."""

    residence: torch.Tensor | None = None
    """Entry (inclusive) and exit (exclusive) times in the slab [s], `(2, voxels)` relative to the first RF center."""

    def __post_init__(self) -> None:
        """Check the layout of the pools and of the transmit channels."""
        if self.transmit is not None and (
            self.transmit.ndim != 2 or self.transmit.shape[0] == 0 or self.transmit.shape[1] != len(self)
        ):
            raise ValueError('transmit needs shape (channels, voxels), with at least one channel')
        if self.exchange is not None:
            pools = self.exchange.shape[0]
            if (
                self.exchange.ndim != 3
                or self.exchange.shape[1] != pools
                or pools * self.exchange.shape[2] != len(self)
            ):
                raise ValueError(
                    'exchange needs shape (pools, pools, spatial voxels), for voxels (pools, spatial voxels)'
                )

    @property
    def device(self) -> torch.device:
        """Device of the voxel tensors."""
        return self.pos.device

    def __len__(self) -> int:
        """Return the number of voxels."""
        return self.pos.shape[0]

    @property
    def off_resonance(self) -> torch.Tensor:
        """Off-resonance during the pulses [Hz]: B0 and the chemical shift."""
        return self.b0 if self.shift is None else self.b0 + self.shift

    def transmit_fields(
        self, rf_shims: torch.Tensor | None, rf_shim_index: tuple[int, ...] = ()
    ) -> tuple[torch.Tensor, tuple[int, ...]]:
        """Get the relative transmit fields that the pulses see, complex `(fields, voxels)`, and the field of each.

        Parameters
        ----------
        rf_shims
            Transmit weights `(shims, channels)`, see `mr1.pdg.EventSequence.rf_shims`. None: the pulses have
            no shims.
        rf_shim_index
            The shim of each pulse, see `mr1.pdg.EventSequence.rf_shim_index`.

        Returns
        -------
            ``b1 · Σ_c rf_shims[:, c] · transmit[c]`` per shim, and the row of each pulse: empty if every pulse
            sees row 0. Without `transmit`, a single channel: one-channel weights scale `b1`, weights of several
            channels are ignored with a warning.
        """
        b1 = self.b1.to(self.complex_dtype)
        if rf_shims is None:
            return (b1 if self.transmit is None else b1 * self.transmit.to(self.complex_dtype).sum(0))[None], ()
        weights = rf_shims.to(self.device, self.complex_dtype)
        if self.transmit is None:
            if weights.shape[1] == 1:
                return weights * b1, rf_shim_index
            warn(
                f'The RF shims of {weights.shape[1]} channels are ignored: '
                'the voxels have no transmit field per channel'
            )
            return b1[None], ()
        if self.transmit.shape[0] != weights.shape[1]:
            raise ValueError(
                f'The RF shims have {weights.shape[1]} channels, the transmit field {self.transmit.shape[0]}'
            )
        return (weights @ self.transmit.to(self.complex_dtype)) * b1, rf_shim_index

    def dephasing(self, k: torch.Tensor) -> torch.Tensor:
        """Attenuation of a voxel's signal at k-space positions ``k`` `(..., 3)` [cycles/m].

        ``'sinc'`` voxels are band-limited: a box in k-space up to the Nyquist
        frequency, smoothed by a steep sigmoid to stay differentiable. ``'box'``
        voxels attenuate by a sinc; ``'point'`` voxels do not dephase.
        """
        if self.voxel_shape == 'sinc':
            return torch.sigmoid((self.nyquist - k.abs() + SINC_EDGE_OFFSET) * SINC_EDGE_STEEPNESS).prod(-1)
        if self.voxel_shape == 'box':
            return torch.sinc(k * (0.5 / self.nyquist)).prod(-1)
        if self.voxel_shape == 'point':
            return torch.ones_like(k[..., 0])
        raise ValueError(f'Unknown voxel shape {self.voxel_shape!r}')

    @property
    def dtype(self) -> torch.dtype:
        """Real dtype of the simulation, float32 or float64; complex values use `complex_dtype`."""
        return self.pos.dtype

    @property
    def complex_dtype(self) -> torch.dtype:
        """Complex dtype of the simulation, complex64 or complex128."""
        return self.pos.dtype.to_complex()
