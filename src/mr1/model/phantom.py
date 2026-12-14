"""Tissue maps for simulation."""

from __future__ import annotations

import dataclasses
import math
from collections.abc import Callable, Mapping

import torch
from mr2.data import CsmData, Dataclass, SpatialDimension
from mr2.phantoms.brainweb import VALUES_3T_RANDOMIZED, BrainwebTissue
from typing_extensions import Self

from mr1.pdg.data import Voxels, VoxelShape

MAP_NAMES = ('m0', 't1', 't2', 't2dash', 'adc', 'b0', 'relative_b1', 'initial', 'chemical_shift', 'exchange')
"""Parameter maps of the simulation, in the order of `mr1.PDGSignalModel.forward`."""

MAP_DEFAULTS = {'t2dash': float('inf'), 'adc': 0.0, 'b0': 0.0, 'relative_b1': 1.0, 'chemical_shift': 0.0}
"""Values of the optional parameter maps when they are not given."""


def grid_shape(*maps: torch.Tensor | None) -> torch.Size:
    """Broadcast shape of parameter maps, padded to at least `(z, y, x)`."""
    shape = torch.broadcast_shapes(*(m.shape for m in maps if m is not None))
    return torch.Size((1,) * (3 - len(shape))) + shape


def maps_shape(maps: Mapping[str, torch.Tensor | None]) -> torch.Size:
    """Shape `(*tissues, z, y, x)` of parameter maps by name; the exchange rates have other dimensions."""
    return grid_shape(*(value for name, value in maps.items() if name not in ('exchange', 'diffusion_tensor')))


def simulation_dtype(*maps: torch.Tensor | None) -> torch.dtype:
    """Real dtype of a simulation of these maps: the highest floating-point precision, at least float32.

    float32 (or narrower) maps simulate in float32 and complex64; float64 maps in float64 and complex128.
    Without floating-point maps, `torch.get_default_dtype` (at least float32).
    """
    dtype: torch.dtype | None = None
    for value in maps:
        if value is not None and (value.is_floating_point() or value.is_complex()):
            real = value.real.dtype if value.is_complex() else value.dtype
            dtype = real if dtype is None else torch.promote_types(dtype, real)
    dtype = torch.get_default_dtype() if dtype is None else dtype
    return torch.promote_types(dtype, torch.float32)


def make_voxels(
    maps: Mapping[str, torch.Tensor | None],
    fov: SpatialDimension[float],
    csm: CsmData | torch.Tensor | None = None,
    voxel_shape: VoxelShape = 'sinc',
    m0_threshold: float | None = 1e-6,
    slice_samples: int = 1,
    transmit: torch.Tensor | None = None,
) -> Voxels:
    """Flatten parameter maps on a voxel grid into the voxels to simulate.

    Parameters
    ----------
    maps
        ``m0``, ``t1``, ``t2`` and optionally ``t2dash``, ``adc``, ``b0``,
        ``relative_b1``, ``initial`` and ``chemical_shift`` (see `SimPhantom`),
        broadcastable to `(*tissues, z, y, x)`, and optionally ``exchange``
        `(pools, pools)` or `(pools, pools, z, y, x)`. Tissue components (leading dimensions) of a
        voxel add up. Their precision sets that of the simulation, see `simulation_dtype`.
    fov
        Field of view [m]; the voxel size is ``fov / (z, y, x)``.
    csm
        Coil sensitivities `(coils, z, y, x)`, or `CsmData` with singleton
        other dimensions. Defaults to one homogeneous coil.
    voxel_shape
        Intra-voxel dephasing model, see `mr1.pdg.data.Voxels.dephasing`.
    m0_threshold
        Drop tissue voxels with ``|m0|`` (and ``|initial|``) at or below this value; with exchange, drop
        the voxels in which this holds for all pools. ``None`` keeps all voxels
        (needed when optimizing ``m0`` from zero, since masked voxels receive zero gradient).
    slice_samples
        Simulate every voxel at this many positions along z, spread evenly over its thickness ``fov.z / z``,
        each with an equal share of its magnetization. Resolves the profile of slice-selective pulses
        within a voxel.
    transmit
        Transmit field of each channel `(channels, z, y, x)`, real or complex, relative to ``relative_b1``
        (its phase adds to the pulse phase), for RF shims: see `mr1.pdg.Voxels.transmit`. None: one channel.

    Returns
    -------
        The voxels.
    """
    if slice_samples < 1:
        raise ValueError('slice_samples must be at least 1')
    shape = maps_shape(maps)
    device = maps['m0'].device  # ty: ignore[missing-union-attribute]
    dtype = simulation_dtype(*maps.values())
    exchange, initial = maps.get('exchange'), maps.get('initial')
    absolute = exchange is not None or initial is not None
    if absolute and any(value is not None and value.is_complex() for value in (maps['m0'], initial)):
        raise ValueError('m0 and initial must be real with an initial magnetization or exchange')
    flat = {}
    for name in MAP_NAMES[:-1]:
        value = maps.get(name)
        if value is None and name == 'initial':
            value = maps['m0']
        target = dtype.to_complex() if (value is not None and value.is_complex()) or name == 'relative_b1' else dtype
        if value is None:
            value = torch.full((), MAP_DEFAULTS[name], device=device, dtype=target)
        else:
            value = value.to(device=device, dtype=target)
        flat[name] = value.expand(shape).repeat_interleave(slice_samples, -3).reshape(-1)
    tensor = maps.get('diffusion_tensor')
    if tensor is not None:
        matrix = tensor.to(device, dtype)
        matrix = (matrix + matrix.mT) * 0.5
        for index, (i, j) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))):
            flat[f'd{index}'] = matrix[..., i, j].expand(shape).repeat_interleave(slice_samples, -3).reshape(-1)
    phase = maps.get('pool_phase')
    if phase is not None:
        flat['pool_phase'] = phase.to(device).expand(shape).repeat_interleave(slice_samples, -3).reshape(-1)
    grid, tissues = shape[-3:], math.prod(shape[:-3])
    spatial = (grid[0] * slice_samples, *grid[1:])  # as simulated
    if exchange is not None:
        if exchange.ndim not in (2, 5) or len(shape) != 4 or exchange.shape[:2] != (tissues, tissues):
            raise ValueError('Exchange needs maps (pools, z, y, x) and rates (pools, pools) or (pools, pools, z, y, x)')
        rates = exchange if exchange.ndim == 5 else exchange[..., None, None, None]
        rates = rates.to(device, dtype).expand(tissues, tissues, *grid).repeat_interleave(slice_samples, 2)
        exchange = rates.reshape(tissues, tissues, -1)
    axes = [
        (torch.arange(n, device=device, dtype=dtype) - n // 2) * (f / n) for n, f in zip(grid, fov.zyx, strict=True)
    ]
    within = (torch.arange(slice_samples, device=device, dtype=dtype) - (slice_samples - 1) / 2) / slice_samples
    axes[0] = (axes[0][:, None] + within * (fov.z / grid[0])).reshape(-1)
    pos = torch.stack(torch.meshgrid(*axes, indexing='ij'), dim=-1).reshape(1, -1, 3).expand(tissues, -1, -1)
    pos = pos.reshape(-1, 3)
    component = torch.arange(tissues, device=device).repeat_interleave(math.prod(spatial)) if tissues > 1 else None
    if csm is None:
        coil = torch.ones((1, math.prod(spatial)), dtype=dtype.to_complex(), device=device)
    else:
        coil_data = csm.data if isinstance(csm, CsmData) else csm
        if coil_data.ndim < 4:
            raise ValueError(f'Coil sensitivities need at least 4 dimensions (coils, z, y, x), got {coil_data.shape}')
        coil_data = coil_data.reshape(-1, *coil_data.shape[-4:])
        if coil_data.shape[0] != 1:
            raise ValueError('Coil sensitivities with other dimensions are not supported')
        coil = coil_data[0].broadcast_to((coil_data.shape[1], *grid)).repeat_interleave(slice_samples, 1)
        coil = coil.reshape(coil_data.shape[1], -1)
    coil = coil.to(device=device, dtype=dtype.to_complex()).repeat(1, tissues)
    if transmit is not None:
        if transmit.ndim != 4 or transmit.shape[0] == 0:
            raise ValueError(f'The transmit field needs shape (channels, z, y, x), got {tuple(transmit.shape)}')
        transmit = transmit.to(device=device, dtype=dtype.to_complex()).broadcast_to((transmit.shape[0], *grid))
        transmit = transmit.repeat_interleave(slice_samples, 1).reshape(transmit.shape[0], -1).repeat(1, tissues)
        transmit = transmit.conj()  # the engine's sense of rotation, like b1
    # Magnetization of a voxel: a pool without any can still receive it by exchange.
    magnetization = torch.maximum(flat['m0'].detach().abs(), flat['initial'].detach().abs())
    if exchange is not None:
        magnetization = magnetization.unflatten(0, (tissues, -1)).amax(0).repeat(tissues)
    if m0_threshold is not None:
        keep = (magnetization > m0_threshold).nonzero().flatten()
        flat = {name: value.index_select(0, keep) for name, value in flat.items()}
        pos = pos.index_select(0, keep)
        coil = coil.index_select(1, keep)
        if transmit is not None:
            transmit = transmit.index_select(1, keep)
        magnetization = magnetization.index_select(0, keep)
        if component is not None:
            component = component.index_select(0, keep)
        if exchange is not None:  # the same spatial voxels of every pool
            exchange = exchange.index_select(2, keep[: len(keep) // tissues])
    matrix = torch.tensor(tuple(spatial), dtype=dtype, device=device)
    fov_zyx = torch.tensor(fov.zyx, dtype=dtype, device=device)
    times = torch.stack(torch.broadcast_tensors(flat['t1'], flat['t2'], flat['t2dash']))
    if bool(((times.detach() <= 0) & (magnetization != 0)).any()):
        raise ValueError("T1, T2 and T2' must be positive in voxels with m0")
    # Voxels without m0 may hold zeros (e.g. air): they get zero rates instead of infinities.
    r1, r2, r2dash = torch.where(times > 0, 1 / torch.where(times > 0, times, 1), 0)
    pools: dict[str, torch.Tensor | None] = {}
    if absolute:  # absolute magnetization: the unit is 1, and m0 the magnetization at equilibrium
        pools = {'initial': flat['initial'], 'equilibrium': flat['m0'], 'exchange': exchange}
    if maps.get('chemical_shift') is not None:
        pools['shift'] = flat['chemical_shift']
    return Voxels(
        # the positions within a voxel share its magnetization
        m0=(flat.get('pool_phase', torch.ones_like(flat['m0'])) if absolute else flat['m0']) / slice_samples,
        r1=r1,
        r2=r2,
        r2dash=r2dash,
        d=flat['adc'],
        diffusion_tensor=None if tensor is None else torch.stack([flat[f'd{i}'] for i in range(6)]),
        b0=flat['b0'],
        b1=flat['relative_b1'].conj(),  # the engine's sense of rotation, see `mr1.pdg.lowering`
        pos=pos,
        coil=coil,
        nyquist=matrix / (2 * fov_zyx),
        voxel_shape=voxel_shape,
        component=component,
        transmit=transmit,
        **pools,
    )


@dataclasses.dataclass(frozen=True)
class Pool:
    """One pool of a voxel for `SimPhantom.from_pools`, e.g. a metabolite. SI units; maps `(z, y, x)` or scalars."""

    t1: torch.Tensor | float
    """Longitudinal relaxation time [s]."""
    t2: torch.Tensor | float
    """Transverse relaxation time [s]."""
    initial: torch.Tensor | float = 0.0
    """Longitudinal magnetization at the first pulse, e.g. the hyperpolarized magnetization."""
    m0: torch.Tensor | float = 0.0
    """Magnetization at thermal equilibrium; negligible for hyperpolarized pools."""
    chemical_shift: torch.Tensor | float = 0.0
    """Chemical shift [Hz]."""
    t2dash: torch.Tensor | float = float('inf')
    """Reversible dephasing time T2' [s]."""
    adc: torch.Tensor | float = 0.0
    """Apparent diffusion coefficient [m²/s]."""


class SimPhantom(Dataclass):
    """Tissue maps on a voxel grid: a convenience container for `mr1.PDGSignalModel`.

    All maps broadcast to `(*tissues, z, y, x)`. Leading dimensions hold
    multiple tissue components per voxel (partial volume): their signals add
    up, and each component gets its own prepass. SI units throughout.
    """

    m0: torch.Tensor
    """Equilibrium magnetization (proton density), real or complex."""
    t1: torch.Tensor
    """Longitudinal relaxation time [s]."""
    t2: torch.Tensor
    """Transverse relaxation time [s]."""
    fov: SpatialDimension[float]
    """Field of view [m]. The voxel size is ``fov / shape[-3:]``."""
    t2dash: torch.Tensor | None = None
    """Reversible dephasing time T2' [s]. None: no reversible dephasing."""
    adc: torch.Tensor | None = None
    """Apparent diffusion coefficient [m²/s]. None: no diffusion."""
    b0: torch.Tensor | None = None
    """Off-resonance [Hz]. None: on resonance."""
    relative_b1: torch.Tensor | None = None
    """Relative transmit field, real or complex (its phase adds to the pulse phase). None: 1."""
    initial: torch.Tensor | None = None
    """Longitudinal magnetization at the first pulse, real. None: `m0`, a relaxed phantom.
    For hyperpolarized components, this is their magnetization and `m0` is negligible."""
    chemical_shift: torch.Tensor | None = None
    """Chemical shift [Hz] of each component: an off-resonance that, unlike `b0`, stays with the pool
    when magnetization exchanges. None: no shift."""
    exchange: torch.Tensor | None = None
    """Exchange rates between pools [1/s], `(pools, pools, z, y, x)` for maps `(pools, z, y, x)`:
    ``exchange[p, q]`` is the rate from pool ``q`` to pool ``p``, the diagonal a loss rate (e.g. washout).
    `m0` and `initial` are then real. None: no exchange."""
    voxel_shape: VoxelShape = 'sinc'
    """Intra-voxel dephasing model, see `mr1.pdg.data.Voxels.dephasing`."""

    @classmethod
    def from_pools(
        cls,
        pools: Mapping[str, Pool],
        fov: SpatialDimension[float],
        exchange: Mapping[tuple[str, str], torch.Tensor | float] | None = None,
        **kwargs: torch.Tensor | str,
    ) -> Self:
        """Create a phantom of named pools, e.g. the metabolites of a hyperpolarized experiment.

        Each pool has its chemical shift, starts at its ``initial`` magnetization and relaxes towards its
        ``m0``; the exchange moves longitudinal magnetization between the pools of a voxel.

        Parameters
        ----------
        pools
            The pools by name; their order is that of the leading dimension of the maps.
        fov
            Field of view [m].
        exchange
            Rates [1/s] by ``(source, target)`` names, scalars or maps `(z, y, x)`;
            ``(name, name)`` is the loss rate of a pool.
        kwargs
            Further fields, e.g. ``b0`` or ``relative_b1`` maps `(z, y, x)`.
        """
        names = list(pools)

        def stacked(name: str) -> torch.Tensor:
            values = [torch.as_tensor(getattr(pool, name), dtype=torch.get_default_dtype()) for pool in pools.values()]
            values = [value[(None,) * (3 - value.ndim)] for value in values]
            device = next((value.device for value in values if value.numel() > 1), values[0].device)
            return torch.stack(torch.broadcast_tensors(*(value.to(device) for value in values)))

        maps: dict[str, torch.Tensor | None] = {f.name: stacked(f.name) for f in dataclasses.fields(Pool)}
        initial = stacked('initial')
        if not any(bool(torch.as_tensor(pool.chemical_shift).any()) for pool in pools.values()):
            maps['chemical_shift'] = None
        rates = None
        if exchange:
            entries = {
                (names.index(target), names.index(source)): torch.as_tensor(rate, dtype=torch.get_default_dtype())
                for (source, target), rate in exchange.items()
            }
            shape = torch.broadcast_shapes(initial.shape[1:], *(rate.shape for rate in entries.values()))
            rates = torch.zeros((len(names), len(names), *shape), device=initial.device)
            for index, rate in entries.items():
                rates[index] = rate.to(rates.device)
        return cls(fov=fov, exchange=rates, **maps, **kwargs)  # ty: ignore[invalid-argument-type]

    @classmethod
    def from_brainweb(
        cls,
        fractions: Mapping[str, torch.Tensor],
        fov: SpatialDimension[float],
        parameters: Mapping[str, BrainwebTissue] = VALUES_3T_RANDOMIZED,  # ty: ignore[invalid-parameter-default]
        t2dash: Mapping[str, float] | float = float('inf'),
        adc: Mapping[str, float] | float = 0.0,
        rng: torch.Generator | None = None,
        **kwargs: torch.Tensor | str,
    ) -> Self:
        """Create a phantom with one tissue component per Brainweb class.

        Unlike the averaged maps of `mr2.phantoms.brainweb`, partial-volume
        voxels then decay as a sum of their tissues.

        Parameters
        ----------
        fractions
            Tissue fraction maps by class name, e.g. a sample of
            ``BrainwebSlices(what=('gry', 'wht', 'csf', ...))``. 2D maps get a singleton z dimension.
        fov
            Field of view [m].
        parameters
            Tissue parameters by class name, sampled once per class.
        t2dash
            T2' [s], per class or for all.
        adc
            Apparent diffusion coefficient [m²/s], per class or for all.
        rng
            Random generator for the parameter sampling.
        kwargs
            Further fields, e.g. ``b0`` or ``relative_b1`` maps `(z, y, x)`.
        """
        names = list(fractions)
        maps = torch.stack([fractions[n] if fractions[n].ndim >= 3 else fractions[n][None] for n in names])

        def per_class(value: Mapping[str, float] | float) -> torch.Tensor:
            values = [value[n] if isinstance(value, Mapping) else value for n in names]
            return torch.tensor(values, device=maps.device)[:, None, None, None]

        def sampled(sample: Callable[[BrainwebTissue, torch.Generator | None], torch.Tensor]) -> torch.Tensor:
            values = torch.stack([sample(parameters[n], rng).reshape(()) for n in names])
            return values.to(maps.device)[:, None, None, None]

        return cls(
            m0=maps * sampled(BrainwebTissue.sample_m0),
            t1=1 / sampled(BrainwebTissue.sample_r1),
            t2=1 / sampled(BrainwebTissue.sample_r2),
            t2dash=per_class(t2dash),
            adc=per_class(adc),
            fov=fov,
            **kwargs,  # ty: ignore[invalid-argument-type]
        )

    @property
    def matrix(self) -> SpatialDimension[int]:
        """Voxel grid size (z, y, x)."""
        z, y, x = maps_shape(self.maps())[-3:]
        return SpatialDimension(z, y, x)

    def maps(self) -> dict[str, torch.Tensor | None]:
        """Parameter maps by name, the keyword arguments of `mr1.PDGSignalModel`."""
        return {name: getattr(self, name) for name in MAP_NAMES}

    def voxels(
        self,
        csm: CsmData | torch.Tensor | None = None,
        m0_threshold: float | None = 1e-6,
        transmit: torch.Tensor | None = None,
    ) -> Voxels:
        """Flatten the phantom into the voxels to simulate, see `make_voxels`."""
        return make_voxels(self.maps(), self.fov, csm, self.voxel_shape, m0_threshold, transmit=transmit)
