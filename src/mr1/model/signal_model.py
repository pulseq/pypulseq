"""The PDG simulation as an mr2 signal model."""

from __future__ import annotations

import copy
import dataclasses
import math
from collections.abc import Callable, Mapping
from collections.abc import Sequence as SequenceType
from typing import Any, Literal

import torch
from mr2.data import CsmData, KData, SpatialDimension
from mr2.data.acq_filters import is_image_acquisition
from mr2.operators.SignalModel import SignalModel
from typing_extensions import Self

from mr1.model.flow import ThroughPlaneFlow, flow_voxels
from mr1.model.inflow import LongitudinalInput
from mr1.model.phantom import MAP_NAMES, SimPhantom, make_voxels, maps_shape, simulation_dtype
from mr1.pdg.data import Voxels, VoxelShape
from mr1.pdg.execute import PulseModel, VoxelMotion, execute
from mr1.pdg.graph import ExecutionPlan, Pruning, Tissue, build_plan
from mr1.pdg.lowering import EventSequence, event_boundaries, lower, pulse_times
from mr1.seq.layout import AcquisitionFilter, ReadoutLayout, encoding_matrix
from mr1.seq.sequence import Sequence

Maps = Mapping[str, torch.Tensor | None]

Rebuild = Literal['layout', 'always', 'never']
"""When `PDGSignalModel` builds its execution plan again, see its ``rebuild`` argument."""


def _pack_maps(*values: torch.Tensor | None) -> dict[str, torch.Tensor | None]:
    return dict(zip(MAP_NAMES, values, strict=True))


def _magnetization(voxels: Voxels) -> torch.Tensor:
    """Get the weight of every voxel: |m0|, or the larger of the initial and the equilibrium magnetization.

    With exchange, a pool without magnetization receives it from the others: the largest of the pools weights.
    """
    w = voxels.m0.detach().abs().double()
    if voxels.initial is not None and voxels.equilibrium is not None:  # absolute magnetization, m0 is the unit
        w = torch.maximum(voxels.initial.detach().abs(), voxels.equilibrium.detach().abs()).double()
    if voxels.exchange is not None:
        pools = voxels.exchange.shape[0]
        w = w.unflatten(0, (pools, -1)).amax(0).repeat(pools)
    return w


def _mean_tissue(voxels: Voxels, mask: torch.Tensor | None = None) -> Tissue:
    """Get the magnetization-weighted mean tissue from voxel rates (infinite times have zero rate)."""
    w = _magnetization(voxels)
    if mask is not None:
        w = torch.where(mask, w, 0.0)
    total = w.sum()
    if float(total) == 0.0:
        return Tissue(math.inf, math.inf, math.inf, 0.0)
    w = w / total
    r1, r2, r2dash, d = (
        float((w * x.detach().double()).sum()) for x in (voxels.r1, voxels.r2, voxels.r2dash, voxels.d)
    )
    return Tissue(
        1 / r1 if r1 > 0 else math.inf,
        1 / r2 if r2 > 0 else math.inf,
        1 / r2dash if r2dash > 0 else math.inf,
        d,
    )


def tissues_from_voxels(voxels: Voxels) -> list[Tissue]:
    """Get the prepass tissues from thresholded voxels: overall mean plus one per populated tissue component.

    With a single populated component, the mean is that component's tissue.
    """
    tissues = [_mean_tissue(voxels)]
    if voxels.component is not None:
        populated = voxels.component[_magnetization(voxels) != 0].unique().tolist()
        if len(populated) > 1:
            tissues += [_mean_tissue(voxels, voxels.component == i) for i in populated]
    return tissues


def tissues_from_maps(maps: Maps, m0_threshold: float | None = 1e-6) -> list[Tissue]:
    """Get the prepass tissues of parameter maps.

    Parameters
    ----------
    maps
        Parameter maps by name, see `PDGSignalModel`.
    m0_threshold
        Ignore voxels with ``|m0|`` at or below this value, matching `make_voxels`.

    Returns
    -------
        The |m0|-weighted mean tissue, and one tissue per tissue component
        (leading dimension of the maps) if there are several. With an initial
        magnetization, the larger of it and m0 weights.
    """
    with torch.no_grad():
        voxels = make_voxels(maps, SpatialDimension(1.0, 1.0, 1.0), m0_threshold=m0_threshold)
    return tissues_from_voxels(voxels)


class PDGSignalModel(
    SignalModel[
        torch.Tensor,
        torch.Tensor,
        torch.Tensor,
        torch.Tensor | None,
        torch.Tensor | None,
        torch.Tensor | None,
        torch.Tensor | None,
        torch.Tensor | None,
        torch.Tensor | None,
        torch.Tensor | None,
    ]
):
    """Imaging simulation with phase distribution graphs [END2024]_: parameter maps to k-space data.

    The execution plan fixes which states are simulated; the sequence blocks
    and all maps stay differentiable through it. It is built on the first call
    or by `build_plan`, and `rebuild` decides when it is built again. A plan
    keeps the states chosen for the parameters it was built with: rebuild it
    when parameter changes alter which states matter (e.g. during an
    optimization), or use ``rebuild='always'``.

    References
    ----------
    .. [END2024] Endres J, Weinmüller S, Dang HN, Zaiss M (2024) Phase distribution graphs for fast, differentiable,
       and spatially encoded Bloch simulations of arbitrary MRI sequences. Magn Reson Med 92(3).
       https://doi.org/10.1002/mrm.30055
    """

    def __init__(
        self,
        sequence: Sequence,
        csm: CsmData | torch.Tensor | None = None,
        fov: SpatialDimension[float] | None = None,
        voxel_shape: VoxelShape = 'sinc',
        pruning: Pruning = Pruning(),  # noqa: B008 (frozen)
        pulses: PulseModel = 'shaped',
        max_pulse_segment: float | None = None,
        rebuild: Rebuild = 'layout',
        m0_threshold: float | None = 1e-6,
        slice_samples: int = 1,
        exchange_rate: torch.Tensor | float | None = None,
        diffusion_tensor: torch.Tensor | None = None,
        transmit: torch.Tensor | None = None,
        magnetization_units: str = 'voxel',
        voxel_volume: torch.Tensor | None = None,
        inflow: LongitudinalInput | None = None,
        flow: ThroughPlaneFlow | None = None,
    ) -> None:
        """Initialize the model.

        Parameters
        ----------
        sequence
            The sequence, e.g. ``Sequence.read('file.seq')``.
        csm
            Coil sensitivities `(coils, z, y, x)` or `mr2.data.CsmData`. Defaults to one homogeneous coil.
        fov
            Field of view of the parameter maps [m]; their voxel size is ``fov / (z, y, x)``.
            Defaults to the encoding FOV of the sequence (its ``FOV`` definition),
            i.e. maps on the grid the sequence encodes.
        voxel_shape
            Intra-voxel dephasing model, see `mr1.pdg.data.Voxels.dephasing`.
        pruning
            Which states of the phase graph the plan keeps, see `mr1.pdg.Pruning`.
        pulses
            ``'shaped'``: each pulse is the exact rotation of its shape, with the gradients and
            off-resonance during it (slice profiles, off-resonant pulses). ``'instantaneous'``: a rotation
            by the flip angle at the pulse center.
        max_pulse_segment
            Split pulses longer than this [s] into segments, so that relaxation also acts during them,
            see `mr1.pdg.lower`. None keeps pulses whole.
        rebuild
            When to build the plan again: ``'layout'`` when the event layout, device or model geometry
            changes, ``'always'`` on every call, ``'never'`` (a changed layout raises; call `build_plan`).
        m0_threshold
            Skip voxels with ``|m0|`` at or below this value. Set to ``None`` to keep all voxels
            (required when optimizing ``m0`` from zero, since masked voxels receive zero gradient).
        exchange_rate
            Rate [1/s] from pool 0 to pool 1. The reverse rate follows detailed balance using the equilibrium densities.
        diffusion_tensor
            Symmetric positive semidefinite diffusivity [m²/s], with final matrix axes in (z, y, x) coordinates.
        slice_samples
            Simulate every voxel at this many positions along z, spread evenly over its thickness
            ``fov.z / z``. A single position (the default) sees every pulse as at the center of the voxel.
            Several resolve the profile of slice-selective pulses within a thick voxel: a 2D map is then a
            slab of thickness ``fov.z``, which should extend beyond the slice (two to three slice
            thicknesses) with about 10 positions per slice thickness.
        transmit
            Transmit field of each channel `(channels, z, y, x)`, real or complex, relative to ``relative_b1``
            (its phase adds to the pulse phase), for the RF shims of the sequence: a pulse with shim weights ``w``
            sees ``relative_b1 · Σ_c w_c · transmit[c]``, one without a shim ``relative_b1 · Σ_c transmit[c]``.
            None: a single channel; RF shims of one channel then scale the pulses, others are ignored.

        magnetization_units, voxel_volume
            Magnetization convention and optional volumes [m³], see `make_voxels`.
        inflow
            Prescribed longitudinal input, see `LongitudinalInput`. Times start
            at the first simulated RF center, including when pulses are split.
            Input during finite pulses uses the same center-splitting approximation
            as relaxation; set ``max_pulse_segment`` and check convergence.
            Inflow disables signal-based pruning, since the prepass assumes no
            external input. This limits this initial implementation to short sequences.

        flow
            Spins that flow along z through the field of view, see `mr1.model.flow`.
        """
        super().__init__()
        if rebuild not in ('layout', 'always', 'never'):
            raise ValueError(f"rebuild must be 'layout', 'always' or 'never', got {rebuild!r}")
        fov = sequence.fov if fov is None else fov
        if fov is None:
            raise ValueError('The sequence has no FOV definition; pass the fov of the parameter maps')
        self.sequence = sequence
        self.fov = fov
        self.csm = csm.data if isinstance(csm, CsmData) else csm
        self.voxel_shape: VoxelShape = voxel_shape
        self.pruning = pruning
        self.pulses: PulseModel = pulses
        self.max_pulse_segment = max_pulse_segment
        self.rebuild: Rebuild = rebuild
        self.m0_threshold = m0_threshold
        self.slice_samples = slice_samples
        self.exchange_rate = None if exchange_rate is None else torch.as_tensor(exchange_rate)
        self.diffusion_tensor = diffusion_tensor

        self.transmit = transmit

        self.magnetization_units = magnetization_units
        self.voxel_volume = voxel_volume
        self.inflow = inflow
        self.flow = flow
        self.plan: ExecutionPlan | None = None
        """The execution plan, or None before the first call."""
        self._plan_key: tuple[Any, ...] | None = None

    def _apply(self, fn: Callable[[torch.Tensor], torch.Tensor], recurse: bool = True) -> Self:
        super()._apply(fn, recurse=recurse)
        for name in ('csm', 'transmit', 'voxel_volume', 'exchange_rate', 'diffusion_tensor'):
            value = getattr(self, name)
            if isinstance(value, torch.Tensor) and name not in self._buffers and name not in self._parameters:
                setattr(self, name, fn(value))
        if self.flow is not None and isinstance(self.flow.velocity, torch.Tensor):
            self.flow = dataclasses.replace(self.flow, velocity=fn(self.flow.velocity))
        if self.inflow is not None:
            values = fn(self.inflow.values)
            self.inflow = LongitudinalInput(self.inflow.times.to(device=values.device), values)
        if self.plan is not None:
            device = fn(torch.empty(0, device=self.plan.device)).device
            self.plan = self.plan.to(device)
            if self._plan_key is not None:
                self._plan_key = (self._plan_key[0], device, *self._plan_key[2:])
        return self

    def build_plan(
        self,
        m0: torch.Tensor,
        t1: torch.Tensor,
        t2: torch.Tensor,
        t2dash: torch.Tensor | None = None,
        adc: torch.Tensor | None = None,
        b0: torch.Tensor | None = None,
        relative_b1: torch.Tensor | None = None,
        initial: torch.Tensor | None = None,
        chemical_shift: torch.Tensor | None = None,
        exchange: torch.Tensor | None = None,
        tissues: SequenceType[Tissue] | None = None,
    ) -> ExecutionPlan:
        """Build the execution plan for these maps and the current sequence.

        Parameters
        ----------
        m0, t1, t2, t2dash, adc, b0, relative_b1, initial, chemical_shift, exchange
            Parameter maps, see `__call__`.
        tissues
            Tissues for the prepass. Default: the |m0|-weighted mean tissue and
            each tissue component (leading dimension of the maps), see `tissues_from_maps`.

        Returns
        -------
            The plan, also stored as `plan`.
        """
        maps = _pack_maps(m0, t1, t2, t2dash, adc, b0, relative_b1, initial, chemical_shift, exchange)
        maps = self._physics_maps(maps)
        events = lower(self.sequence, self.max_pulse_segment).to(m0.device)
        return self._build_plan(maps, events, tissues)

    def _physics_maps(self, maps: Maps) -> Maps:
        """Expand the tissue grid for the optional diffusion and exchange maps."""
        if self.diffusion_tensor is None and self.exchange_rate is None:
            return maps
        tensor = self.diffusion_tensor
        m0 = maps['m0']
        assert m0 is not None
        shape = maps_shape(maps)
        if tensor is not None:
            if tensor.shape[-2:] != (3, 3) or tensor.is_complex() or not tensor.is_floating_point():
                raise ValueError('diffusion_tensor must contain real floating-point 3 x 3 matrices')
            scalar_adc = maps.get('adc')
            if scalar_adc is not None and bool((scalar_adc != 0).any()):
                raise ValueError('Specify either adc or diffusion_tensor')
            with torch.no_grad():
                scale = tensor.abs().amax(dim=(-2, -1))
                asymmetry = (tensor - tensor.mT).abs().amax(dim=(-2, -1))
                if not torch.isfinite(tensor).all() or (asymmetry > 1e-6 * scale).any():
                    raise ValueError('diffusion_tensor must be finite and symmetric')
                # Bound the batch size passed to cuSOLVER on full-volume maps.
                invalid_psd = tensor.new_zeros((), dtype=torch.bool)
                for batch in tensor.reshape(-1, 3, 3).split(8192):
                    matrix = batch.double()
                    eigenvalues = torch.linalg.eigvalsh((matrix + matrix.mT) * 0.5)
                    invalid_psd |= (eigenvalues[:, 0] < -1e-6 * eigenvalues.abs().amax(-1)).any()
                if invalid_psd:
                    raise ValueError('diffusion_tensor must be positive semidefinite')
            m0 = m0.to(torch.promote_types(m0.dtype, tensor.dtype))
            shape = torch.broadcast_shapes(shape, tensor.shape[:-2])
        if self.exchange_rate is not None:
            if maps.get('exchange') is not None:
                raise ValueError('Specify either exchange or exchange_rate')
            if self.exchange_rate.is_complex() or self.exchange_rate.dtype == torch.bool:
                raise ValueError('exchange_rate must be real')
            m0 = m0.to(torch.promote_types(m0.dtype, self.exchange_rate.dtype))
            shape = torch.broadcast_shapes(shape, self.exchange_rate.shape)
            if len(shape) != 4 or shape[0] != 2 or self.exchange_rate.ndim > 3:
                raise ValueError('exchange_rate requires exactly two tissue pools and a scalar or spatial rate')
            density = m0.expand(shape).abs()
            rate = self.exchange_rate.to(device=m0.device)
            if (
                not torch.isfinite(rate).all()
                or (rate < 0).any()
                or ((density[1] == 0) & (density[0] != 0) & (rate > 0)).any()
            ):
                raise ValueError(
                    'Exchange requires finite nonnegative rates and a populated destination for nonzero flux'
                )
            # Detailed balance divides by the destination density twice in the
            # density derivative. Check both quantities in the execution dtype
            # before handing a potentially infinite generator to matrix_exp.
            dtype = simulation_dtype(m0, *maps.values())
            forward = rate.to(dtype).expand(shape[-3:])
            source, destination = density.to(dtype)
            denominator = torch.where(destination > 0, destination, 1)
            backward = forward * source / denominator
            with torch.no_grad():
                if not torch.isfinite(backward / denominator).all() or not torch.isfinite(backward).all():
                    raise ValueError('Reverse exchange rate or its density derivative exceeds the simulation precision')
            # The PDG readout applies the entire pathway history to the receiving pool.
            # Its deferred phase and reversible dephasing must agree across transferring pools.
            transferring = (rate > 0) & (density[0] > 0)
            for name in ('b0', 't2dash'):
                field = maps.get(name)
                if field is not None:
                    a, b = field.expand(shape).unbind()
                    if (transferring & (a != b)).any():
                        raise ValueError(f'Longitudinal exchange requires shared {name} across exchanging pools')
            zero = torch.zeros_like(forward)
            phase = m0 / torch.where(m0.abs() > 0, m0.abs(), 1)
            maps = dict(
                maps,
                pool_phase=phase,
                exchange=torch.stack((torch.stack((zero, backward)), torch.stack((forward, zero)))),
            )
            m0 = m0.abs()
        return dict(maps, m0=m0.expand(shape), diffusion_tensor=tensor)

    def _plan_rebuild_key(self, events: EventSequence, maps: Maps, device: torch.device) -> tuple[Any, ...]:
        """Get what the plan depends on besides the parameters: the event layout, the voxel grid and the settings."""
        adc = bytes(events.adc.tolist())
        grid = tuple(maps_shape(maps)[-3:])
        settings = (
            self.pruning,
            self.pulses,
            self.voxel_shape,
            self.fov.zyx,
            self.slice_samples,
            self.magnetization_units,
            self.inflow is not None,
            self.flow is not None,
        )
        return (events.event_counts, device, adc, grid, maps.get('diffusion_tensor') is not None, *settings)

    def _build_plan(
        self, maps: Maps, events: EventSequence, tissues: SequenceType[Tissue] | None = None
    ) -> ExecutionPlan:
        if not events.acquisitions:
            raise ValueError('The sequence has no ADC samples after its first RF pulse')
        with torch.no_grad():
            voxels, motion = self._voxels(maps, events, None)
        tissues = tissues_from_voxels(voxels) if tissues is None else tissues
        pruning = self.pruning if self.inflow is None else Pruning.none()
        self.plan = build_plan(events, tissues, voxels, pruning, self.pulses, motion)
        self._plan_key = self._plan_rebuild_key(events, maps, self.plan.device)
        return self.plan

    def __call__(
        self,
        m0: torch.Tensor,
        t1: torch.Tensor,
        t2: torch.Tensor,
        t2dash: torch.Tensor | None = None,
        adc: torch.Tensor | None = None,
        b0: torch.Tensor | None = None,
        relative_b1: torch.Tensor | None = None,
        initial: torch.Tensor | None = None,
        chemical_shift: torch.Tensor | None = None,
        exchange: torch.Tensor | None = None,
    ) -> tuple[torch.Tensor]:
        """Simulate k-space data.

        All maps broadcast to `(*tissues, z, y, x)`; tissue components of a
        voxel add up. SI units.

        Parameters
        ----------
        m0
            Equilibrium magnetization, real or complex. Per-cell moment by default;
            density in ``magnetization_units='density'`` mode.
        t1
            Longitudinal relaxation time [s].
        t2
            Transverse relaxation time [s].
        t2dash
            Reversible dephasing time T2' [s]. Default: none.
        adc
            Apparent diffusion coefficient [m²/s]. Default: none.
        b0
            Off-resonance [Hz]. Default: none.
        relative_b1
            Relative transmit field, real or complex. Default: 1.
        initial
            Longitudinal magnetization at the first pulse, real. Default: ``m0``, relaxed.
            For hyperpolarized components, this is their magnetization and ``m0`` is negligible.
        chemical_shift
            Chemical shift [Hz] of each component. Default: none.
        exchange
            Exchange rates between pools [1/s], `(pools, pools)` or `(pools, pools, z, y, x)` for maps
            `(pools, z, y, x)`: ``exchange[p, q]`` from pool ``q`` to pool ``p``, the diagonal a loss rate.
            Longitudinal magnetization exchanges; transverse magnetization is only lost to pools of
            another chemical shift. Default: none.

        Returns
        -------
            k-space data `(other, coils, k2, k1, k0)` of the imaging acquisitions, readout lines sorted by their
            labels as in `mr2.data.KData` (see `kdata` for other acquisitions).
        """
        return super().__call__(m0, t1, t2, t2dash, adc, b0, relative_b1, initial, chemical_shift, exchange)

    def forward(
        self,
        m0: torch.Tensor,
        t1: torch.Tensor,
        t2: torch.Tensor,
        t2dash: torch.Tensor | None = None,
        adc: torch.Tensor | None = None,
        b0: torch.Tensor | None = None,
        relative_b1: torch.Tensor | None = None,
        initial: torch.Tensor | None = None,
        chemical_shift: torch.Tensor | None = None,
        exchange: torch.Tensor | None = None,
    ) -> tuple[torch.Tensor]:
        """Apply forward of PDGSignalModel.

        .. note::
            Prefer calling the instance of the PDGSignalModel as ``operator(x)`` over directly calling this method.
        """
        data, _, _ = self._simulate(
            _pack_maps(m0, t1, t2, t2dash, adc, b0, relative_b1, initial, chemical_shift, exchange)
        )
        return (data,)

    def kdata(
        self,
        m0: torch.Tensor,
        t1: torch.Tensor,
        t2: torch.Tensor,
        t2dash: torch.Tensor | None = None,
        adc: torch.Tensor | None = None,
        b0: torch.Tensor | None = None,
        relative_b1: torch.Tensor | None = None,
        initial: torch.Tensor | None = None,
        chemical_shift: torch.Tensor | None = None,
        exchange: torch.Tensor | None = None,
        acquisition_filter_criterion: AcquisitionFilter | None = is_image_acquisition,
    ) -> KData:
        """Simulate k-space data with header and trajectory.

        Parameters
        ----------
        m0, t1, t2, t2dash, adc, b0, relative_b1, initial, chemical_shift, exchange
            Parameter maps, see `__call__`.
        acquisition_filter_criterion
            Function of an ``ismrmrd.Acquisition`` which returns True if the acquisition should be included,
            or None to include all, as in `mr2.data.KData.from_file`. The flags come from the Pulseq labels
            ``NAV``, ``REV``, ``NOISE``, ``REF`` and ``IMA``; the default leaves out noise, navigator and
            calibration acquisitions.

        Returns
        -------
            The data as `mr2.data.KData`, with the nominal trajectory of the current sequence. The encoding
            and reconstruction FOV are the encoding FOV, and both matrices are the k-space coverage of the
            trajectory (see `mr1.seq.layout.encoding_matrix`); the ``ReconMatrix`` definition is not used.
            The header also holds, for every acquisition, the start of its ADC from the start of the sequence
            (``acq_info.acquisition_time_stamp`` [s]) and its dwell time (``acq_info.sample_time_us``), and
            the ``TE``, ``TR``, ``TI`` and ``Name`` definitions of the sequence as ``te``, ``tr``, ``ti`` and
            ``protocol_name``.
        """
        maps = _pack_maps(m0, t1, t2, t2dash, adc, b0, relative_b1, initial, chemical_shift, exchange)
        data, events, layout = self._simulate(maps, acquisition_filter_criterion)
        # nominal; differentiable with respect to the sequence, with a fixed order of the lines
        k = events.kspace()[events.adc.to(events.device), :3]
        trajectory = layout.as_trajectory(k).to(device=data.device, dtype=data.real.dtype)
        header = copy.deepcopy(layout.header).to(data.device)
        header.encoding_matrix = header.recon_matrix = encoding_matrix(trajectory)
        definitions = self.sequence.definitions
        for name in ('te', 'tr', 'ti'):
            if (value := definitions.get(name.upper())) is not None:
                setattr(header, name, torch.as_tensor(value, dtype=torch.float64).reshape(-1).tolist())
        if (protocol_name := definitions.get('Name')) is not None:
            header.protocol_name = str(protocol_name)
        result = KData(header, data, trajectory)
        # mr2 containers may reduce repeats with an absolute tolerance. SI volume
        # integration can put distinct ADC samples below that tolerance. Preserve
        # the actual raw samples, their gradients, and their full acquisition grid.
        result.data = data
        return result

    def _simulate(
        self, maps: Maps, acquisition_filter_criterion: AcquisitionFilter | None = is_image_acquisition
    ) -> tuple[torch.Tensor, EventSequence, ReadoutLayout]:
        """Simulate; return the data, the lowered sequence and the readout layout of the current sequence."""
        maps = self._physics_maps(maps)
        device = maps['m0'].device  # ty: ignore[missing-union-attribute]
        events = lower(self.sequence, self.max_pulse_segment).to(device)
        plan = self.plan
        key = self._plan_rebuild_key(events, maps, device)
        stale = plan is None or self._plan_key != key
        if self.rebuild == 'never' and stale and plan is not None:
            raise ValueError("The sequence layout or model settings changed; call build_plan (rebuild='never')")
        if stale or self.rebuild == 'always':
            plan = self._build_plan(maps, events)
        assert plan is not None  # mypy
        encoding_fov = self.fov if self.sequence.fov is None else self.sequence.fov
        layout = ReadoutLayout(
            events.acquisitions, events.labels, encoding_fov, acquisition_filter_criterion, events.acq_info
        )
        voxels, motion = self._voxels(maps, events, self.csm)
        signal = execute(plan, events, voxels, voxel_motion=motion, pulses=self.pulses)
        return layout.reshape(signal), events, layout

    def _voxels(self, maps: Maps, events: EventSequence, csm: torch.Tensor | None) -> tuple[Voxels, VoxelMotion | None]:
        """Get the voxels to simulate, and with flow, their motion."""
        if self.flow is None:
            voxels = make_voxels(
                maps,
                self.fov,
                csm=csm,
                voxel_shape=self.voxel_shape,
                m0_threshold=self.m0_threshold,
                slice_samples=self.slice_samples,
                transmit=self.transmit,
                magnetization_units=self.magnetization_units,
                voxel_volume=self.voxel_volume,
                inflow=self.inflow,
            )
            return voxels, None
        if self.transmit is not None or self.inflow is not None or self.diffusion_tensor is not None:
            raise ValueError('Flow does not support transmit maps, longitudinal input or tensor diffusion')
        if self.magnetization_units != 'voxel' or self.voxel_volume is not None:
            raise ValueError('Flow requires voxel magnetization without custom volumes')
        duration = float(event_boundaries(events)[-1].detach())
        start = float(pulse_times(events)[0, 0].detach()) if self.pulses == 'shaped' else 0.0
        packets = flow_voxels(
            maps,
            self.fov,
            self.flow,
            duration,
            csm=csm,
            voxel_shape=self.voxel_shape,
            m0_threshold=self.m0_threshold,
            samples=self.slice_samples,
            start_time=start,
        )
        return packets.voxels, packets.motion


def simulate(
    sequence: Sequence,
    phantom: SimPhantom,
    csm: CsmData | torch.Tensor | None = None,
    **options: Any,
) -> KData:
    """Simulate a sequence on a phantom.

    Parameters
    ----------
    sequence
        The sequence.
    phantom
        The phantom; its FOV and voxel shape are used.
    csm
        Coil sensitivities, see `PDGSignalModel`.
    options
        Further arguments of `PDGSignalModel`, e.g. ``pruning``.

    Returns
    -------
        The simulated `mr2.data.KData`.
    """
    options.setdefault('magnetization_units', phantom.magnetization_units)
    options.setdefault('voxel_volume', phantom.voxel_volume)
    options.setdefault('inflow', phantom.inflow)
    model = PDGSignalModel(sequence, csm, phantom.fov, phantom.voxel_shape, **options)
    return model.kdata(**phantom.maps())  # ty: ignore[invalid-argument-type]
