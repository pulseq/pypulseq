"""Lowering of block sequences to the event sequence the PDG engine simulates.

RF pulses become rotations at their centers, every ADC sample ends an event,
and gradient moments are integrated exactly. Each pulse also keeps its shape on
the RF raster with the gradient moments during it, for finite-duration pulses.
Differentiable with respect to all event
tensors and block durations; only the order of events is fixed. Lowering checks
only what it relies on: block durations, and events that end within their block.

Sense of rotation: Pulseq describes RF and ADC for spins that precess as
``exp(+2πi f t)``: a pulse is ``signal · exp(i (phase_offset + 2π f t))`` and the
receiver demodulates with ``exp(-i (phase_offset + 2π f t))``, ``t`` from the start
of the RF shape or of the ADC; the phase of an RF shim weight adds to the pulse phase.
Raw scanner data follow this sense. The engine
simulates the mirror image, spins that precess as ``exp(-2πi (f t + k·r))``, and so
returns the conjugate: k-space as `mr2.data.KData` holds it (mr2 conjugates
scanner data when it reads them). Lowering therefore conjugates all RF and ADC
phases and RF shim weights: this module is the only place where the two senses meet.
"""

from __future__ import annotations

import dataclasses
import itertools
import math
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

import numpy as np
import torch
from typing_extensions import Self

from mr1._func import differentiated, unwrapped
from mr1._warn import warn
from mr1.seq.events import ADC, EPS, RF, ArbitraryGradient, PulseRole, RFShim, pulse_role
from mr1.seq.layout import label_values
from mr1.seq.timing import Timing, stack_scalars

if TYPE_CHECKING:
    from mr1.seq.sequence import Block, Sequence


@dataclass(frozen=True, eq=False)
class PulseShapes:
    """Distinct finite-duration RF pulse shapes as cells, indexed by repetition.

    Each repetition plays one stored shape ``index[r]`` rotated by the constant RF phase ``phase[r]`` [rad].
    Without ``index`` or ``phase``, every repetition has its own shape in order with zero phase offset.
    """

    rotation: torch.Tensor
    """Complex rotation of each RF cell of each distinct shape, ``2π · signal · dt`` with frequency
    modulation [rad], `(cells,)`."""
    steps: torch.Tensor
    """Gradient moment [cycles/m] in (z, y, x) order and duration [s] of each RF cell, `(cells, 4)`."""
    counts: tuple[int, ...]
    """Number of RF cells of each distinct shape."""
    halves: torch.Tensor
    """Gradient moment and duration from pulse start to center and center to end, `(repetitions, 2, 4)`.
    The events already contain them, so the pulse rotation is taken relative to them."""
    index: tuple[int, ...] = ()
    """Stored shape played by each repetition, `(repetitions,)`. Empty: ``(0, 1, ..., len(counts) - 1)``."""
    phase: torch.Tensor | None = None
    """Constant RF phase offset of each repetition relative to its shape [rad], `(repetitions,)`. None: zero."""

    first_halves: torch.Tensor | None = None
    """First moment of the gradient of each half about its middle, ``∫ (t - middle) G(t) dt`` [cycles s/m],
    `(repetitions, 2, 3)`: what spins moving with constant velocity pick up besides the moment at the middle.
    None: zero."""

    def __post_init__(self) -> None:
        """Check shapes."""
        if any(c <= 0 for c in self.counts):
            raise ValueError('counts must be positive')
        n_shapes, cells = len(self.counts), sum(self.counts)
        if not self.index:
            object.__setattr__(self, 'index', tuple(range(n_shapes)))
        reps = len(self.index)
        if any(not 0 <= i < n_shapes for i in self.index):
            raise ValueError('index must refer to stored shapes')
        if self.rotation.shape != (cells,):
            raise ValueError('rotation needs shape (cells,), matching counts')
        if self.steps.shape != (cells, 4):
            raise ValueError('steps needs shape (cells, 4)')
        if self.halves.shape != (reps, 2, 4):
            raise ValueError('halves needs shape (repetitions, 2, 4)')
        if self.phase is not None and self.phase.shape != (reps,):
            raise ValueError('phase needs shape (repetitions,)')

        if self.first_halves is not None and self.first_halves.shape != (reps, 2, 3):
            raise ValueError('first_halves needs shape (repetitions, 2, 3)')

    def __len__(self) -> int:
        """Return the number of repetitions."""
        return len(self.index)

    def repetition_rotation(self, repetition: int) -> torch.Tensor:
        """Get the complex cell rotations of one repetition, with its constant RF phase applied."""
        shape = self.index[repetition]
        start = sum(self.counts[:shape])
        rot = self.rotation[start : start + self.counts[shape]]
        if self.phase is None:
            return rot
        return rot * torch.polar(torch.ones((), dtype=self.phase.dtype, device=rot.device), self.phase[repetition])

    def to(self, device: torch.device | str | None = None) -> Self:
        """Move all tensors to ``device``."""
        return dataclasses.replace(
            self,
            rotation=self.rotation.to(device),
            steps=self.steps.to(device),
            halves=self.halves.to(device),
            phase=None if self.phase is None else self.phase.to(device),
            first_halves=None if self.first_halves is None else self.first_halves.to(device),
        )


# A stdlib dataclass: per-repetition and per-event fields do not broadcast like the fields of `mr2.data.Dataclass`.
@dataclass(frozen=True, eq=False)
class EventSequence:
    """A sequence lowered to repetitions of an instantaneous pulse followed by events.

    Built by `mr1.pdg.lower`; users describe sequences with
    blocks. Per-repetition tensors have length ``len(event_counts)``,
    per-event tensors ``sum(event_counts)``. The ADC samples at the end of an
    event; the gradient moment of an event accumulates during it. All
    floating-point tensors may require gradients. The event layout
    (``event_counts`` and ``adc``) is fixed by a compiled execution plan.
    """

    angle: torch.Tensor
    """Flip angle of each pulse [rad], `(repetitions,)`."""
    phase: torch.Tensor
    """Phase of each pulse [rad], `(repetitions,)`."""
    event_time: torch.Tensor
    """Duration of each event [s], `(events,)`."""
    gradm: torch.Tensor
    """Gradient moment of each event [cycles/m], `(events, 3)` in (z, y, x) order."""
    adc: torch.Tensor
    """ADC sample at the end of each event, bool `(events,)`."""
    adc_phase: torch.Tensor
    """Receiver phase of each event [rad], `(events,)`."""
    event_counts: tuple[int, ...]
    """Number of events of each repetition."""
    roles: tuple[PulseRole, ...] = ()
    """Role of each pulse in the nominal k-space trajectory. Empty: every pulse excites."""
    acquisitions: tuple[int, ...] = ()
    """ADC samples of each acquisition (readout line), in time order, as lowering finds them."""
    labels: Mapping[str, torch.Tensor] = field(default_factory=dict)
    """Labels of each acquisition (names of `mr2.data.AcqIdx`, e.g. ``k1``, ``slice``), `(acquisitions,)`."""
    acq_info: Mapping[str, torch.Tensor] = field(default_factory=dict)
    """Further fields of `mr2.data.AcqInfo` of each acquisition, `(acquisitions,)`, without gradients:
    ``acquisition_time_stamp``, the start of the ADC from the start of the sequence [s], and ``sample_time_us``,
    the dwell time [µs]. Sample ``n`` of an acquisition is taken ``(n + 0.5)`` dwell times after its start."""
    pulses: PulseShapes | None = None
    """Finite-duration RF pulse shapes for ``pulses='shaped'``. None: instantaneous only."""
    rf_shims: torch.Tensor | None = None
    """Distinct transmit weights of the pulses, complex `(shims, channels)`, in the engine's sense of rotation (the
    conjugate of Pulseq's weights); a pulse without an RF shim has weight 1 on every channel. None: no RF shims."""
    rf_shim_index: tuple[int, ...] = ()
    """Row of `rf_shims` of each pulse, one per repetition; empty without RF shims."""

    first_moment: torch.Tensor | None = None
    """First moment of the gradient of each event about its middle, ``∫ (t - middle) G(t) dt`` [cycles s/m],
    `(events, 3)`: the phase of spins moving with constant velocity through the event. None: zero, the gradient of
    every event is symmetric about its middle."""
    time_zero: torch.Tensor | None = None
    """Time of the center of the first pulse after the start of the first event [s], a scalar; not zero when
    ``max_segment`` splits the first pulse. The times of moving voxels count from it. None: zero."""

    def __post_init__(self) -> None:
        """Check shapes."""
        if not self.event_counts or any(c <= 0 for c in self.event_counts):
            raise ValueError('event_counts must be nonempty and positive')
        reps, events = len(self.event_counts), sum(self.event_counts)
        if self.angle.shape != (reps,) or self.phase.shape != (reps,):
            raise ValueError('angle and phase need shape (repetitions,)')
        if self.event_time.shape != (events,) or self.adc.shape != (events,) or self.adc_phase.shape != (events,):
            raise ValueError('event_time, adc and adc_phase need shape (events,)')
        if self.gradm.shape != (events, 3):
            raise ValueError('gradm needs shape (events, 3)')
        if self.first_moment is not None and self.first_moment.shape != (events, 3):
            raise ValueError('first_moment needs shape (events, 3)')
        if self.time_zero is not None and self.time_zero.shape != ():
            raise ValueError('time_zero needs to be a scalar')
        if self.roles and len(self.roles) != reps:
            raise ValueError('roles needs one entry per repetition')
        if self.acquisitions and self.adc.device.type == 'cpu' and sum(self.acquisitions) != int(self.adc.sum()):
            raise ValueError('acquisitions must add up to the number of ADC samples')
        if any(value.shape != (len(self.acquisitions),) for value in (*self.labels.values(), *self.acq_info.values())):
            raise ValueError('labels and acq_info need shape (acquisitions,)')
        if self.pulses is not None and len(self.pulses) != reps:
            raise ValueError('pulses needs one entry per repetition')
        if self.rf_shims is None:
            if self.rf_shim_index:
                raise ValueError('rf_shim_index needs rf_shims')
        elif self.rf_shims.ndim != 2 or self.rf_shims.shape[1] == 0 or len(self.rf_shim_index) != reps:
            raise ValueError('rf_shims needs shape (shims, channels) and rf_shim_index one entry per repetition')
        elif not all(0 <= i < len(self.rf_shims) for i in self.rf_shim_index):
            raise ValueError('rf_shim_index must index rows of rf_shims')

    def __len__(self) -> int:
        """Return the number of repetitions."""
        return len(self.event_counts)

    @property
    def device(self) -> torch.device:
        """Device of the sequence tensors."""
        return self.event_time.device

    def to(self, device: torch.device | str | None = None) -> Self:
        """Move all tensors to ``device``; labels and acquisition information stay on the CPU."""
        changes: dict[str, Any] = {
            f.name: value.to(device)
            for f in dataclasses.fields(self)
            if isinstance(value := getattr(self, f.name), torch.Tensor)
        }
        if self.pulses is not None:
            changes['pulses'] = self.pulses.to(device)
        return dataclasses.replace(self, **changes)

    def kspace(self) -> torch.Tensor:
        """Nominal trajectory (k [cycles/m], dephasing time [s]) at the end of every event, `(events, 4)`.

        Excitation pulses reset to the origin, refocusing pulses mirror the position, others leave it.
        """
        position = self.gradm.new_zeros(4)
        steps = torch.cat((self.gradm, self.event_time[:, None]), dim=1).split(self.event_counts)
        result = []
        for r, step in enumerate(steps):
            role = self.roles[r] if self.roles else 'excitation'
            if role == 'refocusing':
                position = -position
            elif role == 'excitation':
                position = torch.zeros_like(position)
            trajectory = position + step.cumsum(0)
            if len(trajectory):
                position = trajectory[-1]
            result.append(trajectory)
        return torch.cat(result)


def _wrap(phase: torch.Tensor) -> torch.Tensor:
    """Wrap phases [rad] to [-π, π), keeping their precision when a later cast narrows them."""
    return torch.remainder(phase + math.pi, 2 * math.pi) - math.pi


_GridKey = tuple[str, object, object]


def _key(tensor: torch.Tensor) -> object:
    """Compare constants by value. Differentiated tensors can have equal values but different derivatives."""
    if differentiated(tensor):
        # Tensors hash by identity. Keep the tensor itself alive, including temporary rotation matrices.
        return tensor
    value = unwrapped(tensor).detach()
    return value.item() if value.ndim == 0 else (value.shape, tuple(value.flatten().tolist()))


def _rf_grid_key(rf: RF) -> _GridKey:
    """Key of the RF sample grid (edges relative to delay)."""
    if rf.explicit:
        assert rf.time is not None
        return ('explicit', _key(rf.time), _key(rf.dwell))
    return ('dwell', _key(rf.dwell), len(rf.signal))


def _block_grad_key(block: Block) -> tuple[Any, ...] | None:
    """Key of all gradients played during a block, including its rotation; None if no gradients."""
    grads = tuple(
        None
        if g is None
        else (
            type(g),
            g.oversampled if isinstance(g, ArbitraryGradient) else None,
            tuple((name, _key(t)) for name, t in g.tensors()),
        )
        for g in (block.gz, block.gy, block.gx)
    )
    if grads == (None, None, None):
        return None
    rotation = None if block.rotation is None else _key(block.rotation.as_matrix())
    return (*grads, rotation)


@dataclass(frozen=True)
class _RFShape:
    """Rasterized base RF shape before per-repetition constant phase and gradient steps."""

    rotation: torch.Tensor
    edges: torch.Tensor
    integral: torch.Tensor
    bounds: tuple[int, ...]
    grid: _GridKey


def _rasterize_rfs(
    rfs: list[RF], larmor: float | None, max_segment: float | None, device: torch.device
) -> tuple[list[_RFShape], list[int]]:
    """Rasterize each distinct RF once, batching those on the same grid. Return shapes and their occurrence indices.

    The rotation includes the carrier but not the constant phase. The unmodulated integral includes
    zero-width explicit intervals so that their timing derivatives survive.
    """
    groups: dict[_GridKey, list[tuple[int, RF]]] = {}
    distinct: dict[tuple[object, ...], int] = {}
    indices = []
    for rf in rfs:
        grid = _rf_grid_key(rf)
        key = (_key(rf.signal), grid, _key(rf.freq_offset), None if larmor is None else _key(rf.freq_ppm))
        if (base := distinct.get(key)) is None:
            base = len(distinct)
            distinct[key] = base
            groups.setdefault(grid, []).append((base, rf))
        indices.append(base)

    shapes: dict[int, _RFShape] = {}
    for gkey, members in groups.items():
        signal = torch.stack([rf.signal.to(device, torch.complex128) for _, rf in members])
        rf0 = members[0][1]
        if gkey[0] == 'explicit':
            assert rf0.time is not None
            dwell = float(unwrapped(rf0.dwell).detach())
            steps = unwrapped(rf0.time).detach().diff().tolist()
            cells = tuple(max(1, round(step / dwell)) if step > 0 else 0 for step in steps)
            if not any(cells):  # all samples at one time: one cell of zero length
                cells = (1, *cells[1:])
            time = rf0.time.to(device, torch.float64)
            piece = torch.repeat_interleave(torch.arange(len(cells), device=device), torch.tensor(cells, device=device))
            count = torch.tensor(cells, dtype=torch.float64, device=device)[piece]
            first = torch.cat([torch.arange(m, dtype=torch.float64, device=device) for m in cells if m])
            lo, hi = first / count, (first + 1) / count  # the cell within its piece, as fractions
            start, step = time[piece], time.diff()[piece]
            edges = torch.cat((start + lo * step, time[-1:]))
            midpoints = start + (lo + hi) / 2 * step
            s0, s1 = signal[:, piece], signal[:, piece + 1]
            area = step * (hi - lo) * (s0 + (s1 - s0) * (lo + hi) / 2)
            integrals = (time.diff() * (signal[:, :-1] + signal[:, 1:]) / 2).sum(-1)
        else:
            dwell = rf0.dwell.to(device, torch.float64)
            edges = torch.arange(signal.shape[1] + 1, dtype=torch.float64, device=device) * dwell
            midpoints = (edges[:-1] + edges[1:]) / 2
            area = dwell * signal
            integrals = area.sum(-1)
        frequency = torch.stack([rf.offsets(larmor)[0].to(device, torch.float64) for _, rf in members])[:, None]
        carrier = 2 * math.pi * frequency * midpoints
        # polar, not exp of a complex tensor: complex128 exp fails on some CUDA drivers.
        rotation = 2 * math.pi * (area * torch.polar(torch.ones_like(carrier), carrier)).conj()
        n_cells = len(edges) - 1
        segs = (
            1
            if max_segment is None
            else min(n_cells, max(1, math.ceil(float(unwrapped(edges[-1] - edges[0]).detach()) / max_segment - EPS)))
        )
        bounds = tuple(round(i * n_cells / segs) for i in range(segs + 1))
        for row, (idx, _) in enumerate(members):
            shapes[idx] = _RFShape(rotation[row], edges, integrals[row], bounds, gkey)
    return [shapes[i] for i in range(len(distinct))], indices


def _unique_pulse_shapes(
    timing: Timing, bases: list[_RFShape], rf_base: list[int], offsets: torch.Tensor, delays: torch.Tensor
) -> tuple[list[torch.Tensor], list[tuple[int, int | None]], list[int]]:
    """Pair each base RF with its gradient query. Different RF amplitudes can share a query on the same grid.

    Return the queries, distinct (base, query) pairs in storage order and the stored segment of each repetition.
    """
    # Any differentiated timing, gradient, or rotation means boundary-touching edges may differentiate across blocks.
    boundary_diff = (
        differentiated(timing.start, timing.duration)
        or (timing.rotations is not None and differentiated(timing.rotations))
        or any(differentiated(t, v) for w in timing.waveforms.values() for _, t, v in w.groups)
    )
    delays_host = unwrapped(delays).detach().tolist()
    block_durs = unwrapped(timing.duration[timing.rf_index]).detach().tolist()
    base_span = [(float(unwrapped(s.edges[0]).detach()), float(unwrapped(s.edges[-1]).detach())) for s in bases]

    queries: list[torch.Tensor] = []
    query_index: dict[object, int] = {}
    stored: dict[tuple[int, int | None], int] = {}
    index: list[int] = []
    n_segments = 0
    for p, (block, rf, base) in enumerate(zip(timing.rf_blocks, timing.rfs, rf_base, strict=True)):
        shape = bases[base]
        lo, hi = base_span[base]
        start, end = delays_host[p] + lo, delays_host[p] + hi
        strict = boundary_diff or differentiated(rf.delay, shape.edges)
        if strict:
            in_block = start > EPS and end < block_durs[p] - EPS
        else:
            in_block = start >= 0.0 and end <= block_durs[p] + EPS
        gradients = _block_grad_key(timing.blocks[block])
        query = None
        if not in_block or gradients is not None:
            # At a boundary the neighbouring block can contribute, even just to a derivative.
            key = (shape.grid, _key(rf.delay), gradients) if in_block else block
            if (query := query_index.get(key)) is None:
                query = len(queries)
                query_index[key] = query
                queries.append(offsets[p] + shape.edges)

        pair = (base, query)
        count = len(shape.bounds) - 1
        if pair not in stored:
            stored[pair] = n_segments
            n_segments += count
        index.extend(range(stored[pair], stored[pair] + count))
    return queries, list(stored), index


def _first_moments(timing: Timing, times: torch.Tensor, gradm: torch.Tensor) -> torch.Tensor:
    """Gradient first moments about the midpoint of each interval along the last time axis."""
    moments = timing.moments(times.flatten(), first=True).reshape(*times.shape, 3)
    midpoints = (times[..., 1:] + times[..., :-1]) / 2
    return moments.diff(dim=-2) - midpoints[..., None] * gradm


def pulses(
    timing: Timing, larmor: float | None = None, max_segment: float | None = None
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, tuple[PulseRole, ...], tuple[int, ...], PulseShapes]:
    """Get the pulse of every repetition, splitting pulses longer than ``max_segment`` into segments.

    Returns ``(center, angle, phase, roles, source, shapes)`` where ``source`` is the pulse (index into
    ``timing.rfs``) of each repetition and ``shapes`` is a `PulseShapes` holding each distinct RF shape indexed by
    repetition. A segment is centered on its midpoint; the segment holding
    the original pulse center keeps the pulse's role, the others get ``'none'``.
    """
    device = timing.device
    bases, rf_base = _rasterize_rfs(timing.rfs, larmor, max_segment, device)
    delays = stack_scalars([rf.delay for rf in timing.rfs], device)
    offsets = timing.start[timing.rf_index] + delays
    queries, stored, index = _unique_pulse_shapes(timing, bases, rf_base, offsets, delays)

    # Pack whole waveforms once. Splitting changes only the cell counts and repetition indices.
    rotations = torch.cat([bases[b].rotation for b, _ in stored])
    counts = tuple(hi - lo for b, _ in stored for lo, hi in itertools.pairwise(bases[b].bounds))
    first = torch.stack([bases[b].edges[lo] for b, _ in stored for lo in bases[b].bounds[:-1]])
    last = torch.stack([bases[b].edges[hi] for b, _ in stored for hi in bases[b].bounds[1:]])

    rf_centers = stack_scalars([rf.center for rf in timing.rfs], device)
    freq_phase = [rf.offsets(larmor) for rf in timing.rfs]
    frequency = stack_scalars([f for f, _ in freq_phase], device)
    shape_phase = -stack_scalars([p for _, p in freq_phase], device)
    integral = torch.stack([s.integral for s in bases])
    base_angle = 2 * math.pi * integral.abs()
    angle_host = unwrapped(base_angle).detach().tolist() if any(rf.use == 'undefined' for rf in timing.rfs) else None
    roles = tuple(
        pulse_role(rf.use, 0.0 if angle_host is None else angle_host[b])
        for rf, b in zip(timing.rfs, rf_base, strict=True)
    )
    center = offsets + rf_centers
    angle = base_angle[rf_base]
    phase = shape_phase - 2 * math.pi * frequency * rf_centers - integral.angle()[rf_base]

    pulse_of = tuple(range(len(rf_base)))
    if len(index) == len(rf_base):
        first, last = offsets + first[index], offsets + last[index]
    else:
        # Whole pulses retain their nominated center and unmodulated flip angle. Only split pulses
        # use segment midpoints and the carrier-modulated sum of the cells.
        sizes = np.array([len(bases[b].bounds) - 1 for b in rf_base])
        source_index = np.repeat(np.arange(len(sizes)), sizes)
        pulse_of = tuple(source_index.tolist())
        source = torch.as_tensor(source_index, device=device)
        split = torch.as_tensor(sizes > 1, device=device)[source]
        first, last = offsets[source] + first[index], offsets[source] + last[index]
        total = torch.stack([part.sum() for part in rotations.split(counts)])[index]
        angle = torch.where(split, total.abs(), angle[source])
        shape_phase = shape_phase[source]
        phase = torch.where(split, total.angle() + shape_phase, phase[source])

        # An internal boundary belongs to the later segment. Clamp a center on the final edge to the last.
        starts = np.cumsum(sizes) - sizes
        before = unwrapped(last <= center[source]).tolist()
        owner = np.minimum(np.add.reduceat(before, starts), sizes - 1)
        expanded: list[PulseRole] = ['none'] * len(index)
        for i, role in zip(starts + owner, roles, strict=True):
            expanded[i] = role
        roles = tuple(expanded)
        center = torch.where(split, (first + last) / 2, center[source])

    # The same gradient query can supply several complete waveforms, regardless of segmentation.
    times = torch.stack((first, center, last), dim=1)
    parts = [times.flatten(), *queries]
    moments, *edges = timing.moments(torch.cat(parts)).split([len(t) for t in parts])
    halves = torch.cat((moments.reshape(-1, 3, 3), times[..., None]), dim=-1).diff(dim=1)
    gradients = [m.diff(dim=0) for m in edges]
    steps = []
    for b, query in stored:
        dt = bases[b].edges.diff()
        grad = dt.new_zeros((len(dt), 3)) if query is None else gradients[query]
        steps.append(torch.cat((grad, dt[:, None]), dim=1))
    first_halves = _first_moments(timing, times, halves[..., :3])
    shapes = PulseShapes(rotations, torch.cat(steps), counts, halves, tuple(index), shape_phase, first_halves)
    return center, angle, phase, roles, pulse_of, shapes


def rf_shims(shims: list[RFShim | None], device: torch.device) -> tuple[torch.Tensor | None, tuple[int, ...]]:
    """Get the distinct transmit weights in the engine's sense of rotation and the row of each pulse.

    Rows follow `_key`: differentiated weights are distinct per tensor, constants per value, so a pulse without a
    shim shares the row of explicit (real or complex) weights of 1. Returns None and an empty index without shims.
    """
    if all(shim is None for shim in shims):
        return None, ()
    channels = sorted({shim.channels for shim in shims if shim is not None})
    if len(channels) > 1:
        raise ValueError(f'The RF shims of a sequence need the same number of channels, got {channels}')
    unity = torch.ones(channels[0], dtype=torch.complex128, device=device)
    unity_key = _key(unity)
    row: dict[object, int] = {}
    rows: list[torch.Tensor] = []
    index = []
    for shim in shims:
        weights = unity if shim is None else shim.weights
        i = row.setdefault(unity_key if shim is None else _key(weights), len(rows))
        if i == len(rows):
            rows.append(weights.to(device, torch.complex128))
        index.append(i)
    # Pulseq turns the other way than the engine: conjugate once, here.
    return torch.stack(rows).conj().resolve_conj(), tuple(index)


def adc_samples(timing: Timing, larmor: float | None = None) -> tuple[torch.Tensor, torch.Tensor, np.ndarray]:
    """Get the time and receiver phase of every ADC sample, and the number of samples of each ADC."""
    adcs, device = timing.adcs, timing.device
    counts = np.array([adc.num_samples for adc in adcs], dtype=np.int64)
    if not adcs:
        return timing.start.new_zeros(0), timing.start.new_zeros(0), counts
    which = torch.as_tensor(np.repeat(np.arange(len(adcs)), counts), device=device)
    sample = torch.as_tensor(np.arange(counts.sum()) - np.repeat(np.cumsum(counts) - counts, counts), device=device)
    carriers = [adc.offsets(larmor) for adc in adcs]
    dwell = stack_scalars([a.dwell for a in adcs], device)[which]
    delay = stack_scalars([a.delay for a in adcs], device)[which]
    frequency = stack_scalars([c[0] for c in carriers], device)[which]
    modulation = [
        torch.zeros(a.num_samples, dtype=torch.float64, device=device)
        if a.phase_modulation is None
        else a.phase_modulation.to(device, torch.float64)
        for a in adcs
    ]
    phase_offset = stack_scalars([c[1] for c in carriers], device)[which] + torch.cat(modulation)
    since_start = (sample.double() + 0.5) * dwell  # Pulseq counts the carrier phase from the start of the ADC
    time = timing.start[timing.adc_index[which]] + delay + since_start
    # Conjugate of Pulseq's demodulation; with π/2, a pulse about x gives a real, positive signal.
    return time, math.pi / 2 + phase_offset + 2 * math.pi * frequency * since_start, counts


def event_boundaries(seq: EventSequence) -> torch.Tensor:
    """Get the start of every event and the end of the last [s] from the center of the first pulse, `(events + 1,)`.

    Before the first pulse center, at the start of a shaped first pulse, times are negative.
    """
    duration = seq.event_time.double()
    boundaries = torch.cat((duration.new_zeros(1), duration.cumsum(0)))
    return boundaries if seq.time_zero is None else boundaries - seq.time_zero.double()


def pulse_times(seq: EventSequence) -> torch.Tensor:
    """Get the start, center and end of every pulse [s] from the center of the first pulse, `(repetitions, 3)`.

    Without pulse shapes, the pulses are instantaneous: all three are the center.
    """
    counts = torch.tensor(seq.event_counts, device=seq.device)
    center = event_boundaries(seq)[counts.cumsum(0) - counts]
    if seq.pulses is None:
        return center[:, None].expand(-1, 3)
    halves = seq.pulses.halves[:, :, 3].double()
    return torch.stack((center - halves[:, 0], center, center + halves[:, 1]), dim=1)


def lower(seq: Sequence, max_segment: float | None = None) -> EventSequence:
    """Lower a block sequence to the event sequence the PDG engine simulates, see the module documentation.

    Parameters
    ----------
    seq
        The sequence.
    max_segment
        Split pulses longer than this [s] into segments of whole RF raster cells, each a repetition of its
        own: relaxation, gradients and off-resonance then also act between the segments of a pulse. None
        keeps every pulse whole.

    Returns
    -------
        The event sequence.
    """
    if not seq.blocks:
        raise ValueError('The sequence has no blocks')
    timing = Timing(seq)
    if not timing.rfs:
        raise ValueError('The sequence has no RF pulse')
    device, larmor = timing.device, seq.larmor_frequency
    if larmor is None:
        events: list[RF | ADC] = [*timing.unique_rfs, *{id(a): a for a in timing.adcs}.values()]
        ppm = stack_scalars([v for e in events for v in (e.freq_ppm, e.phase_ppm)], device)
        if bool((ppm.detach() != 0).any()):
            warn('ppm offsets are ignored: the sequence has no Larmor frequency')
    start = timing.start
    center, angle, phase, roles, pulse_of, pulse_shapes = pulses(timing, larmor, max_segment)
    # Once per pulse: the segments of a split pulse share its shim.
    shims, shim_of = rf_shims([seq.blocks[b].rf_shim for b in timing.rf_blocks], device)
    pulse_shim = tuple(shim_of[p] for p in pulse_of) if shim_of else ()
    adc_time, adc_phase, counts = adc_samples(timing, larmor)

    # Acquisitions that start at or before the first pulse center are dropped.
    # Values are read with `tolist`: inside `torch.func` transforms, tensors have no storage for `Tensor.numpy`.
    first_sample = np.asarray(adc_time.detach()[torch.as_tensor(np.cumsum(counts) - counts, device=device)].tolist())
    kept = first_sample > float(center.detach().min()) + EPS  # samples are in time order (dwell > 0)
    if not kept.all():
        warn(f'{int((~kept).sum())} ADC block(s) at or before the first RF pulse are dropped')
        keep = torch.as_tensor(np.repeat(kept, counts), device=device)
        adc_time, adc_phase = adc_time[keep], adc_phase[keep]
    kept_blocks = [b for b, k in zip(timing.adc_blocks, kept, strict=True) if k]

    # Boundaries in time order; an ADC sample at the same time as a pulse belongs to the earlier repetition.
    # The end of the sequence comes last: validation keeps events within their blocks, so a later event
    # can only be rounding (e.g. a pulse center computed differently from the block end).
    inner = torch.cat((adc_time, center))
    end = start[-1:] + timing.duration[-1:]
    latest = inner.max()[None]
    end = torch.where(latest.detach() > end.detach(), latest, end)
    kind = np.concatenate((np.zeros(len(adc_time)), np.ones(len(center)), [2]))
    points = torch.cat((inner, end))
    order = np.lexsort((kind, [*inner.detach().tolist(), np.inf]))
    order = order[np.argmax(kind[order] == 1) :]  # start at the first pulse
    kind = kind[order]
    times = points[torch.as_tensor(order, device=device)]
    # Event k runs from point k to point k + 1; points of kind 1 start repetitions.
    ends_adc = kind[1:] == 0
    event_counts = tuple(int(c) for c in np.bincount(np.cumsum(kind[:-1] == 1) - 1, minlength=len(center)))
    gradm = timing.moments(times).diff(dim=0)
    first_moment = _first_moments(timing, times, gradm)
    ends_adc_t = torch.as_tensor(ends_adc, device=device)
    first_rf = timing.rfs[0]
    time_zero = timing.start[timing.rf_blocks[0]] + first_rf.delay.to(device) + first_rf.center.to(device) - times[0]
    event_phase = times.new_zeros(len(kind) - 1)
    event_phase[ends_adc_t] = adc_phase[torch.as_tensor(order[1:][ends_adc], device=device)]

    labels = label_values(seq.blocks, kept_blocks)
    acq_info = {}
    if kept_blocks:
        kept_adcs = [adc for adc, k in zip(timing.adcs, kept, strict=True) if k]
        kept_index = torch.as_tensor(kept_blocks, dtype=torch.long, device=device)
        adc_start = start[kept_index] + stack_scalars([a.delay for a in kept_adcs], device)
        acq_info = {
            'acquisition_time_stamp': adc_start.detach().cpu(),
            'sample_time_us': stack_scalars([a.dwell for a in kept_adcs], device).detach().cpu() * 1e6,
        }
    return EventSequence(
        angle=angle,
        phase=_wrap(phase),
        event_time=times.diff(),
        gradm=gradm,
        adc=ends_adc_t,
        adc_phase=_wrap(event_phase),
        event_counts=event_counts,
        roles=roles,
        acquisitions=tuple(int(c) for c, k in zip(counts, kept, strict=True) if k),
        labels=labels,
        acq_info=acq_info,
        pulses=pulse_shapes,
        rf_shims=shims,
        rf_shim_index=pulse_shim,
        first_moment=first_moment,
        time_zero=time_zero,
    )
