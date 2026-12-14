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
of the RF shape or of the ADC. Raw scanner data follow this sense. The engine
simulates the mirror image, spins that precess as ``exp(-2πi (f t + k·r))``, and so
returns the conjugate: k-space as `mr2.data.KData` holds it (mr2 conjugates
scanner data when it reads them). Lowering therefore conjugates all RF and ADC
phases: this module is the only place where the two senses meet.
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

from mr1._warn import warn
from mr1.pdg._func import differentiated
from mr1.seq.events import ADC, EPS, RF, PulseRole, pulse_role, rf_integrals
from mr1.seq.layout import label_values
from mr1.seq.timing import Timing, stack_scalars

if TYPE_CHECKING:
    from mr1.seq.sequence import Sequence


@dataclass(frozen=True, eq=False)
class PulseShapes:
    """Finite-duration RF pulse shapes as cells, in repetition order."""

    rotation: torch.Tensor
    """Complex rotation of each RF cell, ``2π · signal · dt`` with carrier phase [rad], `(cells,)`."""
    steps: torch.Tensor
    """Gradient moment [cycles/m] in (z, y, x) order and duration [s] of each RF cell, `(cells, 4)`."""
    counts: tuple[int, ...]
    """Number of RF cells of each pulse."""
    halves: torch.Tensor
    """Gradient moment and duration from pulse start to center and center to end, `(repetitions, 2, 4)`.
    The events already contain them, so the pulse rotation is taken relative to them."""

    def __post_init__(self) -> None:
        """Check shapes."""
        if any(c <= 0 for c in self.counts):
            raise ValueError('counts must be positive')
        reps, cells = len(self.counts), sum(self.counts)
        if self.rotation.shape != (cells,):
            raise ValueError('rotation needs shape (cells,), matching counts')
        if self.steps.shape != (cells, 4):
            raise ValueError('steps needs shape (cells, 4)')
        if self.halves.shape != (reps, 2, 4):
            raise ValueError('halves needs shape (repetitions, 2, 4)')

    def to(self, device: torch.device | str | None = None) -> Self:
        """Move all tensors to ``device``."""
        return dataclasses.replace(
            self,
            rotation=self.rotation.to(device),
            steps=self.steps.to(device),
            halves=self.halves.to(device),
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
        if self.roles and len(self.roles) != reps:
            raise ValueError('roles needs one entry per repetition')
        if self.acquisitions and self.adc.device.type == 'cpu' and sum(self.acquisitions) != int(self.adc.sum()):
            raise ValueError('acquisitions must add up to the number of ADC samples')
        if any(value.shape != (len(self.acquisitions),) for value in (*self.labels.values(), *self.acq_info.values())):
            raise ValueError('labels and acq_info need shape (acquisitions,)')
        if self.pulses is not None and len(self.pulses.counts) != reps:
            raise ValueError('pulses.counts needs one entry per repetition')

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


def _rf_shapes(
    rfs: list[RF], larmor: float | None, device: torch.device
) -> dict[int, tuple[torch.Tensor, torch.Tensor, torch.Tensor]]:
    """Get ``(rotation, cell_edges, center_phase)`` of each distinct pulse, by id, in the engine's sense of rotation.

    Without explicit times, each sample is a cell of one dwell. With explicit times, each linear piece
    between two samples is split into cells of about one dwell, whose edges move with the sample times,
    and each cell gets its integral. The carrier phase advances as +2π f t from the start of the shape, see
    `RF.carrier`; the rotation is the conjugate of the pulse (see the module documentation).
    """
    groups: dict[tuple, list[RF]] = {}
    for rf in rfs:
        if rf.explicit:
            assert rf.time is not None
            dwell = float(rf.dwell.detach())
            steps = rf.time.detach().diff().tolist()
            cells = tuple(max(1, round(step / dwell)) if step > 0 else 0 for step in steps)
            if not any(cells):  # all samples at one time: one cell of zero length
                cells = (1, *cells[1:])
            grid = ('times', id(rf.time)) if differentiated(rf.time) else tuple(rf.time.tolist())
            key: tuple = ('explicit', cells, grid)
        else:
            dwell_key = ('dwell', id(rf.dwell)) if differentiated(rf.dwell) else float(rf.dwell.detach())
            key = ('dwell', dwell_key, len(rf.signal))
        groups.setdefault(key, []).append(rf)
    shapes = {}
    for key, members in groups.items():
        signal = torch.stack([rf.signal.to(device, torch.complex128) for rf in members])
        if key[0] == 'explicit':
            cells = key[1]
            time = members[0].time.to(device, torch.float64)  # ty: ignore[missing-union-attribute]
            piece = torch.repeat_interleave(torch.arange(len(cells), device=device), torch.tensor(cells, device=device))
            count = torch.tensor(cells, dtype=torch.float64, device=device)[piece]
            first = torch.cat([torch.arange(m, dtype=torch.float64, device=device) for m in cells if m])
            lo, hi = first / count, (first + 1) / count  # the cell within its piece, as fractions
            start, step = time[piece], time.diff()[piece]
            edges = torch.cat((start + lo * step, time[-1:]))
            midpoints = start + (lo + hi) / 2 * step
            s0, s1 = signal[:, piece], signal[:, piece + 1]
            area = step * (hi - lo) * (s0 + (s1 - s0) * (lo + hi) / 2)
        else:
            dwell = members[0].dwell.to(device, torch.float64)
            n = signal.shape[1]
            edges = torch.arange(n + 1, dtype=torch.float64, device=device) * dwell
            midpoints = (edges[:-1] + edges[1:]) / 2
            area = dwell * signal
        carriers = [rf.carrier(larmor) for rf in members]
        frequency = torch.stack([f.to(device, torch.float64) for f, _ in carriers])[:, None]
        phase = torch.stack([p.to(device, torch.float64) for _, p in carriers])
        center = torch.stack([rf.center.to(device, torch.float64) for rf in members])[:, None]
        carrier = phase[:, None] + 2 * math.pi * frequency * (midpoints - center)
        # polar, not exp of a complex tensor: complex128 exp fails on some CUDA drivers.
        rotation = 2 * math.pi * (area * torch.polar(torch.ones_like(carrier), carrier)).conj()
        for row, rf in enumerate(members):
            shapes[id(rf)] = (rotation[row], edges, -phase[row])
    return shapes


def pulses(
    timing: Timing, larmor: float | None = None, max_segment: float | None = None
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, tuple[PulseRole, ...], PulseShapes]:
    """Get the pulse of every repetition, splitting pulses longer than ``max_segment`` into segments.

    Returns ``(center, angle, phase, roles, shapes)`` where ``shapes`` is a `PulseShapes` holding
    every RF cell in repetition order. A segment is centered on its midpoint; the segment holding
    the original pulse center keeps the pulse's role, the others get ``'none'``.
    """
    device = timing.device
    integral = rf_integrals(timing.rfs).to(device) if timing.rfs else torch.zeros(0, dtype=torch.complex128)
    shapes = _rf_shapes(timing.unique_rfs, larmor, device)
    centers, angles, phases, roles = [], [], [], []
    rotations, edges, counts = [], [], []
    for p, (block, rf) in enumerate(zip(timing.rf_blocks, timing.rfs, strict=True)):
        rotation, shape_edges, center_phase = shapes[id(rf)]
        offset = timing.start[block] + rf.delay.to(device)
        cell_edges = offset + shape_edges
        role = pulse_role(rf.use, float(2 * math.pi * integral[p].detach().abs()))
        cells = len(rotation)
        segments = (
            1
            if max_segment is None
            else min(cells, max(1, math.ceil(float((shape_edges[-1] - shape_edges[0]).detach()) / max_segment - EPS)))
        )
        bounds = [round(i * cells / segments) for i in range(segments + 1)]
        if segments == 1:
            centers.append(offset + rf.center.to(device))
            angles.append(2 * math.pi * integral[p].abs())
            phases.append(center_phase - integral[p].angle())
            roles.append(role)
        pulse_center = float((offset + rf.center.to(device)).detach())
        # Exactly one segment receives the pulse role, even when pulse_center sits on the last edge.
        center_segment = min(
            segments - 1,
            max(0, sum(float(cell_edges[hi].detach()) <= pulse_center for _, hi in itertools.pairwise(bounds))),
        )
        for seg, (lo, hi) in enumerate(itertools.pairwise(bounds)):
            rotations.append(rotation[lo:hi])
            edges.append(cell_edges[lo : hi + 1])
            counts.append(hi - lo)
            if segments > 1:
                total = rotation[lo:hi].sum()
                centers.append((cell_edges[lo] + cell_edges[hi]) / 2)
                angles.append(total.abs())
                phases.append(total.angle())
                roles.append(role if seg == center_segment else 'none')
    edge, center = torch.cat(edges), torch.stack(centers)
    query = torch.cat((edge, center))
    moment, at_center = timing.moments(query).split((len(edge), len(center)))
    first = torch.tensor(np.cumsum([0, *[c + 1 for c in counts[:-1]]]), device=device)
    last = first + torch.tensor(counts, device=device)
    # Consecutive edges bound a cell, except from the last edge of a pulse to the first of the next.
    within = torch.ones(len(edge) - 1, dtype=torch.bool, device=device)
    within[first[1:] - 1] = False
    steps = torch.cat((moment.diff(dim=0), edge.diff()[:, None]), 1)[within]
    halves = torch.stack(
        (
            torch.cat((at_center - moment[first], (center - edge[first])[:, None]), 1),
            torch.cat((moment[last] - at_center, (edge[last] - center)[:, None]), 1),
        ),
        dim=1,
    )
    return (
        center,
        torch.stack(angles),
        torch.stack(phases),
        tuple(roles),
        PulseShapes(torch.cat(rotations), steps, tuple(counts), halves),
    )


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
    center, angle, phase, roles, pulse_shapes = pulses(timing, larmor, max_segment)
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
    ends_adc_t = torch.as_tensor(ends_adc, device=device)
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
    )
