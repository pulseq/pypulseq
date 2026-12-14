"""The main pass: simulate all voxels on an execution plan."""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass

import torch

from mr1._func import differentiated
from mr1.pdg import readout
from mr1.pdg.data import VoxelMotion, Voxels
from mr1.pdg.graph import ExecutionPlan
from mr1.pdg.loop import Loop
from mr1.pdg.lowering import EventSequence, event_boundaries, pulse_times
from mr1.pdg.pulses import PulseModel, rf_coefficients

__all__ = ['PulseModel', 'Relaxation', 'VoxelMotion', 'execute', 'relaxation', 'trajectories']


def within_repetitions(plan: ExecutionPlan, values: torch.Tensor) -> torch.Tensor:
    """Sum ``values`` `(events, ...)` over the events of each repetition, up to and including every event."""
    # On CUDA, cumsum is only fast along the last axis of a contiguous tensor.
    total = values.movedim(0, -1).contiguous().cumsum(-1).movedim(-1, 0)
    before = torch.cat((torch.zeros_like(total[:1]), total))[plan.first_event]
    return total - before[plan.event_repetition]


def _symmetric_products(a: torch.Tensor, b: torch.Tensor) -> torch.Tensor:
    """Packed symmetric outer product; off-diagonal entries include both permutations."""
    return torch.stack(
        (
            a[:, 0] * b[:, 0],
            a[:, 1] * b[:, 1],
            a[:, 2] * b[:, 2],
            a[:, 0] * b[:, 1] + a[:, 1] * b[:, 0],
            a[:, 0] * b[:, 2] + a[:, 2] * b[:, 0],
            a[:, 1] * b[:, 2] + a[:, 2] * b[:, 1],
        ),
        dim=1,
    )


def trajectories(
    plan: ExecutionPlan, seq: EventSequence, voxels: Voxels
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, readout.Pairs]:
    """Get the trajectory of every state from the gradient moments and the timing of the sequence.

    Computed in float64, because echoes form where large moments cancel.

    Parameters
    ----------
    plan
        The execution plan.
    seq
        The sequence, with the event layout of the plan.
    voxels
        The voxels, for their intra-voxel dephasing.

    Returns
    -------
        ``kt``: k (z, y, x) [cycles/m] and τ [s] of every state at the start of its repetition, `(states, 4)`.
        ``exponents``: what multiplies the rates (D, R1, R2) in the decay of every state over its
        repetition, `(states, 3)`. ``duration``: duration of every repetition [s]. The readout pairs.
    """
    # Moment and time at the end of every event, relative to the start of its repetition.
    step = torch.cat((seq.gradm, seq.event_time[:, None]), dim=1).double()
    end = within_repetitions(plan, step)
    k_start, k_end, duration = (end - step)[:, :3], end[:, :3], step[:, 3]
    first = within_repetitions(plan, duration[:, None] * (k_start + k_end) / 2)  # ∫ k dt

    def product(a: torch.Tensor, b: torch.Tensor) -> torch.Tensor:
        if voxels.diffusion_tensor is None:
            return (a * b).sum(1, keepdim=True)
        return _symmetric_products(a, b)

    second = within_repetitions(
        plan, duration[:, None] * (product(k_start, k_start) + product(k_start, k_end) + product(k_end, k_end)) / 3
    )
    total, first_total, second_total = end[plan.last_event], first[plan.last_event], second[plan.last_event]

    # A state starts at sign · (start of its parent + what the parent moved in its repetition). This
    # recurrence over the ancestry is solved by pointer doubling.
    repetition = plan.state_repetition
    moved = torch.where((plan.transverse & plan.evolves)[:, None], total[repetition], 0.0)
    kt = plan.sign[:, None] * moved[plan.parent]
    scale, ancestor = plan.sign, plan.parent
    for _ in range(plan.doubling_steps):
        kt = kt + scale[:, None] * kt[ancestor]
        scale, ancestor = scale * scale[ancestor], ancestor[ancestor]
    k0 = kt[:, :3]

    # Decay of every state over its repetition: diffusion weighting b = 4π² ∫ |k0 + k(t)|² dt for
    # transverse states and 4π² |k0|² t for longitudinal ones, and the time for R1 or R2.
    four_pi2 = 4 * math.pi**2
    time = total[repetition, 3]
    b_longitudinal = four_pi2 * product(k0, k0) * time[:, None]
    b_transverse = b_longitudinal + four_pi2 * (2 * product(k0, first_total[repetition]) + second_total[repetition])
    zero = torch.zeros_like(time)
    exponents = torch.cat(
        (
            torch.where(plan.transverse[:, None], b_transverse, b_longitudinal),
            torch.where(plan.transverse, zero, time)[:, None],
            torch.where(plan.transverse, time, zero)[:, None],
        ),
        dim=1,
    )
    exponents = torch.where(plan.evolves[:, None], exponents, 0.0)

    # Readout pairs: the measured states at the ADC samples of their repetition.
    state, event = plan.pair_state, plan.pair_event
    k = k0[state] + end[event, :3]
    time = end[event, 3]
    b = four_pi2 * (
        product(k0[state], k0[state]) * time[:, None] + 2 * product(k0[state], first[event]) + second[event]
    )
    pairs = readout.Pairs(
        tau=kt[state, 3] + time,
        k=k,
        time=time,
        b=b.squeeze(1),
        scale=voxels.dephasing(k.to(voxels.dtype)),
    )
    return kt, exponents, total[:, 3], pairs


@dataclass(frozen=True)
class Relaxation:
    """Relaxation and exchange over the repetition before each pulse, see `relaxation`."""

    rates: torch.Tensor
    """D, R1 and R2 of the decay of each state, `(3, voxels)`. With exchange, R1 is zero (the propagators
    relax) and R2 includes the exchange to pools of another chemical shift."""
    regrowth: torch.Tensor
    """What ``Z(0, 0)`` gains in the repetition before each pulse, `(repetitions, voxels)`; Z stands for Mz / 2."""
    exchange: torch.Tensor | None = None
    """Propagators of the longitudinal magnetization of the pools, `(propagators, pools, pools, spatial voxels)`."""
    index: tuple[int, ...] | None = None
    """Propagator of the repetition before each pulse; -1 before the first pulse, which reads the initial state."""


def relaxation(
    voxels: Voxels, duration: torch.Tensor, plan: ExecutionPlan | None = None, exponents: torch.Tensor | None = None
) -> Relaxation:
    """Get the relaxation and exchange of the voxels over repetitions of ``duration`` `(repetitions,)` [s].

    Without exchange, each state decays with its rate and ``Z(0, 0)`` regrows towards the equilibrium. With
    exchange, the longitudinal magnetization of the pools of a spatial voxel follows ``dM/dt = A M + R1 M_eq``
    with ``A = K - R1``: its propagator and regrowth come from one matrix exponential. Transverse magnetization
    does not transfer between pools: a pool only loses it at the rate to pools of another chemical shift
    (slow exchange) and at its loss rate.

    Parameters
    ----------
    voxels
        The voxels.
    duration
        Duration of every repetition [s]; the last one is not followed by a pulse.
    plan, exponents
        Plan and pathway exponents for joint longitudinal diffusion and exchange.
    """
    dtype = voxels.dtype
    before = duration[:-1].double()  # the repetition before pulse r is repetition r - 1
    equilibrium = torch.ones_like(voxels.r1) if voxels.equilibrium is None else voxels.equilibrium
    first = torch.zeros_like(voxels.r1)[None]
    if voxels.exchange is None:
        regrowth = -torch.expm1(-before[:, None] * voxels.r1.double()) * equilibrium.double() / 2
        if voxels.inflow is not None:
            generator = -voxels.r1.double()[:, None, None]
            regrowth = regrowth + voxels.inflow.integrate(generator, duration) / 2
        return Relaxation(
            torch.cat((voxels.diffusion_rates, voxels.r1[None], voxels.r2[None])),
            torch.cat((first, regrowth.to(dtype))),
        )
    rate = voxels.exchange.double()
    pools = rate.shape[0]
    eye = torch.eye(pools, dtype=torch.bool, device=rate.device)[..., None]
    transfer = rate.masked_fill(eye, 0)
    loss = rate.diagonal().T  # (pools, spatial)
    r1 = voxels.r1.double().unflatten(0, (pools, -1))
    # dM/dt = A M + c: the exponential of [[A, c], [0, 0]] holds the propagator and the integrated source.
    generator = transfer - torch.diag_embed((transfer.sum(0) + loss + r1).T).permute(1, 2, 0)
    source = r1 * equilibrium.double().unflatten(0, (pools, -1))
    augmented = torch.cat(
        (torch.cat((generator, source[:, None]), 1), torch.zeros_like(generator[:1, :1]).expand(1, pools + 1, -1))
    )
    # Repetitions of the same duration share their propagator, unless the durations are optimized.
    if differentiated(before):
        unique, inverse = before, torch.arange(len(before), device=before.device)
    else:
        unique, inverse = torch.unique(before, return_inverse=True)
    propagator = torch.linalg.matrix_exp(augmented.permute(2, 0, 1).contiguous() * unique[:, None, None, None])
    regrowth = (
        propagator[..., :pools, pools].transpose(1, 2).reshape(len(unique), len(voxels)).index_select(0, inverse) / 2
    )
    if voxels.inflow is not None:
        regrowth = regrowth + voxels.inflow.integrate(generator.permute(2, 0, 1), duration) / 2
    exchange = propagator[..., :pools, :pools].permute(0, 2, 3, 1)
    index = (-1, *inverse.tolist())
    if (
        plan is not None
        and exponents is not None
        and (voxels.diffusion_tensor is not None or differentiated(voxels.d) or bool(voxels.d.detach().any()))
        and len(before)
    ):
        # Longitudinal pathways retain k during a repetition. Exchange and pool-specific
        # diffusion act simultaneously, so each pathway needs its own propagator.
        indices = [-1]
        matrices = []
        start = 0
        for layer, dt in enumerate(before, 1):
            count = plan.longitudinal_counts[layer]
            rows = slice(plan.layer_starts[layer], plan.layer_starts[layer] + count)
            attenuation = (exponents[rows, :-2] @ voxels.diffusion_rates.double()).reshape(count, pools, rate.shape[-1])
            diagonal = torch.diag_embed(attenuation.transpose(1, 2))
            matrices.append(torch.linalg.matrix_exp(generator.permute(2, 0, 1) * dt - diagonal).permute(0, 2, 3, 1))
            indices.append(start)
            start += count
        # Extra leading dimension distinguishes state-specific from shared propagators in the loop.
        exchange = torch.cat(matrices)[None]
        index = tuple(indices)
    # Transverse magnetization leaves a pool with the exchange to pools of another shift.
    leaving = loss
    if voxels.shift is not None:
        shift = voxels.shift.unflatten(0, (pools, -1))
        leaving = loss + torch.where(shift[:, None] != shift[None, :], transfer, 0).sum(0)  # (to, from, spatial)
    r2 = voxels.r2.double() + leaving.flatten()
    return Relaxation(
        torch.cat((voxels.diffusion_rates, torch.zeros_like(voxels.r1)[None], r2.to(dtype)[None])),
        torch.cat((first, regrowth.to(dtype))),
        exchange.to(dtype).contiguous(),
        index,
    )


def motion_phase(
    plan: ExecutionPlan, seq: EventSequence, voxels: Voxels, voxel_motion: VoxelMotion
) -> tuple[torch.Tensor, torch.Tensor]:
    """Get the phase that moving voxels pick up from the gradients, in cycles.

    A transverse state picks up ``∫ (position(t) - voxels.pos) · G(t) dt`` over the events since its pulse. An
    event contributes ``(position at its middle - voxels.pos) · gradm + velocity · first_moment``, with the mean
    velocity over the event: exact for constant velocity, and second order in the event duration otherwise.

    Parameters
    ----------
    plan
        The execution plan.
    seq
        The sequence.
    voxels
        The voxels.
    voxel_motion
        Positions of the voxels over time.

    Returns
    -------
        The phase over each whole repetition `(repetitions, voxels)` and the phase at every ADC sample since the
        pulse of its repetition `(samples, voxels)`.
    """
    dtype = voxels.dtype
    boundaries = event_boundaries(seq)
    times = torch.cat((boundaries, (boundaries[1:] + boundaries[:-1]) / 2)).to(dtype)
    positions = voxel_motion(times)
    ends, middle = positions[: len(boundaries)], positions[len(boundaries) :]
    cycles = ((middle - voxels.pos) * seq.gradm[:, None].to(dtype)).sum(-1)
    if seq.first_moment is not None:
        velocity = (ends[1:] - ends[:-1]) / seq.event_time.clamp_min(1e-30).to(dtype)[:, None, None]
        cycles = cycles + (velocity * seq.first_moment[:, None].to(dtype)).sum(-1)
    cycles = within_repetitions(plan, cycles.double()).to(dtype)
    return cycles[plan.last_event], cycles[plan.adc_event]


def execute(
    plan: ExecutionPlan,
    seq: EventSequence,
    voxels: Voxels,
    initial_mag: torch.Tensor | None = None,
    voxel_motion: VoxelMotion | None = None,
    pulses: PulseModel = 'shaped',
) -> torch.Tensor:
    """Simulate a sequence on voxels with the states of an execution plan.

    Differentiable with respect to all floating-point tensors of the sequence and the
    voxels, ``initial_mag`` and the positions returned by ``voxel_motion``.

    Parameters
    ----------
    plan
        The execution plan, see `mr1.pdg.build_plan`. The sequence must have its event layout.
    seq
        The sequence.
    voxels
        The voxels; their dtype sets the precision.
    initial_mag
        Longitudinal magnetization before the first pulse relative to ``voxels.m0``, `(voxels,)`. Only its
        real part matters. Default: ``voxels.initial``, relaxed (1) if that is None.
    voxel_motion
        Positions of the voxels over time, see `motion_phase`; shaped pulses rotate the voxels where they are
        during the pulse, see `mr1.pdg.pulses.pulse_rotations`.
    pulses
        ``'shaped'``: finite pulses from ``seq.pulses``. ``'instantaneous'``: rotations by ``seq.angle``.

    Returns
    -------
        The signal of every ADC sample (in time order) and coil, complex `(samples, coils)`.
    """
    if voxels.device != plan.device or seq.device != plan.device:
        raise ValueError(f'The plan is on {plan.device}, the sequence on {seq.device}, the voxels on {voxels.device}')
    if seq.event_counts != plan.event_counts or not torch.equal(seq.adc, plan.adc):
        raise ValueError('The event layout of the sequence differs from that of the plan: build a new plan')
    dtype, complex_dtype = voxels.dtype, voxels.complex_dtype

    _, exponents, duration, pairs = trajectories(plan, seq, voxels)
    path, motion, over_repetition = None, None, None
    if voxel_motion is not None:
        if pulses == 'shaped':
            path = voxel_motion(pulse_times(seq).to(dtype).flatten()).unflatten(0, (len(seq), 3))
        over_repetition, motion = motion_phase(plan, seq, voxels, voxel_motion)
    coefficients = rf_coefficients(seq, voxels, pulses, path)
    if voxels.shift is not None:
        # Unlike B0, which acts on the dephasing time τ of a state at the readout, the chemical shift rotates
        # the magnetization itself, so it stays with the pool when longitudinal magnetization exchanges.
        turns = duration[:, None] * voxels.shift.double()
        turns = (turns - turns.detach().round()).to(dtype)
        over_repetition = turns if over_repetition is None else over_repetition + turns
    if over_repetition is not None:
        # The pulse reads transverse states (relations ++, z+ and, conjugated, -+) with the phase of
        # the repetition before it.
        moved = torch.polar(torch.ones_like(over_repetition), (-2 * math.pi) * over_repetition)
        moved = torch.cat((torch.ones_like(moved[:1]), moved[:-1]))
        one = torch.ones_like(moved)
        coefficients = coefficients * torch.stack((moved, one, moved, one, moved.conj(), one), dim=1)

    # Relaxation in the repetition before every pulse; Z stands for Mz / 2.
    relax = relaxation(voxels, duration, plan, exponents)
    if relax.exchange is not None and relax.exchange.ndim == 5:
        diffusion = torch.where(plan.transverse[:, None], exponents[:, :-2], 0.0)
        exponents = torch.cat((diffusion, exponents[:, -2:]), dim=1)
    if initial_mag is None:
        initial_mag = voxels.initial
    initial = (
        torch.full((len(voxels),), 0.5, dtype=complex_dtype, device=plan.device)
        if initial_mag is None
        else initial_mag.to(complex_dtype) / 2
    )
    sample_limits = None
    regrowth = relax.regrowth
    if voxels.residence is not None:
        # All states stay zero until entry. At the first pulse that can act on the packet,
        # inject its prescribed longitudinal magnetization through the usual Z0 source.
        entry, _ = voxels.residence
        times = pulse_times(seq)
        center = times[:, 1:2]
        entered = (times[:, 2:3] if pulses == 'shaped' else center) >= entry
        previous = torch.cat((torch.zeros_like(entered[:1]), entered[:-1]))
        fresh = initial.real
        if initial_mag is not None:
            equilibrium = torch.ones_like(voxels.r1) if voxels.equilibrium is None else voxels.equilibrium
            elapsed = (center - entry.clamp_min(center[0])).clamp_min(0)
            recovery = -torch.expm1(-elapsed * voxels.r1)
            fresh = fresh + (equilibrium / 2 - fresh) * recovery.to(dtype)
        regrowth = torch.where(previous, regrowth, torch.where(entered, fresh, 0.0))
        initial = torch.zeros_like(initial)
        adc_times = event_boundaries(seq)[plan.adc_event + 1]
        sample_limits = torch.searchsorted(adc_times.detach(), voxels.residence.detach())
    measured_re, measured_im, *_ = Loop.apply(
        plan,
        initial.real.contiguous(),
        initial.imag.contiguous(),
        coefficients.real.contiguous(),
        coefficients.imag.contiguous(),
        exponents.to(dtype),
        relax.rates,
        regrowth,
        relax.exchange,
        relax.index,
    )
    if relax.exchange is not None:  # the readout decays with the R2 that includes the exchange
        voxels = dataclasses.replace(voxels, r2=relax.rates[-1])
    signal = readout.measure(plan, pairs, voxels, measured_re, measured_im, motion, sample_limits)
    receiver = seq.adc_phase[plan.adc_event]
    return signal * torch.polar(torch.ones_like(receiver), receiver).to(complex_dtype)[:, None]
