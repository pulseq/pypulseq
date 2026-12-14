"""An independent float64 isochromat reference for the tests.

Steps point isochromats through the block sequence on a fine time grid, in time
order: relaxation for half a step, the exact rotation about the effective field
of RF, gradient and off-resonance, relaxation for the other half. No phase
graph, no events, no pulse centers. Only the waveform evaluation (RF samples,
gradient moments, ADC times) comes from `mr1.pdg.lowering`.

Several pools per isochromat follow the Bloch-McConnell equations: each pool has
its chemical shift and relaxation times, and all components of the magnetization
exchange between the pools.
"""

import math

import torch

from mr1.pdg import lowering
from mr1.seq import Sequence


def _rotate(m: torch.Tensor, omega: torch.Tensor) -> torch.Tensor:
    """Rotate vectors `(..., 3)` right-handed about the rotation vectors ``omega`` [rad] (Rodrigues)."""
    angle = omega.norm(dim=-1, keepdim=True)
    axis = omega / torch.where(angle > 0, angle, 1)
    cos, sin = torch.cos(angle), torch.sin(angle)
    return m * cos + torch.cross(axis, m, dim=-1) * sin + axis * (axis * m).sum(-1, keepdim=True) * (1 - cos)


def _propagator(generator: torch.Tensor, source: torch.Tensor, time: float) -> tuple[torch.Tensor, torch.Tensor]:
    """Solve ``dM/dt = generator M + source`` over ``time``: ``M(time) = E M(0) + s``; get ``(E, s)``."""
    n = len(generator)
    augmented = torch.zeros(n + 1, n + 1, dtype=torch.float64)
    augmented[:n, :n], augmented[:n, n] = generator, source
    result = torch.linalg.matrix_exp(augmented * time)
    return result[:n, :n], result[:n, n]


def simulate(
    seq: Sequence,
    pos: torch.Tensor,
    b0: torch.Tensor,
    b1: torch.Tensor,
    t1: float,
    t2: float,
    step: float = 1e-6,
    velocity: torch.Tensor | None = None,
) -> torch.Tensor:
    """Get the transverse magnetization ``Mx + i My`` of each isochromat at every ADC sample, `(samples, voxels)`.

    Parameters
    ----------
    seq
        The sequence; RF cells, ADC samples and block starts must lie on the grid of ``step``.
    pos
        Positions [m] `(voxels, 3)`, (z, y, x) order.
    b0
        Off-resonance [Hz] `(voxels,)`.
    b1
        Complex relative transmit field `(voxels,)`, or of every pulse `(pulses, voxels)`.
    t1, t2
        Relaxation times [s].
    step
        Time step [s].
    velocity
        Velocity [m/s] `(voxels, 3)`; ``pos`` is then the position at the center of the first pulse.
    """
    return simulate_pools(seq, pos, b0, b1, [0.0], [t1], [t2], step=step, velocity=velocity)[:, 0]


def simulate_pools(
    seq: Sequence,
    pos: torch.Tensor,
    b0: torch.Tensor,
    b1: torch.Tensor,
    shift: list[float],
    t1: list[float],
    t2: list[float],
    exchange: torch.Tensor | None = None,
    initial: list[float] | None = None,
    equilibrium: list[float] | None = None,
    transverse_exchange: bool = True,
    step: float = 1e-6,
    velocity: torch.Tensor | None = None,
) -> torch.Tensor:
    """Get ``Mx + i My`` of each pool of each isochromat at every ADC sample, `(samples, pools, voxels)`.

    Parameters
    ----------
    seq
        The sequence; RF cells, ADC samples and block starts must lie on the grid of ``step``.
    pos
        Positions [m] `(voxels, 3)`, (z, y, x) order.
    b0
        Off-resonance [Hz] `(voxels,)`.
    b1
        Complex relative transmit field `(voxels,)`, or of every pulse `(pulses, voxels)`.
    shift
        Chemical shift of each pool [Hz].
    t1, t2
        Relaxation times of each pool [s].
    exchange
        Rates [1/s] `(pools, pools)`: ``exchange[p, q]`` from pool ``q`` to pool ``p``; the diagonal is a loss rate.
    initial, equilibrium
        Longitudinal magnetization of each pool at the start and at thermal equilibrium. Default: 1.
    transverse_exchange
        Transverse magnetization transfers between the pools (Bloch-McConnell). False: it is only lost by the
        pool it leaves, the slow-exchange limit.
    step
        Time step [s].
    velocity
        Velocity [m/s] `(voxels, 3)`; ``pos`` is then the position at the center of the first pulse.
    """
    timing = lowering.Timing(seq)
    start = timing.start
    total = float(start[-1] + timing.duration[-1])
    steps = round(total / step)
    edges = torch.arange(steps + 1, dtype=torch.float64) * step
    moment = timing.moments(edges).diff(dim=0)

    rf = torch.zeros(steps, dtype=torch.complex128)
    rf_pulse = torch.zeros(steps, dtype=torch.long)  # the pulse playing at every step
    centers, *_, pulse_shapes = lowering.pulses(timing, seq.larmor_frequency, None)
    for rep, (block, pulse) in enumerate(zip(timing.rf_blocks, timing.rfs, strict=True)):
        first = float(start[block] + pulse.delay) / step
        rot = pulse_shapes.repetition_rotation(rep)
        assert abs(first - round(first)) < 1e-6 and abs(float(pulse.dwell) - step) < 1e-12, 'RF off the time grid'
        rf[round(first) : round(first) + len(rot)] = rot
        rf_pulse[round(first) : round(first) + len(rot)] = rep

    adc_time, adc_phase, _ = lowering.adc_samples(timing, seq.larmor_frequency)
    sample_step = adc_time.double() / step
    assert torch.allclose(sample_step, sample_step.round(), atol=1e-6), 'ADC samples off the time grid'
    sample_at = {int(i): k for k, i in enumerate(sample_step.round().long().tolist())}

    pools = len(shift)
    ones = torch.ones(pools, dtype=torch.float64)
    r1, r2 = 1 / torch.tensor(t1, dtype=torch.float64), 1 / torch.tensor(t2, dtype=torch.float64)
    rate = torch.zeros(pools, pools, dtype=torch.float64) if exchange is None else exchange.double()
    transfer = rate - torch.diag(rate.diagonal())
    leaving = torch.diag(transfer.sum(0) + rate.diagonal())
    m_equilibrium = ones if equilibrium is None else torch.tensor(equilibrium, dtype=torch.float64)
    longitudinal, regrowth = _propagator(transfer - leaving - torch.diag(r1), r1 * m_equilibrium, step / 2)
    kept = transfer if transverse_exchange else torch.zeros_like(transfer)
    transverse, _ = _propagator(kept - leaving - torch.diag(r2), 0 * ones, step / 2)

    def relax(m: torch.Tensor) -> torch.Tensor:
        return torch.cat(
            (m[..., :2].transpose(1, 2) @ transverse.T, m[..., 2:].transpose(1, 2) @ longitudinal.T + regrowth), 1
        ).transpose(1, 2)

    m = torch.zeros(len(pos), pools, 3, dtype=torch.float64)
    m[..., 2] = ones if initial is None else torch.tensor(initial, dtype=torch.float64)
    out = torch.zeros(len(adc_time), pools, len(pos), dtype=torch.complex128)
    pos, b1 = pos.double(), b1.to(torch.complex128)
    velocity = torch.zeros_like(pos) if velocity is None else velocity.double()
    first_center = float(centers[0])
    off_resonance = b0.double()[:, None] + torch.tensor(shift, dtype=torch.float64)
    for i in range(steps + 1):
        if i in sample_at:
            k = sample_at[i]
            out[k] = (torch.complex(m[..., 0], m[..., 1]) * torch.exp(1j * adc_phase[k].double())).T
        if i == steps:
            break
        field = (rf[i] * (b1 if b1.ndim == 1 else b1[rf_pulse[i]]))[:, None].expand(-1, pools)
        # Precession exp(-2πi f t) of Mx + i My is a right-handed rotation by -2π f t about z.
        here = pos + velocity * (float(edges[i]) + step / 2 - first_center)  # at the middle of the step
        z = -2 * math.pi * ((moment[i] @ here.T)[:, None] + off_resonance * step)
        m = relax(m)
        m = _rotate(m, torch.stack((field.real, field.imag, z), -1))
        m = relax(m)
    return out


def simulate_pulseq(
    seq: Sequence,
    pos: torch.Tensor,
    b0: torch.Tensor,
    b1: torch.Tensor,
    step: float = 1e-6,
) -> torch.Tensor:
    """Get the demodulated signal of each isochromat at every ADC sample as Pulseq defines it, `(samples, voxels)`.

    Reads the RF and ADC events directly, not through `mr1.pdg.lowering`: spins precess right-handed, as
    ``exp(+2πi (f t + k·r))``; a pulse is ``signal · exp(i (phase_offset + 2π f t))`` with ``t`` from the start of
    its shape, times ``b1``; the receiver multiplies by ``exp(-i (phase_offset + modulation + 2π f t))`` with
    ``t`` from the start of the ADC. No relaxation. This is the sense of raw scanner data; mr1 returns
    ``-i`` times its conjugate. Only the gradient moments come from `mr1.pdg.lowering`.

    Parameters
    ----------
    seq
        The sequence; RF samples on their raster (no time shape), and RF cells, ADC samples and block starts
        on the grid of ``step``.
    pos
        Positions [m] `(voxels, 3)`, (z, y, x) order.
    b0
        Off-resonance [Hz] `(voxels,)`.
    b1
        Complex relative transmit field `(voxels,)`, or of every pulse `(pulses, voxels)`.
    step
        Time step [s].
    """
    timing = lowering.Timing(seq)
    start = timing.start
    steps = round(float(start[-1] + timing.duration[-1]) / step)
    rf_pulse = torch.zeros(steps, dtype=torch.long)  # the pulse playing at every step
    moment = timing.moments(torch.arange(steps + 1, dtype=torch.float64) * step).diff(dim=0)
    rf = torch.zeros(steps, dtype=torch.complex128)
    for p, (block, pulse) in enumerate(zip(timing.rf_blocks, timing.rfs, strict=True)):
        assert not pulse.explicit, 'RF with a time shape'
        first, dwell = float(start[block] + pulse.delay) / step, float(pulse.dwell)
        cells = round(dwell / step)
        assert abs(first - round(first)) < 1e-6 and abs(cells * step - dwell) < 1e-12, 'RF off the time grid'
        frequency, phase = (float(x) for x in pulse.offsets(seq.larmor_frequency))
        time = (torch.arange(len(pulse.signal), dtype=torch.float64) + 0.5) * dwell
        samples = pulse.signal.to(torch.complex128) * torch.exp(1j * (phase + 2 * math.pi * frequency * time))
        rf[round(first) : round(first) + cells * len(samples)] = (2 * math.pi * step * samples).repeat_interleave(cells)
        rf_pulse[round(first) : round(first) + cells * len(samples)] = p
    sample_at: dict[int, int] = {}
    demodulation = []
    for block, adc in zip(timing.adc_index.tolist(), timing.adcs, strict=True):
        frequency, phase = (float(x) for x in adc.offsets(seq.larmor_frequency))
        since_start = (torch.arange(adc.num_samples, dtype=torch.float64) + 0.5) * float(adc.dwell)
        modulation = 0.0 if adc.phase_modulation is None else adc.phase_modulation.double()
        at = (float(start[block] + adc.delay) + since_start) / step
        assert torch.allclose(at, at.round(), atol=1e-6), 'ADC samples off the time grid'
        for i in at.round().long().tolist():
            sample_at[i] = len(sample_at)
        demodulation.append(torch.exp(-1j * (phase + modulation + 2 * math.pi * frequency * since_start)))
    receiver = torch.cat(demodulation)
    m = torch.zeros(len(pos), 3, dtype=torch.float64)
    m[:, 2] = 1
    out = torch.zeros(len(receiver), len(pos), dtype=torch.complex128)
    pos, b0, b1 = pos.double(), b0.double(), b1.to(torch.complex128)
    for i in range(steps + 1):
        if i in sample_at:
            k = sample_at[i]
            out[k] = torch.complex(m[:, 0], m[:, 1]) * receiver[k]
        if i == steps:
            break
        field = rf[i] * (b1 if b1.ndim == 1 else b1[rf_pulse[i]])
        m = _rotate(m, torch.stack((field.real, field.imag, 2 * math.pi * (moment[i] @ pos.T + b0 * step)), -1))
    return out
