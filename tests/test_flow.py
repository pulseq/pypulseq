"""Tests for through-plane flow: moving spins against the isochromat reference, and inflow of fresh spins."""

import math
from collections.abc import Callable

import numpy as np
import pytest
import torch
from mr2.data import SpatialDimension

import mr1
from mr1.model import ThroughPlaneFlow, make_voxels
from mr1.model.flow import flow_voxels
from mr1.pdg import Pruning, Tissue, build_plan, execute, lower
from mr1.pdg.data import Voxels
from mr1.seq import Block, Sequence, make_adc, make_block_pulse, make_sinc_pulse, make_trapezoid
from tests import bloch
from tests.helper import DEVICES, SYSTEM
from tests.test_pulses import SLICE, point_voxels, relative_error, spin_echo

RAMP = 1e-4
"""Gradient ramp time [s]."""
WINDOW = 0.064
"""Thickness of the window of the inflow phantom along z [m]."""


def moving_column(velocity: float) -> tuple[torch.Tensor, torch.Tensor]:
    """Positions along z from upstream of the slice into it, at the center of the first pulse, and velocities."""
    z = torch.linspace(-2.5 * SLICE, 1.2 * SLICE, 19, dtype=torch.float64)
    pos = torch.stack((z, 0.1 * z, -0.2 * z), 1)
    return pos, torch.tensor((velocity, 0.03, -0.05), dtype=torch.float64).expand_as(pos)


def ramped_spin_echo() -> Sequence:
    """Get the spin echo with an excitation played during the ramps of its slice-selection gradient."""
    seq = spin_echo()
    rf, gz = seq.blocks[0].rf, seq.blocks[0].gz
    ramp = make_trapezoid(
        'z', amplitude=gz.amplitude, rise_time=0.8e-3, flat_time=0.4e-3, delay=rf.delay, system=SYSTEM
    )
    rephaser = make_trapezoid('z', area=-ramp.area / 2, duration=1e-3, system=SYSTEM)
    return Sequence([Block.from_events(rf, ramp), Block.from_events(rephaser), *seq.blocks[2:]])


@pytest.mark.parametrize(
    ('sequence', 'max_segment', 'velocity'),
    [(spin_echo, None, 0.5), (spin_echo, None, 2.0), (ramped_spin_echo, None, 2.0), (spin_echo, 5e-4, 2.0)],
    ids=['slow', 'fast', 'gradient ramps during the pulse', 'segmented pulses'],
)
def test_moving_spins_match_bloch(sequence: Callable[[], Sequence], max_segment: float | None, velocity: float) -> None:
    """Spins excited in one place and refocused in another (6 mm in 3 ms at 2 m/s), with relaxation-free echoes.

    Pulses act where the spins are during the pulse, and the gradients encode their path: exact up to the time step
    of the reference, also with gradients that change during a pulse and with pulses split into segments.
    """
    pos, speed = moving_column(velocity)
    b0, b1 = torch.zeros(len(pos), dtype=torch.float64), torch.full((len(pos),), 0.9 + 0.1j, dtype=torch.complex128)
    reference = bloch.simulate(sequence(), pos, b0, b1, math.inf, math.inf, velocity=speed)
    events = lower(sequence(), max_segment)
    plan = build_plan(events, [Tissue(math.inf, math.inf)], pruning=Pruning.none())
    voxels = point_voxels(pos, b0, b1, math.inf, math.inf)
    with torch.no_grad():
        moving = execute(plan, events, voxels, voxel_motion=lambda t: pos + speed * t[:, None, None])
        static = execute(plan, events, voxels)
    assert relative_error(moving, reference) < 1e-6
    assert relative_error(static, reference) > 0.1


def in_order(voxels: Voxels) -> torch.Tensor:
    """Order of the packets by component and position (z, y, x)."""
    pos = voxels.pos.detach().cpu().double().numpy().round(6)  # [µm]: float32 positions
    component = np.zeros(len(pos)) if voxels.component is None else voxels.component.cpu().numpy()
    return torch.as_tensor(np.lexsort((pos[:, 2], pos[:, 1], pos[:, 0], component)), device=voxels.pos.device)


@pytest.mark.parametrize('nz', [4, 5])
def test_static_packets_are_those_of_make_voxels(nz: int) -> None:
    fov, samples = SpatialDimension(0.002 * nz, 0.002, 0.004), 4
    maps = {'m0': torch.rand(2, nz, 1, 2) + 0.1, 't1': torch.linspace(1, 2, nz)[:, None, None], 't2': torch.tensor(0.1)}
    static = flow_voxels(maps, fov, ThroughPlaneFlow(0.0), 0.1, samples=samples)
    expected = make_voxels(maps, fov, slice_samples=samples)
    assert static.window == pytest.approx(((-(nz // 2) - 0.5) * 0.002, (nz - nz // 2 - 0.5) * 0.002))
    ours, theirs = in_order(static.voxels), in_order(expected)
    for name in ('pos', 'm0', 'r1', 'component'):
        torch.testing.assert_close(getattr(static.voxels, name)[ours], getattr(expected, name)[theirs])
    torch.testing.assert_close(static.voxels.nyquist, expected.nyquist)


@pytest.mark.parametrize('velocity', [0.1, -0.1])
def test_packets_cover_the_window_and_the_inflow(velocity: float) -> None:
    """Flowing columns extend upstream by what flows in, with the properties of the upstream edge voxel."""
    fov, samples, duration = SpatialDimension(0.008, 0.002, 0.002), 4, 0.1
    t1 = torch.tensor([1.0, 1.1, 1.2, 1.3])[:, None, None]  # (z, y, x), 2 mm voxels
    maps = {'m0': torch.ones(4, 1, 2), 't1': t1, 't2': torch.tensor(0.1)}
    # One column flows at 0.1 m/s (10 mm in the sequence: 5 voxels upstream), the other stays.
    flowing = flow_voxels(maps, fov, ThroughPlaneFlow(torch.tensor([[velocity, 0.0]])), duration, samples=samples)
    lo, hi = flowing.window
    x = flowing.voxels.pos[:, 2]
    moving = x < 0
    assert int(moving.sum()) == (4 + 5) * samples and int((~moving).sum()) == 4 * samples
    z = flowing.voxels.pos[:, 0]
    upstream = z < lo if velocity > 0 else z > hi
    assert int(upstream.sum()) == 5 * samples
    edge = 1 / 1.0 if velocity > 0 else 1 / 1.3
    torch.testing.assert_close(flowing.voxels.r1[upstream], torch.full((5 * samples,), edge))
    later = flowing.motion(torch.tensor([0.0, duration]))
    torch.testing.assert_close(later[1, :, 0] - later[0, :, 0], torch.where(moving, velocity * duration, 0.0))
    end = later[1, moving, 0]
    assert (end.min() >= lo - 1e-12) if velocity > 0 else (end.max() <= hi + 1e-12)  # every packet reaches the window


@pytest.mark.parametrize('device', DEVICES)
def test_flow_voxels_thresholds_tissues_and_devices(device: str) -> None:
    """Packets of tissues on any device.

    Background below the threshold may have no relaxation times; tissues keep their component; scalar maps may stay
    on the CPU; coil sensitivities without z are static.
    """
    fov = SpatialDimension(0.004, 0.002, 0.004)
    m0 = torch.tensor([[[1.0, 1e-8], [1.0, 1.0]], [[0.5, 0.0], [0.0, 0.5]]], device=device)[:, :, None]  # (2, z, 1, x)
    t1 = torch.where(m0 > 1e-6, 1.0, 0.0)
    maps = {'m0': m0, 't1': t1, 't2': torch.tensor(0.1)}
    csm = torch.tensor([1.0, 2.0j], device=device)[:, None, None, None].expand(2, 1, 1, 2).to(torch.complex64)
    packets = flow_voxels(maps, fov, ThroughPlaneFlow(torch.tensor(0.01)), 0.1, csm, samples=2)
    voxels = packets.voxels
    assert voxels.pos.device.type == torch.device(device).type
    # Half a voxel upstream: one more row; per tissue and column, the voxels with m0 among them.
    assert len(voxels) == 2 * (3 + 1 + 2 + 1)
    assert set(voxels.component.tolist()) == {0, 1}
    expected = torch.tensor([1.0, 2.0j], dtype=torch.complex64)[:, None].expand(2, len(voxels))
    torch.testing.assert_close(voxels.coil.cpu(), expected)
    with pytest.raises(ValueError, match='coil sensitivities'):
        flow_voxels(maps, fov, ThroughPlaneFlow(0.01), 0.1, csm.expand(2, 2, 1, 2))
    with pytest.raises(ValueError, match='scalar or a map'):
        flow_voxels(maps, fov, ThroughPlaneFlow(torch.zeros(2)), 0.1)
    with pytest.raises(ValueError, match='exchange'):
        flow_voxels(maps | {'exchange': torch.zeros(2, 2)}, fov, ThroughPlaneFlow(0.0), 0.1)


def saturation_profile(saturations: int = 8, tr: float = 10e-3, n: int = 64) -> Sequence:
    """Slice-selective saturation at z = 0 every ``tr``, then a hard 90° pulse and a readout along z.

    The readout covers twice the window, so the edges of the observed slab are visible.
    """
    shape = {'duration': 2e-3, 'slice_thickness': SLICE, 'time_bw_product': 4, 'apodization': 0.5, 'system': SYSTEM}
    rf, gz, _ = make_sinc_pulse(math.pi / 2, return_gz=True, use='excitation', **shape)
    crusher = make_trapezoid('z', area=8 / SLICE, flat_time=2e-3, rise_time=RAMP, system=SYSTEM)
    blocks = []
    for _ in range(saturations):
        blocks += [Block.from_events(rf, gz), Block.from_events(crusher), Block.from_events(min_duration=tr - 4.2e-3)]
    readout_fov, dwell = 2 * WINDOW, 1e-5
    amplitude = 1 / (readout_fov * dwell)
    prephaser = make_trapezoid(
        'z', area=-(n / 2 + 0.5) / readout_fov - amplitude * RAMP / 2, flat_time=5e-4, rise_time=RAMP, system=SYSTEM
    )
    readout = make_trapezoid(
        'z', area=n / readout_fov + amplitude * RAMP, flat_time=n * dwell, rise_time=RAMP, system=SYSTEM
    )
    blocks += [
        Block.from_events(make_block_pulse(math.pi / 2, duration=1e-4, system=SYSTEM, use='excitation')),
        Block.from_events(prephaser),
        Block.from_events(readout, make_adc(n, dwell=dwell, delay=RAMP, system=SYSTEM)),
    ]
    return Sequence(blocks, definitions={'FOV': [0.01, 0.01, readout_fov]})


def profile(velocity: float) -> tuple[torch.Tensor, torch.Tensor]:
    """Get the positions [m] and the magnitude of the projection along z of a column flowing with ``velocity``."""
    seq = saturation_profile()
    model = mr1.PDGSignalModel(
        seq, fov=SpatialDimension(WINDOW, 0.01, 0.01), slice_samples=8, flow=ThroughPlaneFlow(velocity)
    )
    signal = model(torch.ones(64, 1, 1), torch.tensor(1.2), torch.tensor(0.2))[0].reshape(-1)
    projection = torch.fft.fftshift(torch.fft.ifft(torch.fft.ifftshift(signal))).abs()
    z = (torch.arange(len(signal)) - len(signal) // 2) * (2 * WINDOW / len(signal))
    return z, projection


def test_upstream_spins_are_fresh_and_downstream_spins_saturated() -> None:
    """A spatially encoded inflow experiment: the saturated band flows downstream, fresh spins flow in.

    Saturation pulses at 0, 10, ..., 70 ms, the readout at about 81 ms. At 0.2 m/s, spins that were in the slice
    at a saturation are, at the readout, in a band from 2 mm (last pulse) to 16 mm (first pulse) downstream of it.
    """
    z, still = profile(0.0)
    fresh = still[(z.abs() > 0.008) & (z.abs() < 0.025)].mean()

    def level(along: torch.Tensor, projection: torch.Tensor, lo: float, hi: float) -> float:
        """Mean of the projection from ``lo`` to ``hi`` along the flow, relative to fresh spins."""
        return float(projection[(along >= lo) & (along <= hi)].mean() / fresh)

    assert level(z, still, -0.002, 0.002) < 0.5  # static: only the slice is saturated
    assert level(z, still, 0.004, 0.014) == pytest.approx(1.0, abs=0.03)
    for velocity in (0.2, -0.2):
        z, flowing = profile(velocity)
        along = z * math.copysign(1.0, velocity)
        assert level(along, flowing, -0.026, -0.006) == pytest.approx(1.0, abs=0.04)  # upstream: fresh
        # The saturated band, downstream. Crossing the slice, a spin is flipped 2 or 3 times at different points of
        # the slice profile, so it is not fully saturated.
        assert level(along, flowing, 0.004, 0.014) < 0.3
        assert level(along, flowing, 0.022, 0.028) == pytest.approx(1.0, abs=0.04)
        assert level(along, flowing, 0.036, 0.054) < 0.04  # outside the slab


@pytest.mark.parametrize('velocity', [-0.1, 0.1])
def test_fresh_spins_enter_only_after_crossing_the_boundary(velocity: float) -> None:
    """A hard pulse excites only the slab. At 0.1 m/s the four packets are replaced in 80 ms."""
    rf = Block.from_events(make_block_pulse(math.pi / 2, duration=1e-4, system=SYSTEM, use='excitation'))
    adc = Block.from_events(make_adc(2, dwell=1e-5, system=SYSTEM))
    maps = (torch.ones(4, 1, 1, dtype=torch.float64), torch.tensor(1.2), torch.tensor(0.2))

    def acquire(*tail: Block) -> torch.Tensor:
        model = mr1.PDGSignalModel(
            Sequence([rf, adc, *tail]), fov=SpatialDimension(0.008, 0.01, 0.01), flow=ThroughPlaneFlow(velocity)
        )
        return model(*maps)[0].abs().reshape(-1, 2)

    original = acquire()[0]
    assert original[0] == pytest.approx(4.0, rel=1e-3)
    delay = Block.from_events(min_duration=0.08)
    torch.testing.assert_close(acquire(delay)[0], original)
    first, washed_out, fresh = acquire(delay, adc, rf, adc)
    torch.testing.assert_close(first, original)
    torch.testing.assert_close(washed_out, torch.zeros_like(original))
    torch.testing.assert_close(fresh, original)
    # After 20 ms one packet is fresh and the other three have only their T1 recovery.
    partial = acquire(Block.from_events(min_duration=0.02), adc, rf, adc)
    assert partial[-1, 0] == pytest.approx(1 + 3 * (1 - math.exp(-0.02 / 1.2)), abs=0.001)
    # A new velocity keeps the plan, which must not have pruned the fresh arrivals.
    seq = Sequence([rf, adc, Block.from_events(min_duration=0.02), adc, rf, adc])
    model = mr1.PDGSignalModel(seq, fov=SpatialDimension(0.008, 0.01, 0.01), flow=ThroughPlaneFlow(0.0))
    model(*maps)
    model.flow = ThroughPlaneFlow(velocity)
    torch.testing.assert_close(model(*maps)[0].abs().reshape(-1, 2), partial)


def test_exit_during_readout() -> None:
    """One packet leaves every 20 ms, starting at 10 ms. New arrivals missed the pulse."""
    rf = make_block_pulse(math.pi / 2, duration=1e-4, system=SYSTEM, use='excitation')
    adc = make_adc(10, dwell=0.01, system=SYSTEM)
    model = mr1.PDGSignalModel(
        Sequence([Block.from_events(rf), Block.from_events(adc)]),
        fov=SpatialDimension(0.008, 0.01, 0.01),
        flow=ThroughPlaneFlow(0.1),
    )
    initial = torch.ones(4, 1, 1, requires_grad=True)
    (signal,) = model(torch.ones_like(initial), torch.tensor(1.2), torch.tensor(math.inf), initial=initial)
    magnitude = signal.abs().flatten()
    torch.testing.assert_close(magnitude, initial.new_tensor([4, 3, 3, 2, 2, 1, 1, 0, 0, 0]))
    (gradient,) = torch.autograd.grad(magnitude.sum(), initial)
    torch.testing.assert_close(gradient.flatten(), initial.new_tensor([7, 5, 3, 1]))


def test_flow_without_velocity_matches_static_slices() -> None:
    seq = saturation_profile(saturations=2, n=16)
    fov = SpatialDimension(WINDOW, 0.01, 0.01)
    maps = (torch.ones(8, 1, 1), torch.tensor(1.2), torch.tensor(0.2))
    static = mr1.PDGSignalModel(seq, fov=fov, slice_samples=4)(*maps)[0]
    flowing = mr1.PDGSignalModel(seq, fov=fov, slice_samples=4, flow=ThroughPlaneFlow(0.0))(*maps)[0]
    torch.testing.assert_close(flowing, static, rtol=1e-4, atol=1e-5 * float(static.abs().max()))


def test_velocity_gradient_matches_finite_differences() -> None:
    """Through the slice-selective pulses and the flow phase."""
    seq = saturation_profile(saturations=2, tr=6e-3, n=16)
    fov = SpatialDimension(WINDOW, 0.01, 0.01)
    maps = (torch.ones(8, 1, 1, dtype=torch.float64), torch.tensor(1.2).double(), torch.tensor(0.2).double())
    plan_model = mr1.PDGSignalModel(seq, fov=fov, slice_samples=4, flow=ThroughPlaneFlow(0.3))
    plan_model(*maps)

    def loss(velocity: torch.Tensor) -> torch.Tensor:
        plan_model.flow = ThroughPlaneFlow(velocity)
        signal = plan_model(*maps)[0]
        return (signal.real + 0.4 * signal.imag).square().sum()

    velocity = torch.tensor(0.3, dtype=torch.float64, requires_grad=True)
    (gradient,) = torch.autograd.grad(loss(velocity), velocity)
    step = 1e-6
    with torch.no_grad():
        difference = (loss(velocity + step) - loss(velocity - step)) / (2 * step)
    assert gradient.abs() > 0
    torch.testing.assert_close(gradient, difference, rtol=1e-5, atol=0)


def test_flow_without_magnetization_has_no_signal() -> None:
    seq = saturation_profile(saturations=1, n=16)
    model = mr1.PDGSignalModel(seq, fov=SpatialDimension(WINDOW, 0.01, 0.01), flow=ThroughPlaneFlow(0.1))
    (signal,) = model(torch.zeros(4, 1, 1), torch.tensor(1.2), torch.tensor(0.2))
    assert signal.shape[-1] == 16
    assert torch.all(signal == 0)


def test_packet_rows_and_positions_are_exact() -> None:
    """Rows are selected in float64 and packets sit exactly at their voxel centers, also in float32 maps."""
    maps = {'m0': torch.ones(1, 256, 256), 't1': torch.tensor(1.0), 't2': torch.tensor(0.1)}
    packets = flow_voxels(maps, SpatialDimension(0.01, 0.256, 0.256), ThroughPlaneFlow(0.0), 0.1, samples=2)
    assert packets.voxels.dtype == torch.float32
    assert sorted(set(packets.voxels.pos[:, 0].tolist())) == pytest.approx([-0.0025, 0.0025], rel=1e-6)
    column = maps | {'m0': torch.ones(1, 1, 1, dtype=torch.float64)}
    fov = SpatialDimension(0.01, 0.01, 0.01)
    cases = [
        (0.01, 0.5, 0.0, [-0.01, 0.0]),  # a Python float as precise as a float64 tensor
        (torch.tensor(0.01, dtype=torch.float64), 0.5, 0.0, [-0.01, 0.0]),
        (1.0, 0.001, -0.006, [0.0, 0.01]),  # in the window during the first pulse, before its center
    ]
    for velocity, duration, start, expected in cases:
        packets = flow_voxels(column, fov, ThroughPlaneFlow(velocity), duration, start_time=start)
        positions = torch.tensor(expected, dtype=torch.float64)
        torch.testing.assert_close(packets.voxels.pos[:, 0], positions, atol=0, rtol=0)
