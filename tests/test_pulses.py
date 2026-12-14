"""Tests for finite-duration RF pulses against the independent isochromat reference in `tests.bloch`."""

import math
from dataclasses import replace

import pytest
import torch

from mr1.pdg import EventSequence, Pruning, Tissue, Voxels, build_plan, execute, lower
from mr1.pdg.pulses import pulse_rotations, rf_coefficients
from mr1.seq import (
    RF,
    Block,
    Sequence,
    TrapezoidGradient,
    make_adc,
    make_arbitrary_rf,
    make_block_pulse,
    make_sinc_pulse,
    make_trapezoid,
    scale_grad,
)
from tests import bloch
from tests.helper import DEVICES, SYSTEM
from tests.sequences import bssfp

SLICE = 5e-3


def spin_echo() -> Sequence:
    """Slice-selective sinc excitation, crushers around a slice-selective sinc refocusing pulse, two readouts."""
    shape = {'duration': 2e-3, 'slice_thickness': SLICE, 'time_bw_product': 4, 'return_gz': True, 'system': SYSTEM}
    rf, gz, gz_rephase = make_sinc_pulse(math.radians(70), apodization=0.5, use='excitation', **shape)
    rf180, gz180, _ = make_sinc_pulse(math.pi, phase_offset=math.pi / 2, use='refocusing', **shape)
    crusher = make_trapezoid('z', area=200.0, duration=1e-3, system=SYSTEM)
    adc = make_adc(8, dwell=1e-5, system=SYSTEM)
    return Sequence(
        [
            Block.from_events(rf, gz),
            Block.from_events(gz_rephase),
            Block.from_events(adc),
            Block.from_events(crusher),
            Block.from_events(rf180, gz180),
            Block.from_events(crusher),
            Block.from_events(adc),
        ]
    )


def column(device: str, b0: float | None = None) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Positions across and beyond the slice, off-resonance and a complex B1."""
    z = torch.linspace(-1.2 * SLICE, 1.2 * SLICE, 13, device=device)
    pos = torch.stack((z, torch.zeros_like(z), torch.zeros_like(z)), 1)
    off = torch.linspace(-30, 30, len(z), device=device) if b0 is None else torch.full_like(z, b0)
    b1 = torch.full_like(z, 0.9, dtype=torch.complex64) * complex(math.cos(0.2), math.sin(0.2))
    return pos, off, b1


def point_voxels(pos: torch.Tensor, b0: torch.Tensor, b1: torch.Tensor, t1: float, t2: float) -> Voxels:
    """Point voxels with one receive channel each, so the signal of every voxel stays separate."""
    n = len(pos)
    ones = torch.ones(n, device=pos.device, dtype=pos.dtype)
    return Voxels(
        m0=ones,
        r1=ones / t1,
        r2=ones / t2,
        r2dash=0 * ones,
        d=0 * ones,
        b0=b0,
        b1=b1,
        pos=pos,
        coil=torch.eye(n, dtype=pos.dtype.to_complex(), device=pos.device),
        nyquist=torch.full((3,), math.inf, device=pos.device, dtype=pos.dtype),
        voxel_shape='point',
    )


def simulate(seq: Sequence, voxels: Voxels, t1: float, t2: float, max_segment: float | None = None) -> torch.Tensor:
    """Simulate without pruning, `(adc samples, voxels)`."""
    events = lower(seq, max_segment).to(voxels.device)
    plan = build_plan(events, [Tissue(t1, t2)], pruning=Pruning.none())
    with torch.no_grad():
        return execute(plan, events, voxels)


def relative_error(signal: torch.Tensor, reference: torch.Tensor) -> float:
    reference = reference.to(signal.device, signal.dtype)
    return float((signal - reference).abs().max() / reference.abs().max())


@pytest.mark.parametrize('device', DEVICES)
@pytest.mark.parametrize(('dtype', 'tolerance'), [(torch.float32, 1e-5), (torch.float64, 1e-10)])
def test_shaped_pulses_match_bloch_without_relaxation(device: str, dtype: torch.dtype, tolerance: float) -> None:
    """Slice profiles, refocusing and off-resonance during the pulses: exact up to rounding."""
    t1 = t2 = math.inf
    pos, b0, b1 = column(device)
    reference = bloch.simulate(spin_echo(), pos.cpu(), b0.cpu(), b1.cpu(), t1, t2)
    voxels = point_voxels(pos.to(dtype), b0.to(dtype), b1.to(dtype.to_complex()), t1, t2)
    signal = simulate(spin_echo(), voxels, t1, t2)
    assert signal.dtype == dtype.to_complex()
    assert relative_error(signal, reference) < tolerance
    assert relative_error(simulate(spin_echo(), voxels, t1, t2, max_segment=5e-4), reference) < tolerance
    events = lower(spin_echo()).to(device)
    plan = build_plan(events, [Tissue(t1, t2)], pruning=Pruning.none())
    with torch.no_grad():
        instantaneous = execute(plan, events, voxels, pulses='instantaneous')
    assert relative_error(instantaneous, reference) > 0.5  # no slice profile


def test_split_pulses_converge_with_relaxation() -> None:
    """Relaxation during the pulses: segments shorter than about T2 / 300 bring the error below 1e-3."""
    t1, t2 = 0.8, 0.08
    pos, b0, b1 = column('cpu')
    reference = bloch.simulate(spin_echo(), pos, b0, b1, t1, t2)
    voxels = point_voxels(pos, b0, b1, t1, t2)
    whole = relative_error(simulate(spin_echo(), voxels, t1, t2), reference)
    split = relative_error(simulate(spin_echo(), voxels, t1, t2, max_segment=2.5e-4), reference)
    assert split < 1e-3 < whole


def test_hard_pulses_without_gradients_are_instantaneous() -> None:
    """On resonance and without gradients during the pulse, a shaped block pulse is the instantaneous rotation."""
    events = lower(bssfp(8))
    pos, _, b1 = column('cpu', b0=0.0)
    voxels = point_voxels(pos, torch.zeros(len(pos)), b1, 1.0, 0.1)
    shaped, instantaneous = rf_coefficients(events, voxels), rf_coefficients(events, voxels, 'instantaneous')
    torch.testing.assert_close(shaped, instantaneous, rtol=0, atol=2e-6)


def test_pulse_rotation_gradients() -> None:
    """Gradients of the pulse rotation in float64 with respect to B1, B0, position and the RF shape."""
    events = lower(spin_echo())
    assert events.pulses is not None
    pos, b0, b1 = column('cpu')
    pos, b0, b1 = pos[4:7].double(), b0[4:7].double(), b1[4:7].to(torch.complex128)
    rotation = events.pulses.rotation.clone()

    def rotations(rotation: torch.Tensor, pos: torch.Tensor, b0: torch.Tensor, b1: torch.Tensor) -> torch.Tensor:
        assert events.pulses is not None
        seq = replace(events, pulses=replace(events.pulses, rotation=rotation))
        a, b = pulse_rotations(seq, point_voxels(pos, b0, b1, 1.0, 0.1))
        return torch.view_as_real(torch.stack((a, b)))

    inputs = (rotation.requires_grad_(), pos.requires_grad_(), b0.requires_grad_(), b1.requires_grad_())
    assert torch.autograd.gradcheck(rotations, inputs, eps=1e-7, atol=1e-5, fast_mode=True)


def test_constant_pulse_gradients_match_gradcheck() -> None:
    """Constant (block) pulses must not merge cells and corrupt per-sample RF gradients."""
    sig = torch.full((12,), 1250.0 + 0.0j, dtype=torch.complex128, requires_grad=True)
    gz = TrapezoidGradient(amplitude=1e4, rise_time=0.0, flat_time=1.2e-4, fall_time=0.0, channel='z')
    voxels = point_voxels(
        torch.tensor([[0.002, 0.0, 0.0]], dtype=torch.float64),
        torch.zeros(1, dtype=torch.float64),
        torch.ones(1, dtype=torch.complex128),
        1.0,
        0.1,
    )

    def fn(signal: torch.Tensor) -> torch.Tensor:
        rf = RF(signal=signal, center=6e-5, dwell=1e-5)
        a, b = pulse_rotations(lower(Sequence([Block.from_events(rf, gz)])), voxels)
        return torch.view_as_real(torch.stack((a, b)))

    assert torch.autograd.gradcheck(fn, (sig,), eps=1e-6, atol=1e-5)


def test_equal_leaf_pulses_receive_distinct_gradients() -> None:
    """Dedup must be disabled when sequence pulse shapes require grad, so equal leaves keep separate gradients."""
    angles = torch.full((2,), math.radians(60), dtype=torch.float64, requires_grad=True)
    rf0 = make_block_pulse(math.radians(60), duration=1e-4, system=SYSTEM)
    rf1 = make_block_pulse(math.radians(60), duration=1e-4, system=SYSTEM)
    rf0.amplitude = angles[0] / (2 * math.pi * 1e-4)
    rf1.amplitude = angles[1] / (2 * math.pi * 1e-4)
    adc = make_adc(4, dwell=1e-5, system=SYSTEM)
    seq = Sequence(
        [Block.from_events(rf0), Block.from_events(min_duration=5e-3), Block.from_events(rf1), Block.from_events(adc)]
    )
    voxels = point_voxels(
        torch.zeros((1, 3), dtype=torch.float64),
        torch.zeros(1, dtype=torch.float64),
        torch.ones(1, dtype=torch.complex128),
        1.0,
        0.1,
    )
    events = lower(seq)
    plan = build_plan(events, [Tissue(1.0, 0.1)], pruning=Pruning.none())
    sig = execute(plan, events, voxels)
    (grad,) = torch.autograd.grad(sig.abs().square().sum(), angles)
    # Finite differences for each leaf independently
    eps = 1e-6
    expected = []
    for i in range(2):
        vals = []
        for sign in (1.0, -1.0):
            a = angles.detach().clone()
            a[i] += sign * eps
            r0 = make_block_pulse(float(a[0]), duration=1e-4, system=SYSTEM)
            r1 = make_block_pulse(float(a[1]), duration=1e-4, system=SYSTEM)
            s = execute(
                plan,
                lower(
                    Sequence(
                        [
                            Block.from_events(r0),
                            Block.from_events(min_duration=5e-3),
                            Block.from_events(r1),
                            Block.from_events(adc),
                        ]
                    )
                ),
                voxels,
            )
            vals.append(float(s.abs().square().sum()))
        expected.append((vals[0] - vals[1]) / (2 * eps))
    torch.testing.assert_close(grad, torch.tensor(expected, dtype=torch.float64), rtol=1e-4, atol=1e-6)


def test_negative_flip_angles_in_the_prepass() -> None:
    """A rotation by -α about the axis at φ is the rotation by α about φ + π."""
    events = lower(bssfp(8))
    flipped = EventSequence(**{**vars(events), 'angle': -events.angle, 'phase': events.phase + math.pi})
    graph, expected = (build_plan(seq, [Tissue(1.0, 0.1)]).graph for seq in (flipped, events))
    assert graph.keys() == expected.keys()
    for name in graph:
        torch.testing.assert_close(torch.tensor(graph[name]), torch.tensor(expected[name]), msg=name)


def test_block_pulse_segments_keep_their_usage() -> None:
    """Only the segment holding the pulse center keeps the pulse's usage, so the nominal trajectory is unchanged."""
    rf = make_block_pulse(math.pi, duration=2e-3, use='refocusing', system=SYSTEM)
    excitation = make_block_pulse(math.pi / 2, duration=1e-4, use='excitation', system=SYSTEM)
    adc = make_adc(4, dwell=1e-5, system=SYSTEM)
    seq = Sequence(
        [Block.from_events(excitation), Block.from_events(adc), Block.from_events(rf), Block.from_events(adc)]
    )
    split = lower(seq, 5e-4)
    assert split.roles == ('excitation', 'none', 'none', 'refocusing', 'none')
    assert split.pulses is not None and split.pulses.counts == (100, 500, 500, 500, 500)
    whole = lower(seq)
    torch.testing.assert_close(split.kspace()[split.adc, :3], whole.kspace()[whole.adc, :3])


def test_opposite_slice_gradients_mirror_rotations_and_position_derivatives() -> None:
    """Reversing Gz mirrors the slice profile and reverses its derivative at the origin."""
    rf, gz, _ = make_sinc_pulse(
        math.radians(30), duration=2e-3, slice_thickness=SLICE, time_bw_product=4, freq_offset=1000.0,
        return_gz=True, system=SYSTEM,
    )  # fmt: skip
    events = lower(Sequence([Block(rf=rf, gz=gz), Block(rf=rf, gz=scale_grad(gz, -1))]))
    assert events.pulses is not None and len(events.pulses.counts) == 2

    pos, b0, b1 = column('cpu', b0=10.0)
    voxels = point_voxels(pos.requires_grad_(), b0, b1, t1=1.0, t2=0.1)
    a, b = pulse_rotations(events, voxels)
    torch.testing.assert_close(a[0], a[1].flip(0))
    torch.testing.assert_close(b[0], b[1].flip(0))

    center = len(pos) // 2
    forward, reverse = b[:, center].real
    dz = torch.autograd.grad(forward, pos, retain_graph=True)[0][center, 0]
    dz_reverse = torch.autograd.grad(reverse, pos)[0][center, 0]
    assert dz.abs() > 0
    torch.testing.assert_close(dz, -dz_reverse)


def pulseq_conventions() -> Sequence:
    """Two slice-selective pulses of asymmetric complex shape, with RF and ADC frequency and phase offsets."""
    time = (torch.arange(1000, dtype=torch.float64) + 0.5) * 1e-6
    shape = torch.sinc((time - 4e-4) / 2.5e-4) * torch.exp(2j * math.pi * (900.0 * time + 4e5 * time**2))
    gz = make_trapezoid('z', amplitude=4e5, flat_time=1e-3, rise_time=1e-4, system=SYSTEM)
    rewinder = make_trapezoid('z', area=-0.6 * float(gz.area), duration=5e-4, system=SYSTEM)
    blocks = []
    for flip, frequency, phase in ((50.0, 1300.0, 0.7), (110.0, -700.0, -1.9)):
        rf = make_arbitrary_rf(
            shape, math.radians(flip), delay=1e-4, dwell=1e-6, freq_offset=frequency, phase_offset=phase, system=SYSTEM
        )
        modulation = torch.linspace(0.0, 0.5, 6, dtype=torch.float64)
        adc = make_adc(
            6, dwell=2e-5, delay=3e-5, freq_offset=frequency - 150.0, phase_offset=0.4 - phase, system=SYSTEM
        )
        adc = replace(adc, phase_modulation=modulation)
        blocks += [Block.from_events(rf, gz), Block.from_events(rewinder), Block.from_events(adc, min_duration=2e-4)]
    return Sequence(blocks)


def test_rf_and_adc_follow_pulseq() -> None:
    """Against a reference that reads the events as Pulseq defines them: the signal is -i times its conjugate."""
    pos, b0, b1 = column('cpu')
    pos, b0, b1 = pos.double(), 20 * b0.double(), b1.to(torch.complex128)
    reference = bloch.simulate_pulseq(pulseq_conventions(), pos, b0, b1)
    voxels = point_voxels(pos, b0, b1.conj(), math.inf, math.inf)  # the engine's sense of rotation
    assert relative_error(simulate(pulseq_conventions(), voxels, math.inf, math.inf), -1j * reference.conj()) < 1e-9


def test_a_phase_ramp_of_the_shape_is_a_frequency_offset() -> None:
    time = (torch.arange(500, dtype=torch.float64) + 0.5) * 1e-6
    envelope = torch.hann_window(500, periodic=False, dtype=torch.float64).to(torch.complex128)
    flip = 2 * math.pi * float(envelope.sum()) * 1e-6
    ramp = replace(
        make_arbitrary_rf(envelope, flip, dwell=1e-6, system=SYSTEM),
        signal=envelope * torch.exp(2j * math.pi * 3000.0 * time),
    )
    offset = make_arbitrary_rf(envelope, flip, dwell=1e-6, freq_offset=3000.0, system=SYSTEM)
    _, b0, b1 = column('cpu')
    voxels = point_voxels(
        torch.zeros(len(b0), 3, dtype=torch.float64), 150 * b0.double(), b1.to(torch.complex128), 1, 1
    )
    rotations = [pulse_rotations(lower(Sequence([Block.from_events(rf)])), voxels) for rf in (ramp, offset)]
    for a, b in zip(*rotations, strict=True):
        torch.testing.assert_close(a, b, rtol=0, atol=1e-9)


def test_shared_trainable_rf_via_add_block_matches_finite_differences() -> None:
    """Phase-cycled pulses share one trainable waveform and contribute to its derivative."""
    rf, gz, _ = make_sinc_pulse(
        math.radians(20), duration=4e-4, slice_thickness=SLICE, return_gz=True, system=SYSTEM, use='excitation'
    )
    pos, b0, b1 = column('cpu')
    voxels = point_voxels(pos[4:7].double(), b0[4:7].double(), b1[4:7].to(torch.complex128), 1.0, 0.1)

    def pulse_train(scale: torch.Tensor) -> EventSequence:
        signal = rf.signal * scale
        seq = Sequence()
        for phase in (0.0, 0.9, -1.4):
            seq.add_block(rf.replace(signal=signal, phase_offset=phase), gz)
        return lower(seq)

    def loss(scale: torch.Tensor) -> torch.Tensor:
        a, b = pulse_rotations(pulse_train(scale), voxels)
        return (a.real + 0.3 * b.imag).square().sum()

    one = torch.tensor(1.0, dtype=torch.float64)
    shapes = pulse_train(one.clone().requires_grad_()).pulses
    assert shapes is not None and len(shapes.counts) == 1

    eps = 1e-6
    fd = (loss(one + eps) - loss(one - eps)) / (2 * eps)
    grad = torch.func.grad(loss)
    _, tangent = torch.func.jvp(loss, (one,), (one,))
    with torch.autograd.forward_ad.dual_level():
        dual = torch.autograd.forward_ad.make_dual(one, one)
        forward = torch.autograd.forward_ad.unpack_dual(loss(dual)).tangent
    for derivative in (grad(one), tangent, forward):
        torch.testing.assert_close(derivative, fd, rtol=1e-5, atol=1e-7)

    _, second = torch.func.jvp(grad, (one,), (one,))
    torch.testing.assert_close(second, torch.func.grad(grad)(one), rtol=1e-5, atol=1e-7)


def test_equal_primals_with_different_jvp_tangents_stay_distinct() -> None:
    """Under forward mode (`jvp`), equal primals with distinct tangents are never merged."""
    rf0 = make_block_pulse(math.radians(40), duration=1e-4, system=SYSTEM, use='excitation')
    pos, b0, b1 = column('cpu')
    voxels = point_voxels(pos[5:7].double(), b0[5:7].double(), b1[5:7].to(torch.complex128), 1.0, 0.1)

    def run(scales: torch.Tensor) -> torch.Tensor:
        seq = Sequence()
        for s in scales.unbind():
            seq.add_block(rf0.replace(signal=rf0.signal * s))
        a, b = pulse_rotations(lower(seq), voxels)
        weights = torch.tensor([[1.0], [3.0]], dtype=torch.float64)
        return ((a.real + b.imag) * weights).sum()

    primals = torch.ones(2, dtype=torch.float64)
    tangents = torch.tensor([1.0, -2.0], dtype=torch.float64)
    _, jvp_out = torch.func.jvp(run, (primals,), (tangents,))
    eps = 1e-6
    fd = (run(primals + eps * tangents) - run(primals - eps * tangents)) / (2 * eps)
    torch.testing.assert_close(jvp_out, fd, rtol=1e-5, atol=1e-7)


def test_vmap_over_rf_amplitude() -> None:
    """`vmap` over a sequence parameter works without host reads on batched tensors."""
    rf0 = make_block_pulse(math.radians(30), duration=1e-4, system=SYSTEM, use='excitation')
    pos, b0, b1 = column('cpu')
    voxels = point_voxels(pos[5:7].double(), b0[5:7].double(), b1[5:7].to(torch.complex128), 1.0, 0.1)

    def run(scale: torch.Tensor) -> torch.Tensor:
        seq = Sequence([Block(rf=rf0.replace(signal=rf0.signal * scale))])
        a, b = pulse_rotations(lower(seq), voxels)
        return (a.abs() + b.abs()).sum()

    scales = torch.tensor([0.5, 1.0, 1.5], dtype=torch.float64)
    batched = torch.func.vmap(run)(scales)
    expected = torch.stack([run(s) for s in scales])
    torch.testing.assert_close(batched, expected)


def test_split_repeated_pulses_deduplicate_segments_and_match_bloch() -> None:
    """Split pulses differing only in phase share their stored segment shapes and match Bloch."""
    rf, gz, gzr = make_sinc_pulse(
        math.radians(45),
        duration=1e-3,
        slice_thickness=SLICE,
        time_bw_product=4,
        return_gz=True,
        system=SYSTEM,
        use='excitation',
    )
    adc = make_adc(4, dwell=1e-5, system=SYSTEM)
    seq = Sequence(
        [
            Block(rf=rf.replace(phase_offset=0.2), gz=gz),
            Block(gz=gzr),
            Block(adc=adc),
            Block(rf=rf.replace(phase_offset=-1.1), gz=gz),
            Block(gz=gzr),
            Block(adc=adc),
        ]
    )
    events = lower(seq, max_segment=2.5e-4)
    assert events.pulses is not None
    assert len(events.pulses.counts) == 4 and len(events.pulses) == 8
    pos, b0, b1 = column('cpu')
    voxels = point_voxels(pos.double(), b0.double(), b1.to(torch.complex128), math.inf, math.inf)
    reference = bloch.simulate(seq, pos.cpu(), b0.cpu(), b1.cpu(), math.inf, math.inf)
    assert relative_error(simulate(seq, voxels, math.inf, math.inf, max_segment=2.5e-4), reference) < 1e-10
