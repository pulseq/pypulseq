"""Tests for lowering block sequences to event sequences."""

import math
from dataclasses import replace

import pytest
import torch
from mr2.data import Rotation

from mr1.pdg import PulseShapes, lower
from mr1.seq import ADC, RF, ArbitraryGradient, Block, Label, Sequence, TrapezoidGradient
from tests.helper import excitation, pulse


def test_events_split_at_pulse_centers_and_adc_samples() -> None:
    rf = pulse(math.pi / 2, 2e-4, use='excitation')
    slice_selection = TrapezoidGradient(amplitude=1e4, rise_time=0.0, flat_time=2e-4, fall_time=0.0, channel='z')
    seq = Sequence(
        [
            Block.from_events(min_duration=1.0),  # before the first pulse: dropped
            Block.from_events(rf, slice_selection),
            Block.from_events(ADC(num_samples=2, dwell=1e-4), Label('LIN', 3)),
            Block.from_events(pulse(math.pi, 2e-4)),
        ]
    )
    events = lower(seq)
    assert events.event_counts == (3, 1)
    expected = torch.tensor([1e-4 + 1e-4 / 2, 1e-4, 1e-4 / 2 + 1e-4, 1e-4], dtype=torch.float64)
    torch.testing.assert_close(events.event_time, expected)
    assert events.adc.tolist() == [True, True, False, False]
    torch.testing.assert_close(
        events.gradm[0, 0], torch.tensor(1e4 * 1e-4, dtype=torch.float64)
    )  # half the slice gradient
    assert events.acquisitions == (2,)
    assert events.labels['k1'].tolist() == [3]
    assert events.roles == ('excitation', 'refocusing')  # use 'undefined': by the angle


def test_pulse_at_the_sequence_end_starts_the_last_repetition() -> None:
    end_pulse = RF(signal=1.0 * torch.ones(2, dtype=torch.complex128), center=1e-3, time=[0.0, 1e-3])
    blocks = [
        Block.from_events(pulse(0.1, 1e-3)),
        *(Block.from_events(min_duration=1e-3) for _ in range(8)),
        Block.from_events(end_pulse),
    ]
    events = lower(Sequence(blocks))
    assert events.event_counts == (1, 1)  # rounding must not move the last pulse after the end
    torch.testing.assert_close(float(events.event_time[-1]), 0.0, atol=1e-12, rtol=0)
    # The pulse duration (100 raster steps of 1 µs) rounds below its center of 100 µs.
    delay = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
    single = RF(signal=1.0 * torch.ones(2, dtype=torch.complex128), center=1e-4, time=[0.0, 1e-4])
    single.delay = delay
    events = lower(Sequence([Block.from_events(single)]))
    assert events.event_counts == (1,)
    torch.testing.assert_close(float(events.event_time[0].detach()), 0.0, atol=1e-12, rtol=0)
    (derivative,) = torch.autograd.grad(events.event_time[0], delay)  # pulse and end move together
    torch.testing.assert_close(float(derivative), 0.0)


def test_adc_phase_includes_offsets_frequency_and_modulation() -> None:
    modulation = torch.tensor([0.0, 0.1, 0.2], dtype=torch.float64)
    adc = ADC(num_samples=3, dwell=1e-4, delay=1e-4, freq_offset=200.0, phase_offset=0.3, phase_modulation=modulation)
    events = lower(Sequence([excitation(), Block.from_events(adc)]))
    time = (torch.arange(3, dtype=torch.float64) + 0.5) * 1e-4  # from the start of the ADC, after its delay
    expected = math.pi / 2 + 0.3 + modulation + 2 * math.pi * 200.0 * time  # conjugate of Pulseq's demodulation
    torch.testing.assert_close(events.adc_phase[events.adc].double(), expected, rtol=0, atol=1e-6)


def test_rf_phase_includes_the_carrier_at_the_pulse_center() -> None:
    rf = pulse(0.1, 1e-3, phase_offset=0.2)
    rf.freq_offset = 500.0  # Pulseq: at the center (0.5 ms) 0.2 + 2π · 500 Hz · 0.5 ms; the engine conjugates
    torch.testing.assert_close(float(rf.carrier()[1]), 0.2 + math.pi / 2, atol=1e-9, rtol=0)
    torch.testing.assert_close(
        float(lower(Sequence([Block.from_events(rf)])).phase[0]), -0.2 - math.pi / 2, atol=1e-6, rtol=0
    )


def test_ppm_offsets_need_the_larmor_frequency() -> None:
    rf = pulse(0.1, 1e-3)
    rf.freq_ppm = 1.0
    with pytest.warns(UserWarning, match='ppm') as record:
        lower(Sequence([Block.from_events(rf)]))
    assert record[0].filename == __file__  # attributed to the caller
    events = lower(Sequence([Block.from_events(rf)], larmor_frequency=1e6))  # 1 ppm of 1 MHz = 1 Hz
    torch.testing.assert_close(float(events.phase[0]), -2 * math.pi * 1.0 * 0.5e-3, atol=1e-6, rtol=0)


def test_gradient_moments_integrate_waveforms() -> None:
    extended = ArbitraryGradient(
        waveform=[0.0, 2e4, 2e4, 0.0], first=0.0, last=0.0, time=[0, 1e-4, 3e-4, 4e-4], channel='y'
    )
    seq = Sequence([Block.from_events(pulse(1.0, 1e-5)), Block.from_events(extended, ADC(num_samples=4, dwell=1e-4))])
    torch.testing.assert_close(float(lower(seq).gradm[:, 1].sum()), 2e4 * 3e-4, rtol=1e-5, atol=1e-6)


@pytest.mark.parametrize('flat', [5.8333333333333326e-05, 2.033333333333333e-04])
def test_rounding_at_block_boundaries_is_not_an_overlap(flat: float) -> None:
    seq = Sequence(
        [
            Block.from_events(pulse(0.3, 1e-4)),
            Block.from_events(TrapezoidGradient(1e3, rise_time=0.0, flat_time=flat, fall_time=0.0, channel='x')),
            Block.from_events(TrapezoidGradient(1e3, rise_time=0.0, flat_time=1e-4, fall_time=1e-5, channel='x')),
        ]
    )
    total = 1e3 * (flat + 1e-4 + 0.5e-5)
    torch.testing.assert_close(float(lower(seq).gradm[:, 2].sum()), total, rtol=1e-6, atol=1e-9)


def test_adc_at_or_before_the_first_pulse_is_dropped_with_a_warning() -> None:
    seq = Sequence(
        [
            Block.from_events(ADC(num_samples=4, dwell=1e-5)),
            excitation(),
            Block.from_events(ADC(num_samples=2, dwell=1e-5)),
        ]
    )
    with pytest.warns(UserWarning, match='dropped'):
        events = lower(seq)
    assert events.acquisitions == (2,)


def test_lowering_is_differentiable() -> None:
    amplitude = torch.tensor(1e4, requires_grad=True)
    duration = torch.tensor(1e-3, dtype=torch.float64, requires_grad=True)
    rise = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
    gradient = TrapezoidGradient(amplitude, rise_time=rise, flat_time=5e-4, fall_time=1e-4, channel='x')
    seq = Sequence([Block.from_events(pulse(1.0, 1e-4)), Block.from_events(gradient, min_duration=duration)])
    events = lower(seq)
    (events.gradm[:, 2].sum() + events.event_time.sum()).backward()
    torch.testing.assert_close(float(amplitude.grad), 5.5e-4)
    torch.testing.assert_close(float(duration.grad), 1.0)
    torch.testing.assert_close(float(rise.grad), 1e4 / 2)  # a zero-duration ramp keeps its derivative
    time = torch.tensor([0.0, 1e-4], dtype=torch.float64, requires_grad=True)
    rf = RF(signal=1000.0 * torch.ones(2, dtype=torch.complex128), center=5e-5, time=time)
    lower(Sequence([Block.from_events(rf)])).angle.sum().backward()
    assert time.grad is not None


def test_corner_ties_keep_time_derivatives() -> None:
    delay = torch.tensor(0.25, dtype=torch.float64, requires_grad=True)  # the sample lands exactly on the ramp top
    ramp = TrapezoidGradient(1024.0, rise_time=0.25, flat_time=1.0, fall_time=0.25, channel='x')
    adc = ADC(num_samples=1, dwell=0.5, delay=delay - 0.25)
    seq = Sequence([Block.from_events(pulse(0.1, 1e-3)), Block.from_events(ramp, adc)])
    events = lower(seq)
    (derivative,) = torch.autograd.grad(events.gradm[events.adc, 2].sum(), delay)
    torch.testing.assert_close(float(derivative), 1024.0)


def test_invalid_sequences_are_rejected() -> None:
    with pytest.raises(ValueError):
        lower(Sequence())
    with pytest.raises(ValueError):
        lower(Sequence([Block(adc=ADC(num_samples=2, dwell=1e-5))]))
    with pytest.raises(ValueError):
        lower(Sequence([Block(rf=pulse(1.0, 1e-3), min_duration=float('nan'))]))


def test_rotation_gradient_is_nonzero_at_identity() -> None:
    rot = Rotation.from_euler('z', torch.tensor(0.0, dtype=torch.float64, requires_grad=True))
    gx = TrapezoidGradient(amplitude=1000.0, rise_time=0.0, flat_time=1e-3, fall_time=0.0, channel='x')
    events = lower(Sequence([Block.from_events(pulse(math.pi / 2, 1e-4)), Block.from_events(gx, rot)]))
    (grad,) = torch.autograd.grad(events.gradm[:, 1].sum(), rot._quaternions)
    # Rotation about z (axis 0 in zyx) rotates gx into gy: d(gradm_y)/d(q_z) = -2 * 1.0 = -2.0 at identity.
    torch.testing.assert_close(float(grad[0, 0]), -2.0)


def test_split_pulse_keeps_its_role_on_the_segment_of_its_center() -> None:
    end_rf = RF(signal=torch.ones(10, dtype=torch.complex128) * 1000.0, center=1e-4, dwell=1e-5, use='excitation')
    assert lower(Sequence([Block(rf=end_rf)]), max_segment=5e-5).roles == ('none', 'excitation')


def test_max_segment_below_the_raster_makes_no_empty_segments() -> None:
    rf = RF(signal=torch.ones(2, dtype=torch.complex128) * 1000.0, center=1e-5, dwell=1e-5)
    events = lower(Sequence([Block(rf=rf)]), max_segment=2e-6)
    assert events.pulses is not None and events.pulses.counts == (1, 1)


@pytest.mark.parametrize(
    ('signal', 'time'),
    [
        ([1000.0], [0.0]),  # one sample uses the dwell
        ([1000.0, 1000.0], [0.0, 4e-7]),  # shorter than half a raster step
        ([1000.0, 1000.0], [0.0, 2.4e-6]),  # ends off the raster: a partial last cell
        ([0.0, 3000.0, 1000.0, 0.0], [0.0, 0.3e-6, 0.4e-6, 3e-6]),  # uneven samples within the cells
    ],
)
def test_explicit_time_rf_rotation_is_its_flip_angle(signal: list[float], time: list[float]) -> None:
    rf = RF(signal=torch.tensor(signal, dtype=torch.complex128), center=time[-1] / 2, time=time, dwell=1e-6)
    events = lower(Sequence([Block.from_events(rf)]))
    assert events.pulses is not None
    torch.testing.assert_close(events.pulses.rotation.abs().sum(), rf.flip_angle.to(torch.float64))
    torch.testing.assert_close(events.angle[0], rf.flip_angle.to(torch.float64))


def test_rf_dwell_and_explicit_times_are_differentiable() -> None:
    """The cells follow the dwell and the explicit sample times, so both get derivatives."""
    dwell = torch.tensor(1e-5, dtype=torch.float64, requires_grad=True)
    uniform = RF(signal=torch.ones(10, dtype=torch.complex128) * 1000.0, center=5e-5, dwell=dwell, use='excitation')
    events = lower(Sequence([Block(rf=uniform)]))
    assert events.pulses is not None
    (d_angle,) = torch.autograd.grad(events.angle[0], dwell)
    torch.testing.assert_close(float(d_angle), 2 * math.pi * 1000.0 * 10)  # angle = 2π · amplitude · n · dwell
    end = torch.tensor(4e-5, dtype=torch.float64, requires_grad=True)
    time = torch.stack((torch.zeros((), dtype=torch.float64), end))
    explicit = RF(signal=torch.ones(2, dtype=torch.complex128) * 1000.0, center=2e-5, time=time, dwell=1e-5)
    events = lower(Sequence([Block(rf=explicit)]))
    assert events.pulses is not None and len(events.pulses.rotation) == 4  # cells of about one dwell
    d_angle, d_length = (
        float(torch.autograd.grad(value, end, retain_graph=True)[0])
        for value in (events.pulses.rotation.abs().sum(), events.pulses.steps[:, 3].sum())
    )
    torch.testing.assert_close(d_angle, 2 * math.pi * 1000.0)
    torch.testing.assert_close(d_length, 1.0)  # the cells stretch with the last sample time


def test_phase_spoiled_and_add_block_pulses_share_one_stored_shape() -> None:
    rf = pulse(0.2, 2e-4, use='excitation')
    gz = TrapezoidGradient(amplitude=1e4, rise_time=1e-5, flat_time=2e-4, fall_time=1e-5, channel='z')
    seq = Sequence([Block(rf=rf, gz=gz)])
    seq.add_block(rf.replace(phase_offset=math.pi / 2), gz)
    shapes = lower(seq).pulses
    assert shapes is not None and len(shapes.counts) == 1
    assert shapes.index == (0, 0)
    torch.testing.assert_close(shapes.repetition_rotation(1), -1j * shapes.repetition_rotation(0))
    torch.testing.assert_close(shapes.halves[1], shapes.halves[0])


def test_negative_rf_delay_is_not_merged_across_blocks() -> None:
    rf_in = RF(signal=torch.ones(4, dtype=torch.complex128) * 1000.0, center=2e-5, dwell=1e-5, use='excitation')
    rf_neg = rf_in.replace(delay=-2e-5)
    gx = TrapezoidGradient(amplitude=5e3, rise_time=0.0, flat_time=1e-4, fall_time=0.0, channel='x')
    seq = Sequence([Block(rf=rf_in), Block(gx=gx), Block(rf=rf_neg)])
    events = lower(seq)
    assert events.pulses is not None
    assert len(events.pulses.counts) == 2
    # Second pulse overlaps gx for its first two 10 us cells: moment is nonzero, unlike the first pulse.
    c0 = events.pulses.counts[0]
    assert float(events.pulses.steps[:c0, :3].abs().max()) == 0.0
    torch.testing.assert_close(events.pulses.steps[c0:, 2], torch.tensor([0.05, 0.05, 0.0, 0.0], dtype=torch.float64))


def test_pulse_shapes_validation_and_defaults() -> None:
    flat = PulseShapes(torch.ones(2, dtype=torch.complex128), torch.zeros(2, 4), (1, 1), torch.zeros(2, 2, 4))
    assert flat.index == (0, 1) and len(flat) == 2 and flat.phase is None
    with pytest.raises(ValueError):
        replace(flat, index=(0, 2))
    with pytest.raises(ValueError):
        replace(flat, phase=torch.zeros(1))


def test_pulseq_14_shares_identical_arbitrary_gradients() -> None:
    from mr1.seq.pulseq import parse

    text = """[VERSION]
major 1
minor 4
revision 1

[DEFINITIONS]
AdcRasterTime 1e-07
BlockDurationRaster 1e-05
GradientRasterTime 1e-05
RadiofrequencyRasterTime 1e-06

[BLOCKS]
1 2 0 0 0 1 0 0
2 2 0 0 0 1 0 0
3 2 0 0 0 2 0 0
4 2 0 0 0 1 0 0

[GRADIENTS]
1 1000 1 0 0
2 2000 1 0 0

[SHAPES]
shape_id 1
num_samples 2
0.5
1.0
"""
    seq = parse(text)
    # Block 0 has first=0; block 1 follows block 0 (last=1250); block 3 follows block 2 (last=2500).
    assert seq[0].gz is not seq[1].gz and seq[1].gz is not seq[3].gz
    # Two blocks with the same inherited `first` share the resolved gradient object.
    text_repeated = text.replace('3 2 0 0 0 2 0 0', '3 2 0 0 0 0 0 0')
    seq_rep = parse(text_repeated)
    assert seq_rep[0].gz is seq_rep[3].gz and seq_rep[0].gz is not seq_rep[1].gz


def test_trainable_rf_delay_at_block_boundary_keeps_neighbor_gradient_derivative() -> None:
    """A trainable RF delay ending on a fixed block boundary keeps the right-sided derivative of the next gradient."""
    from mr1.seq.timing import Timing

    delay = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
    rf = RF(
        signal=torch.ones(2, dtype=torch.complex128) * 100.0,
        center=1e-4,
        dwell=1e-4,
        delay=delay,
        use='excitation',
    )
    gx = TrapezoidGradient(amplitude=5000.0, rise_time=0.0, flat_time=2e-4, fall_time=0.0, channel='x')
    seq = Sequence([Block(rf=rf, min_duration=2e-4), Block(gx=gx)])
    events = lower(seq)
    assert events.pulses is not None
    (grad_lowered,) = torch.autograd.grad(events.pulses.steps[:, 2].sum(), delay)
    timing = Timing(seq)
    edges = timing.start[0] + delay + torch.arange(3, dtype=torch.float64) * 1e-4
    (grad_direct,) = torch.autograd.grad(timing.moments(edges).diff(dim=0)[:, 2].sum(), delay)
    torch.testing.assert_close(grad_lowered, grad_direct)
    torch.testing.assert_close(grad_lowered, torch.tensor(5000.0, dtype=torch.float64))


def test_improper_rotation_stays_distinct_from_proper_rotation() -> None:
    """Opposite proper/improper rotations produce distinct shapes, while equivalent ±q rotations share one."""
    rf = pulse(0.2, 2e-4, use='excitation')
    gz = TrapezoidGradient(amplitude=1e4, rise_time=1e-5, flat_time=2e-4, fall_time=1e-5, channel='z')
    eye = Rotation.from_matrix(torch.eye(3, dtype=torch.float64))
    neg_eye = Rotation.from_matrix(-torch.eye(3, dtype=torch.float64))
    q_pos = Rotation.from_quat(torch.tensor([0.0, 0.0, 0.0, 1.0], dtype=torch.float64))
    q_neg = Rotation.from_quat(torch.tensor([0.0, 0.0, 0.0, -1.0], dtype=torch.float64))

    events = lower(Sequence([Block(rf=rf, gz=gz, rotation=eye), Block(rf=rf, gz=gz, rotation=neg_eye)]))
    assert events.pulses is not None and len(events.pulses.counts) == 2
    c0 = events.pulses.counts[0]
    torch.testing.assert_close(events.pulses.steps[:c0, :3], -events.pulses.steps[c0:, :3])

    same = lower(Sequence([Block(rf=rf, gz=gz, rotation=q_pos), Block(rf=rf, gz=gz, rotation=q_neg)]))
    assert same.pulses is not None and len(same.pulses.counts) == 1


def test_explicit_rf_repeated_sample_time_keeps_integral_derivative() -> None:
    """Zero-width explicit RF intervals keep their timing derivative in the instantaneous flip angle."""
    t_mid = torch.tensor(1e-3, dtype=torch.float64, requires_grad=True)
    time = torch.stack(
        [
            torch.tensor(0.0, dtype=torch.float64),
            t_mid,
            torch.tensor(1e-3, dtype=torch.float64),
            torch.tensor(2e-3, dtype=torch.float64),
        ]
    )
    signal = torch.tensor([100.0, 300.0, 500.0, 200.0], dtype=torch.complex128)
    rf = RF(signal=signal, center=1e-3, time=time, dwell=5e-4, use='excitation')
    events = lower(Sequence([Block(rf=rf)]))
    (grad_lowered,) = torch.autograd.grad(events.angle[0], t_mid)
    (grad_flip,) = torch.autograd.grad(rf.flip_angle, t_mid)
    torch.testing.assert_close(grad_lowered, grad_flip)


def test_mixed_split_and_unsplit_pulses_preserve_roles_and_phases() -> None:
    """Sequences mixing unsplit and split pulses keep exact roles (including last-edge tie) and phases."""
    short = pulse(0.2, 2e-4, use='excitation').replace(phase_offset=0.4)
    long = pulse(0.5, 8e-4, use='refocusing').replace(center=8e-4, phase_offset=-0.7)
    gz = TrapezoidGradient(amplitude=5e3, rise_time=0.0, flat_time=8e-4, fall_time=0.0, channel='z')
    events = lower(Sequence([Block(rf=short), Block(rf=long, gz=gz)]), max_segment=4e-4)
    assert events.pulses is not None
    assert len(events) == 3  # 1 unsplit + 2 split segments
    assert events.roles == ('excitation', 'none', 'refocusing')
    single_short = lower(Sequence([Block(rf=short)]), max_segment=4e-4)
    single_long = lower(Sequence([Block(rf=long, gz=gz)]), max_segment=4e-4)
    torch.testing.assert_close(events.angle[:1], single_short.angle)
    torch.testing.assert_close(events.phase[:1], single_short.phase)
    torch.testing.assert_close(events.angle[1:], single_long.angle)
    torch.testing.assert_close(events.phase[1:], single_long.phase)
