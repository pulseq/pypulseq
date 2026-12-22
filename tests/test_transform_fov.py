"""Tests for the TransformFOV class, ported from tests/testTransformFOV.m of the MATLAB Pulseq toolbox."""

from copy import copy

import numpy as np
import pypulseq as pp
import pytest
from scipy.integrate import quad
from scipy.spatial.transform import Rotation

# Generous limits so that scaled gradients still fit within the hardware constraints
# (scaling changes both amplitude and slew rate)
system = pp.Opts(max_grad=200, grad_unit='mT/m', max_slew=200, slew_unit='T/m/s')


def by_channel(events):
    grads = {'x': None, 'y': None, 'z': None}
    for e in events:
        if getattr(e, 'type', None) in ('trap', 'grad'):
            grads[e.channel] = e
    return grads['x'], grads['y'], grads['z']


def by_type(events, event_type):
    return next((e for e in events if getattr(e, 'type', None) == event_type), None)


def label_signatures(events):
    return sorted(
        f'{e.type}:{e.label}:{e.value}' for e in events if getattr(e, 'type', None) in ('labelset', 'labelinc')
    )


def trapezoidal_integral(y, x):
    return np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x))


def grad_area(g):
    if g is None:
        return 0
    if g.type == 'trap':
        return g.area
    return trapezoidal_integral(g.waveform, g.tt)


def rz(angle):
    return np.array([[np.cos(angle), -np.sin(angle), 0], [np.sin(angle), np.cos(angle), 0], [0, 0, 1]])


def ry(angle):
    return np.array([[np.cos(angle), 0, np.sin(angle)], [0, 1, 0], [-np.sin(angle), 0, np.cos(angle)]])


def rx(angle):
    return np.array([[1, 0, 0], [0, np.cos(angle), -np.sin(angle)], [0, np.sin(angle), np.cos(angle)]])


def trap(channel, area, duration=2e-3, derate=False):
    max_slew = system.max_slew / np.sqrt(3) if derate else None
    return pp.make_trapezoid(channel, area=area, duration=duration, system=system, max_slew=max_slew)


def sinc_on_flat_top(gx):
    return pp.make_sinc_pulse(
        flip_angle=np.pi / 6,
        duration=1e-3,
        slice_thickness=5e-3,
        delay=gx.rise_time,
        system=system,
        use='excitation',
    )


def area_vector(events):
    return np.array([grad_area(g) for g in by_channel(events)])


def waveform_areas(seq):
    waveforms = seq.waveforms_and_times()[0]
    return np.array([trapezoidal_integral(w[1], w[0]) if w.size > 0 else 0 for w in waveforms])


# Constructor


def test_constructor_no_args():
    with pytest.raises(ValueError, match='At least one'):
        pp.TransformFOV()


def test_constructor_rotation():
    r = rz(np.pi / 4)
    fov = pp.TransformFOV(rotation=r)
    np.testing.assert_allclose(fov.rotation, r, atol=1e-14)
    assert fov.translation is None
    assert fov.scale is None


def test_constructor_translation():
    t = [0.01, 0.02, 0.03]
    fov = pp.TransformFOV(translation=t)
    np.testing.assert_allclose(fov.translation, t, atol=1e-14)
    assert fov.rotation is None


def test_constructor_scale():
    s = [2, 0.5, 1]
    fov = pp.TransformFOV(scale=s)
    np.testing.assert_allclose(fov.scale, s, atol=1e-14)


@pytest.mark.parametrize('kwargs', [{'rotation': np.eye(3)}, {'translation': [1, 1, 1]}])
def test_constructor_transform_combined_error(kwargs):
    with pytest.raises(ValueError, match='transform'):
        pp.TransformFOV(transform=np.eye(4), **kwargs)


@pytest.mark.parametrize(
    'kwargs', [{'rotation': np.eye(2)}, {'translation': [1, 1]}, {'scale': [1, 1, 1, 1]}, {'transform': np.eye(3)}]
)
def test_constructor_invalid_shape(kwargs):
    with pytest.raises(ValueError):
        pp.TransformFOV(**kwargs)


# Scale


def test_scale_trap_x2():
    gx = trap('x', 1000)
    gx2, _, _ = by_channel(pp.TransformFOV(scale=[0.5, 1, 1], system=system).apply_to_block(gx))
    assert gx2.area == pytest.approx(0.5 * gx.area, abs=1)
    assert gx2.amplitude == pytest.approx(0.5 * gx.amplitude, abs=1e-3)


def test_scale_selective_channel():
    gx, gy, gz = trap('x', 1000), trap('y', 2000), trap('z', 3000)
    gx2, gy2, gz2 = by_channel(pp.TransformFOV(scale=[1, 1, 0.5], system=system).apply_to_block(gx, gy, gz))
    assert gx2.area == pytest.approx(gx.area, abs=1)
    assert gy2.area == pytest.approx(gy.area, abs=1)
    assert gz2.area == pytest.approx(0.5 * gz.area, abs=1)


def test_scale_negate():
    gx = trap('x', 1000)
    gx2, _, _ = by_channel(pp.TransformFOV(scale=[-1, 1, 1], system=system).apply_to_block(gx))
    assert gx2.area == pytest.approx(-gx.area, abs=1)


# Rotation


def test_rotation_identity():
    out = pp.TransformFOV(rotation=np.eye(3), system=system).apply_to_block(trap('x', 1000), trap('y', 2000))
    gx2, gy2, _ = by_channel(out)
    assert grad_area(gx2) == pytest.approx(1000, abs=10)
    assert grad_area(gy2) == pytest.approx(2000, abs=10)


def test_rotation_90z_gx_to_gy():
    out = pp.TransformFOV(rotation=rz(np.pi / 2), system=system).apply_to_block(trap('x', 1000))
    gx2, gy2, _ = by_channel(out)
    assert grad_area(gx2) == pytest.approx(0, abs=15)
    assert abs(grad_area(gy2)) == pytest.approx(1000, abs=15)


def test_rotation_90x_gy_to_gz():
    out = pp.TransformFOV(rotation=rx(np.pi / 2), system=system).apply_to_block(trap('y', 2000))
    _, gy2, gz2 = by_channel(out)
    assert grad_area(gy2) == pytest.approx(0, abs=15)
    assert abs(grad_area(gz2)) == pytest.approx(2000, abs=15)


def test_rotation_45z_splits_area():
    out = pp.TransformFOV(rotation=rz(np.pi / 4), system=system).apply_to_block(trap('x', 1000))
    gx2, gy2, _ = by_channel(out)
    assert grad_area(gx2) == pytest.approx(1000 * np.cos(np.pi / 4), rel=0.02)
    assert grad_area(gy2) == pytest.approx(1000 * np.sin(np.pi / 4), rel=0.02)


def test_rotation_preserves_total_area():
    grads = [trap(c, a, derate=True) for c, a in zip('xyz', (1000, 2000, 1500), strict=True)]
    r = ry(np.deg2rad(20)) @ rz(np.deg2rad(30))
    out = pp.TransformFOV(rotation=r, system=system).apply_to_block(*grads)
    assert np.linalg.norm(area_vector(out)) == pytest.approx(np.linalg.norm([1000, 2000, 1500]), rel=0.02)


@pytest.mark.parametrize(
    ('r', 'area'),
    [
        (rx(np.deg2rad(53)) @ rz(np.deg2rad(37)), [1000, -500, 2000]),
        (rz(np.deg2rad(17)) @ ry(np.deg2rad(43)) @ rx(np.deg2rad(-29)), [1500, -800, 2200]),
    ],
)
def test_rotation_analytic_area_vector(r, area):
    duration = 2e-3 if area[0] == 1000 else 3e-3
    grads = [trap(c, a, duration=duration, derate=True) for c, a in zip('xyz', area, strict=True)]
    out = pp.TransformFOV(rotation=r, system=system).apply_to_block(*grads)
    np.testing.assert_allclose(area_vector(out), r @ area, rtol=0.03)


# Translation


def test_translation_rf_freq_offset():
    gx = pp.make_trapezoid('x', flat_area=5000, flat_time=1e-3, system=system)
    rf = sinc_on_flat_top(gx)
    out = pp.TransformFOV(translation=[0.01, 0, 0], system=system).apply_to_block(rf, gx)
    assert by_type(out, 'rf').freq_offset == pytest.approx(0.01 * gx.amplitude, rel=0.01)


def test_translation_adc_freq_offset():
    gx = pp.make_trapezoid('x', flat_area=5000, flat_time=2e-3, system=system)
    adc = pp.make_adc(64, duration=2e-3, delay=gx.rise_time, system=system)
    out = pp.TransformFOV(translation=[0.02, 0, 0], system=system).apply_to_block(adc, gx)
    assert by_type(out, 'adc').freq_offset == pytest.approx(0.02 * gx.amplitude, rel=0.01)


def test_translation_zero_no_change():
    gx = pp.make_trapezoid('x', flat_area=5000, flat_time=1e-3, system=system)
    rf = sinc_on_flat_top(gx)
    adc = pp.make_adc(32, duration=1e-3, delay=gx.rise_time, system=system)
    out = pp.TransformFOV(translation=[0, 0, 0], system=system).apply_to_block(rf, adc, gx)
    assert by_type(out, 'rf').freq_offset == pytest.approx(rf.freq_offset, abs=1e-6)
    assert by_type(out, 'adc').freq_offset == pytest.approx(adc.freq_offset, abs=1e-6)


def test_translation_rf_phase_follows_gradient_integral():
    # RF pulse played on a ramp: offsets plus the residual phase of the signal reproduce shift * k(t)
    ge = pp.make_extended_trapezoid('x', times=[0, 3e-4, 9e-4, 1.3e-3], amplitudes=[0, 4e5, 4e5, 0], system=system)
    n = 100
    t = (np.arange(1, n + 1) - 0.5) / n
    rf = pp.make_arbitrary_rf(np.sinc(8 * (t - 0.5)), np.pi / 6, dwell=10e-6, system=system)
    shift = 0.013
    rf2 = by_type(pp.TransformFOV(translation=[shift, 0, 0], system=system).apply_to_block(rf, ge), 'rf')

    def grad(x):
        return np.interp(x, ge.tt, ge.waveform)

    expected = np.array([shift * quad(grad, 0, rf.delay + tk, points=list(ge.tt))[0] for tk in rf.t])
    played = (rf2.phase_offset + 2 * np.pi * rf2.freq_offset * rf.t + np.angle(rf2.signal / rf.signal)) / (2 * np.pi)
    error = (played - expected + 0.5) % 1 - 0.5
    np.testing.assert_allclose(error, 0, atol=1e-9)


def test_translation_does_not_modify_inputs():
    gx = pp.make_trapezoid('x', flat_area=5000, flat_time=1e-3, system=system)
    rf = sinc_on_flat_top(gx)
    adc = pp.make_adc(32, duration=1e-3, delay=gx.rise_time, system=system)
    signal = rf.signal.copy()
    pp.TransformFOV(translation=[0.01, 0.02, 0], system=system).apply_to_block(rf, adc, gx)
    assert rf.freq_offset == 0 and rf.phase_offset == 0
    assert adc.freq_offset == 0 and adc.phase_offset == 0
    np.testing.assert_array_equal(rf.signal, signal)


def test_translation_gradient_only_block():
    gx = trap('x', 1000, duration=1e-3)
    gx2, _, _ = by_channel(pp.TransformFOV(translation=[0.01, 0, 0], system=system).apply_to_block(gx))
    assert grad_area(gx2) == pytest.approx(1000, abs=5)


def test_translation_rf_only_block():
    rf = pp.make_block_pulse(np.pi / 2, duration=1e-3, system=system, use='excitation')
    out = pp.TransformFOV(translation=[0.01, 0.02, 0.03], system=system).apply_to_block(rf)
    assert by_type(out, 'rf').freq_offset == pytest.approx(rf.freq_offset, abs=1e-6)


def test_translation_phase_accumulation():
    gx = pp.make_trapezoid('x', flat_area=1000, flat_time=1e-3, system=system)
    adc = pp.make_adc(16, duration=1e-3, delay=gx.rise_time, system=system)
    seq = pp.Sequence(system)
    for _ in range(3):
        seq.add_block(gx, adc)
    seq2 = pp.TransformFOV(translation=[0.01, 0, 0], system=system).apply_to_seq(seq)
    for block_index in range(1, 4):
        assert abs(seq2.get_block(block_index).adc.freq_offset) > 0


# Combined transforms


def test_combined_rotation_translation():
    gx = pp.make_trapezoid('x', flat_area=5000, flat_time=1e-3, system=system)
    rf = sinc_on_flat_top(gx)
    out = pp.TransformFOV(rotation=rz(np.pi / 2), translation=[0.01, 0, 0], system=system).apply_to_block(rf, gx)
    gx2, gy2, _ = by_channel(out)
    assert grad_area(gx2) == pytest.approx(0, abs=20)
    assert abs(grad_area(gy2)) == pytest.approx(abs(gx.area), abs=20)
    assert abs(by_type(out, 'rf').freq_offset) > 0


def test_combined_all_three():
    area = np.array([1000, 2000, -1500])
    grads = [trap(c, a) for c, a in zip('xyz', area, strict=True)]
    s = np.array([0.7, 0.5, 0.6])
    r = rx(np.deg2rad(20)) @ rz(np.deg2rad(30))
    fov = pp.TransformFOV(scale=s, rotation=r, translation=[0.005, 0.01, -0.003], system=system)
    # Order: scale, translation (phase offsets only), rotation
    np.testing.assert_allclose(area_vector(fov.apply_to_block(*grads)), r @ (s * area), rtol=0.03)


def test_double_rotation_sequential():
    gx = trap('x', 1000)
    r1, r2 = rz(np.pi / 6), rx(np.pi / 4)
    combined = pp.TransformFOV(rotation=r2 @ r1, system=system).apply_to_block(gx)
    out1 = pp.TransformFOV(rotation=r1, system=system).apply_to_block(gx)
    sequential = pp.TransformFOV(rotation=r2, system=system).apply_to_block(out1)
    np.testing.assert_allclose(area_vector(combined), area_vector(sequential), rtol=0.03)


# Rotation extension


def test_rotation_extension_produces_event():
    out = pp.TransformFOV(rotation=rz(np.pi / 4), use_rotation_extension=True, system=system).apply_to_block(
        trap('x', 1000)
    )
    rot = by_type(out, 'rot3D')
    assert rot is not None
    np.testing.assert_allclose(rot.rot_quaternion, [np.cos(np.pi / 8), 0, 0, np.sin(np.pi / 8)], atol=1e-12)


def test_rotation_extension_grads_not_rotated():
    out = pp.TransformFOV(rotation=rz(np.pi / 2), use_rotation_extension=True, system=system).apply_to_block(
        trap('x', 1000)
    )
    gx2, gy2, _ = by_channel(out)
    assert grad_area(gx2) == pytest.approx(1000, abs=15)
    assert grad_area(gy2) == pytest.approx(0, abs=15)


# Homogeneous 4x4 transform


def test_transform_4x4_identity():
    out = pp.TransformFOV(transform=np.eye(4), system=system).apply_to_block(trap('x', 1000), trap('y', 2000))
    gx2, gy2, _ = by_channel(out)
    assert grad_area(gx2) == pytest.approx(1000, abs=10)
    assert grad_area(gy2) == pytest.approx(2000, abs=10)


# apply_to_seq


def three_block_seq():
    seq = pp.Sequence(system)
    gx = trap('x', 1000)
    for _ in range(3):
        seq.add_block(gx)
    return seq, gx


def test_apply_to_seq_basic():
    seq, gx = three_block_seq()
    seq2 = pp.TransformFOV(rotation=rz(np.pi / 2), system=system).apply_to_seq(seq)
    assert len(seq2.block_durations) == 3
    for block_index in range(1, 4):
        block = seq2.get_block(block_index)
        assert grad_area(block.gx) == pytest.approx(0, abs=15)
        assert abs(grad_area(block.gy)) == pytest.approx(abs(gx.area), abs=15)


def test_apply_to_seq_block_range():
    seq, _ = three_block_seq()
    seq2 = pp.TransformFOV(rotation=rz(np.pi / 2), system=system).apply_to_seq(seq, block_range=[2, 3])
    assert len(seq2.block_durations) == 2


def test_apply_to_seq_copies_definitions():
    seq, _ = three_block_seq()
    seq.set_definition('Name', 'test')
    seq2 = pp.TransformFOV(rotation=rz(np.pi / 2), system=system).apply_to_seq(seq)
    assert seq2.get_definition('Name') == 'test'
    seq2.set_definition('Name', 'other')
    assert seq.get_definition('Name') == 'test'


# k-space / waveform verification


def test_kspace_rotation_analytic():
    seq = pp.Sequence(system)
    gx = trap('x', 5000)
    adc = pp.make_adc(64, duration=2e-3 - gx.rise_time - gx.fall_time, delay=gx.rise_time, system=system)
    seq.add_block(gx, adc)
    seq_rot = pp.TransformFOV(rotation=rz(np.pi / 2), system=system).apply_to_seq(seq)
    area_orig = waveform_areas(seq)
    area_rot = waveform_areas(seq_rot)
    assert area_rot[0] == pytest.approx(0, abs=50)
    assert abs(area_rot[1]) == pytest.approx(abs(area_orig[0]), rel=0.02)


def test_kspace_combined_transform_analytic():
    area = np.array([3000, -1000, 2000])
    seq = pp.Sequence(system)
    seq.add_block(*[trap(c, a, duration=3e-3, derate=True) for c, a in zip('xyz', area, strict=True)])
    s = np.array([0.5, 0.8, 0.7])
    r = ry(np.deg2rad(25)) @ rz(np.deg2rad(40))
    seq_t = pp.TransformFOV(scale=s, rotation=r, system=system).apply_to_seq(seq)
    np.testing.assert_allclose(waveform_areas(seq_t), r @ (s * area), rtol=0.03)


def test_kspace_180_rotation_inverts():
    seq = pp.Sequence(system)
    seq.add_block(trap('x', 4000))
    seq_inv = pp.TransformFOV(rotation=rz(np.pi), system=system).apply_to_seq(seq)
    assert waveform_areas(seq_inv)[0] == pytest.approx(-waveform_areas(seq)[0], rel=0.02)


# Labels


def test_labels_single_label_preserved():
    labels = [pp.make_label(label='REV', type='SET', value=1)]
    out = pp.TransformFOV(rotation=rz(np.pi / 2), system=system).apply_to_block(trap('x', 1000), *labels)
    assert label_signatures(out) == label_signatures(labels)


@pytest.mark.parametrize(
    'labels',
    [
        [pp.make_label(label='REV', type='SET', value=1), pp.make_label(label='SEG', type='SET', value=7)],
        [pp.make_label(label='REV', type='SET', value=1), pp.make_label(label='LIN', type='INC', value=-1)],
    ],
)
def test_labels_multiple_labels_preserved(labels):
    out = pp.TransformFOV(rotation=rz(np.pi / 2), system=system).apply_to_block(trap('x', 1000), *labels)
    assert label_signatures(out) == label_signatures(labels)


@pytest.mark.parametrize('packed', [False, True])
def test_labels_norot_takes_effect(packed):
    # NOROT switches the rotation off for the block that sets it, stays in effect in the next blocks and switches
    # the rotation back on when cleared. The labels are passed either as separate events or as one list.
    gx = trap('x', 1000)
    block_labels = [
        [pp.make_label(label='NOROT', type='SET', value=1), pp.make_label(label='SEG', type='SET', value=7)],
        [],
        [pp.make_label(label='NOROT', type='SET', value=0), pp.make_label(label='LIN', type='INC', value=1)],
        [],
    ]
    is_rotated = [False, False, True, True]
    fov = pp.TransformFOV(rotation=rz(np.pi / 2), system=system)
    for labels, rotated in zip(block_labels, is_rotated, strict=True):
        args = [labels] if packed and labels else labels
        gx2, gy2, _ = by_channel(fov.apply_to_block(gx, *args))
        if rotated:
            assert grad_area(gx2) == pytest.approx(0, abs=1)
            assert grad_area(gy2) == pytest.approx(gx.area, abs=1)
        else:
            assert grad_area(gx2) == pytest.approx(gx.area, abs=1)
            assert grad_area(gy2) == pytest.approx(0, abs=1)


def test_labels_nopos_disables_translation():
    gx = pp.make_trapezoid('x', flat_area=5000, flat_time=1e-3, system=system)
    rf = sinc_on_flat_top(gx)
    nopos = pp.make_label(label='NOPOS', type='SET', value=1)
    rf2 = by_type(pp.TransformFOV(translation=[0.01, 0, 0], system=system).apply_to_block(rf, gx, nopos), 'rf')
    assert rf2.freq_offset == 0
    assert rf2.phase_offset == 0


def test_translation_in_norot_block_uses_physical_gradients():
    # In a NOROT block the gradients are played unrotated, so the logical shift t acts as the physical shift R @ t
    gx = pp.make_trapezoid('x', flat_area=5000, flat_time=1e-3, system=system)
    rf = sinc_on_flat_top(gx)
    r = rz(np.pi / 2)
    t = np.array([0, 0.01, 0])
    norot = pp.make_label(label='NOROT', type='SET', value=1)
    out = pp.TransformFOV(rotation=r, translation=t, system=system).apply_to_block(rf, gx, norot)
    assert by_type(out, 'rf').freq_offset == pytest.approx((r @ t)[0] * gx.amplitude)
    gx2, gy2, _ = by_channel(out)
    assert gx2.amplitude == gx.amplitude
    assert gy2 is None


def test_translation_with_input_rotation_extension_rotates_gradients_first():
    gx = pp.make_trapezoid('x', flat_area=5000, flat_time=1e-3, system=system)
    rf = sinc_on_flat_top(gx)
    rot = pp.make_rotation(phi=np.pi / 2)
    out = pp.TransformFOV(translation=[0, 0.01, 0], system=system).apply_to_block(rf, gx, rot)
    assert by_type(out, 'rf').freq_offset == pytest.approx(0.01 * gx.amplitude)
    assert by_type(out, 'rot3D') is None
    gx2, gy2, _ = by_channel(out)
    assert gx2 is None
    assert gy2.amplitude == pytest.approx(gx.amplitude)


# Reference values of the MATLAB implementation (Pulseq master, run in GNU Octave)


def test_matches_matlab_reference():
    n = 100
    t = (np.arange(1, n + 1) - 0.5) / n
    rf = pp.make_arbitrary_rf(
        np.sinc(8 * (t - 0.5)) * np.hamming(n) * 1000, np.pi / 6, system=system, delay=100e-6, dwell=10e-6
    )
    gx = pp.make_trapezoid('x', amplitude=2e5, rise_time=2e-4, flat_time=1e-3, fall_time=2e-4, system=system)
    gy = pp.make_trapezoid('y', amplitude=-1e5, rise_time=1e-4, flat_time=0, fall_time=1e-4, delay=3e-4, system=system)
    gz = pp.make_trapezoid('z', amplitude=3e5, rise_time=3e-4, flat_time=6e-4, fall_time=3e-4, system=system)
    ge = pp.make_extended_trapezoid('x', times=[0, 3e-4, 9e-4, 1.3e-3], amplitudes=[0, 4e5, 4e5, 0], system=system)
    ga = pp.make_arbitrary_grad('y', 3e5 * np.sin(2 * np.pi * np.arange(100) / 99 * 2), system=system, first=0, last=0)
    adc1 = pp.make_adc(64, dwell=15e-6, delay=220e-6, system=system)
    adc2 = pp.make_adc(80, dwell=15e-6, delay=20e-6, system=system)
    blocks = [[rf, gx], [rf, gz, gy], [adc1, gx, gy], [adc2, ge], [adc2, ga, gz], [rf, adc2, ge, ga], [gx, gy], [rf]]
    # (block, event type, freq_offset, phase_offset)
    expected = [
        (0, 'rf', 2600, 1.39514739920345e-15),
        (1, 'rf', 11100, 4.86946861306419),
        (2, 'adc', 2600, 5.29044202864522),
        (3, 'adc', 5200, 6.11982248919293),
        (4, 'adc', 4819.80533477434, 9.06690718500675),
        (5, 'rf', -803.772200054243, 12.3992333559745),
        (5, 'adc', -1080.19466522566, 7.54009315536207),
        (7, 'rf', 0, 5.34070751110257),
    ]
    fov = pp.TransformFOV(translation=[0.013, -0.021, 0.037], system=system)
    outputs = [fov.apply_to_block(*block) for block in blocks]
    for block_index, event_type, freq_offset, phase_offset in expected:
        e = by_type(outputs[block_index], event_type)
        assert e.freq_offset == pytest.approx(freq_offset, rel=1e-12, abs=1e-9)
        assert e.phase_offset == pytest.approx(phase_offset, rel=1e-12, abs=1e-12)


def physical_area_vector(events):
    """Gradient areas as played, i.e. with the rotation extension of the block applied."""
    area = area_vector(events)
    rot = by_type(events, 'rot3D')
    if rot is None:
        return area
    return Rotation.from_quat(rot.rot_quaternion, scalar_first=True).as_matrix() @ area


@pytest.mark.parametrize(
    ('use_rotation_extension', 'translation'),
    [(True, None), (False, None), (False, [0, 0, 0]), (True, [0.01, 0, 0]), (False, [0.01, 0, 0])],
)
def test_fov_rotation_is_applied_after_the_block_rotation(use_rotation_extension, translation):
    gx = trap('x', 1000)
    r_block, r_fov = rz(0.4), rx(0.7)
    fov = pp.TransformFOV(
        rotation=r_fov, translation=translation, use_rotation_extension=use_rotation_extension, system=system
    )
    out = fov.apply_to_block(gx, pp.make_rotation(rot_matrix=r_block))
    np.testing.assert_allclose(physical_area_vector(out), r_fov @ r_block @ [1000, 0, 0], atol=1e-6)


def test_translation_is_the_same_whether_the_block_rotation_is_kept_or_applied():
    ge = pp.make_extended_trapezoid('x', times=[0, 3e-4, 9e-4, 1.3e-3], amplitudes=[0, 4e5, 4e5, 0], system=system)
    adc = pp.make_adc(80, dwell=15e-6, delay=20e-6, system=system)
    rot = pp.make_rotation(rot_matrix=rz(0.4))
    adcs = []
    for use_rotation_extension in (True, False):
        fov = pp.TransformFOV(
            translation=[0.013, -0.021, 0.037], use_rotation_extension=use_rotation_extension, system=system
        )
        adcs.append(by_type(fov.apply_to_block(adc, ge, rot), 'adc'))
    assert adcs[0].freq_offset == pytest.approx(adcs[1].freq_offset)
    assert adcs[0].phase_offset == pytest.approx(adcs[1].phase_offset)
    np.testing.assert_allclose(np.exp(1j * adcs[0].phase_modulation), np.exp(1j * adcs[1].phase_modulation), atol=1e-9)


def test_transform_matrix_equals_rotation_and_logical_translation():
    r = rx(0.3) @ rz(0.4)
    d = np.array([0.01, 0.02, -0.03])
    m = np.eye(4)
    m[:3, :3] = r
    m[:3, 3] = d
    fov = pp.TransformFOV(transform=m)
    np.testing.assert_allclose(fov.rotation, r)
    np.testing.assert_allclose(fov.translation, r.T @ d)


def test_norot_without_rotation_only_translates():
    gx = pp.make_trapezoid('x', flat_area=5000, flat_time=1e-3, system=system)
    rf = sinc_on_flat_top(gx)
    norot = pp.make_label(label='NOROT', type='SET', value=1)
    out = pp.TransformFOV(translation=[0.01, 0, 0], system=system).apply_to_block(rf, gx, norot)
    assert by_type(out, 'rf').freq_offset == pytest.approx(0.01 * gx.amplitude)


def ramp_sampled_seq():
    seq = pp.Sequence(system)
    gx = pp.make_trapezoid('x', flat_area=5000, flat_time=1e-3, system=system)
    adc = pp.make_adc(100, duration=pp.calc_duration(gx), system=system)
    seq.add_block(gx, adc)
    seq.add_block(gx, adc)
    return seq, gx, adc


def test_apply_to_seq_with_ramp_sampled_adc_matches_apply_to_block():
    seq, gx, adc = ramp_sampled_seq()
    seq2 = pp.TransformFOV(translation=[0.01, 0, 0], system=system).apply_to_seq(seq)
    fov = pp.TransformFOV(translation=[0.01, 0, 0], system=system)
    for block_index in (1, 2):
        expected = by_type(fov.apply_to_block(adc, gx), 'adc')
        np.testing.assert_allclose(
            seq2.get_block(block_index).adc.phase_modulation, expected.phase_modulation, atol=1e-6
        )


def test_transformed_sequence_phase_modulation_survives_write_and_read(tmp_path):
    seq, _, _ = ramp_sampled_seq()
    seq2 = pp.TransformFOV(translation=[0.01, 0, 0], rotation=rz(0.3), system=system).apply_to_seq(seq)
    path = tmp_path / 'transformed.seq'
    seq2.write(str(path))
    seq3 = pp.Sequence(system)
    seq3.read(str(path))
    for block_index in (1, 2):
        np.testing.assert_allclose(
            np.exp(1j * seq3.get_block(block_index).adc.phase_modulation),
            np.exp(1j * seq2.get_block(block_index).adc.phase_modulation),
            atol=1e-5,
        )


def test_rf_and_adc_in_the_same_block_are_both_shifted():
    gx = pp.make_trapezoid('x', flat_area=5000, flat_time=2e-3, system=system)
    rf = sinc_on_flat_top(gx)
    adc = pp.make_adc(32, duration=1e-3, delay=gx.rise_time + 1e-3, system=system)
    out = pp.TransformFOV(translation=[0.01, 0, 0], system=system).apply_to_block(rf, adc, gx)
    assert by_type(out, 'rf').freq_offset == pytest.approx(0.01 * gx.amplitude)
    assert by_type(out, 'adc').freq_offset == pytest.approx(0.01 * gx.amplitude)


def test_empty_trapezoid_with_amplitude_warns_and_is_skipped():
    gx = copy(trap('x', 1000))
    gx.rise_time = gx.flat_time = gx.fall_time = 0
    rf = pp.make_block_pulse(np.pi / 2, duration=1e-3, system=system)
    with pytest.warns(UserWarning, match='empty'):
        out = pp.TransformFOV(translation=[0.01, 0, 0], system=system).apply_to_block(rf, gx)
    assert by_type(out, 'rf').freq_offset == 0


@pytest.mark.parametrize(
    'kwargs', [{'use_rotation_extension': 1, 'scale': [1, 1, 1]}, {'prior_phase_cycle': [0], 'scale': [1, 1, 1]}]
)
def test_constructor_invalid_type(kwargs):
    with pytest.raises(ValueError):
        pp.TransformFOV(**kwargs)


def test_apply_to_seq_same_seq_appends_and_keeps_inputs():
    seq, gx = three_block_seq()
    amplitude = gx.amplitude
    seq2 = pp.TransformFOV(rotation=rz(np.pi / 2), system=system).apply_to_seq(seq, same_seq=True)
    assert seq2 is seq
    assert len(seq.block_durations) == 6
    assert grad_area(seq.get_block(4).gy) == pytest.approx(gx.area, abs=15)
    assert gx.amplitude == amplitude


@pytest.mark.parametrize('use_rotation_extension', [True, False])
def test_scale_acts_before_the_block_rotation(use_rotation_extension):
    grads = [trap(c, a, derate=True) for c, a in zip('xyz', (1000, 2000, -1500), strict=True)]
    r_block, r_fov, s = rz(0.4), rx(0.7), np.array([0.5, 0.8, 0.7])
    fov = pp.TransformFOV(
        rotation=r_fov,
        scale=s,
        translation=[0.01, 0, 0],
        use_rotation_extension=use_rotation_extension,
        system=system,
    )
    with pytest.warns(UserWarning, match='Non-uniform scale'):
        out = fov.apply_to_block(*grads, pp.make_rotation(rot_matrix=r_block))
    expected = r_fov @ r_block @ (s * [1000, 2000, -1500])
    np.testing.assert_allclose(physical_area_vector(out), expected, rtol=1e-6, atol=1e-6)


def test_uniform_scale_with_block_rotation_does_not_warn(recwarn):
    fov = pp.TransformFOV(scale=[0.5, 0.5, 0.5], system=system)
    fov.apply_to_block(trap('x', 1000), pp.make_rotation(rot_matrix=rz(0.4)))
    assert not [w for w in recwarn if 'Non-uniform' in str(w.message)]


@pytest.mark.parametrize('block', ['scaled', 'reflection', 'last_row'])
def test_transform_must_be_rotation_and_translation(block):
    m = np.eye(4)
    if block == 'scaled':
        m[:3, :3] = 2 * rz(0.4)
    elif block == 'reflection':
        m[:3, :3] = np.diag([1, 1, -1])
    else:
        m[3, :3] = [0.01, 0, 0]
    with pytest.raises(ValueError, match='transform'):
        pp.TransformFOV(transform=m)
