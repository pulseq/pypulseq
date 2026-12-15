"""
Tests for the handling of gaps between gradient events in Sequence.waveforms().

Consecutive gradient waveform pieces separated by more than one gradient raster interval must not be connected by
linear interpolation if a boundary amplitude is non-zero. Instead, as in MATLAB Pulseq, a ramp to zero within half a
gradient raster interval is forced and a warning is issued.
"""

import copy

import numpy as np
import pypulseq as pp
import pytest

SYSTEM = pp.Opts(
    max_grad=40,
    grad_unit='mT/m',
    max_slew=150,
    slew_unit='T/m/s',
    grad_raster_time=10e-6,
    rf_dead_time=0,
    rf_ringdown_time=0,
    adc_dead_time=0,
)
DT = SYSTEM.grad_raster_time
# Below max_slew * grad_raster_time, so non-zero boundaries next to gradient-free blocks pass the continuity checks
A = 10000  # Hz/m
N = 100  # Number of samples of the arbitrary gradients

RAMP_DOWN = 'forcing ramp-down'
RAMP_UP = 'forcing ramp-up'


def _arbitrary_grad(first, last):
    return pp.make_arbitrary_grad(channel='x', waveform=np.full(N, A), first=first, last=last, system=SYSTEM)


def _arbitrary_grad_area(first, last):
    """Area of the piecewise-linear arbitrary gradient through (0, first), the raster centers and (N*DT, last)."""
    return A * N * DT + (first - A) * DT / 4 + (last - A) * DT / 4


def _trapezoid():
    return pp.make_trapezoid(channel='x', amplitude=A, flat_time=800e-6, rise_time=100e-6, system=SYSTEM)


def _area(wave):
    t, g = wave
    return np.sum(np.diff(t) * (g[1:] + g[:-1]) / 2)


def _sequence(*blocks):
    seq = pp.Sequence(SYSTEM)
    for b in blocks:
        seq.add_block(b)
    return seq


@pytest.mark.parametrize('gap', [1e-3, 10e-3, 100e-3])
def test_nonzero_first_after_gap(gap):
    trap = _trapezoid()
    seq = _sequence(trap, pp.make_delay(gap), _arbitrary_grad(first=A, last=0))
    t_start = 1e-3 + gap

    with pytest.warns(UserWarning, match=RAMP_UP):
        wave = seq.waveforms()[0]

    i = np.flatnonzero(np.isclose(wave[0], t_start - DT / 2))
    assert len(i) == 1
    np.testing.assert_allclose(wave[:, i[0] : i[0] + 2], [[t_start - DT / 2, t_start], [0, A]])
    assert np.interp(1e-3 + gap / 2, *wave) == 0
    # The moment of the inserted ramp does not grow with the gap
    np.testing.assert_allclose(_area(wave), trap.area + _arbitrary_grad_area(A, 0) + A * DT / 4)


@pytest.mark.parametrize('gap', [1e-3, 10e-3, 100e-3])
def test_nonzero_last_before_gap(gap):
    trap = _trapezoid()
    seq = _sequence(_arbitrary_grad(first=0, last=A), pp.make_delay(gap), trap)
    t_end = N * DT

    with pytest.warns(UserWarning, match=RAMP_DOWN):
        wave = seq.waveforms()[0]

    i = np.flatnonzero(np.isclose(wave[0], t_end))
    assert len(i) == 1
    np.testing.assert_allclose(wave[:, i[0] : i[0] + 2], [[t_end, t_end + DT / 2], [A, 0]])
    assert np.interp(t_end + gap / 2, *wave) == 0
    np.testing.assert_allclose(_area(wave), trap.area + _arbitrary_grad_area(0, A) + A * DT / 4)


def test_nonzero_boundaries_on_both_sides_of_gap():
    seq = _sequence(_arbitrary_grad(first=0, last=A), pp.make_delay(5e-3), _arbitrary_grad(first=A, last=0))
    grad_library = copy.deepcopy(seq.grad_library.data)

    with pytest.warns(UserWarning) as record:
        wave = seq.waveforms()[0]

    messages = [str(w.message) for w in record]
    assert sum(RAMP_DOWN in m for m in messages) == 1
    assert sum(RAMP_UP in m for m in messages) == 1
    assert wave.shape[1] == 2 * (N + 2) + 2
    assert np.all(np.diff(wave[0]) > 0)
    np.testing.assert_allclose(_area(wave), _arbitrary_grad_area(0, A) + _arbitrary_grad_area(A, 0) + 2 * A * DT / 4)
    # The gradient events themselves are not modified
    assert seq.grad_library.data == grad_library


def test_adjacent_nonzero_boundaries_are_preserved():
    seq = _sequence(_arbitrary_grad(first=0, last=A), _arbitrary_grad(first=A, last=0))

    wave = seq.waveforms()[0]  # Must not warn

    # The shared sample at the block boundary is kept once, no zero samples are inserted
    assert wave.shape[1] == 2 * (N + 2) - 1
    assert np.all(wave[1, 1:-1] == A)
    np.testing.assert_allclose(_area(wave), _arbitrary_grad_area(0, A) + _arbitrary_grad_area(A, 0))


def test_trapezoids_separated_by_gap_are_unchanged():
    seq = _sequence(_trapezoid(), pp.make_delay(10e-3), _trapezoid())

    wave = seq.waveforms()[0]

    t1 = np.array([0, 100e-6, 900e-6, 1e-3])
    np.testing.assert_allclose(wave, [np.concatenate((t1, 11e-3 + t1)), A * np.array([0, 1, 1, 0, 0, 1, 1, 0])])


def test_sparse_extended_trapezoids_are_unchanged():
    # Samples are much further apart than the gradient raster time; this must not be mistaken for a gap
    ramp_up = pp.make_extended_trapezoid(channel='x', times=[0, 100e-6, 2e-3], amplitudes=[0, A, A], system=SYSTEM)
    ramp_down = pp.make_extended_trapezoid(channel='x', times=[0, 2e-3, 2.1e-3], amplitudes=[A, A, 0], system=SYSTEM)
    seq = _sequence(ramp_up, ramp_down, pp.make_delay(10e-3), ramp_up, ramp_down)

    wave = seq.waveforms()[0]

    t1 = np.array([0, 100e-6, 2e-3, 4e-3, 4.1e-3])
    np.testing.assert_allclose(wave, [np.concatenate((t1, 14.1e-3 + t1)), A * np.array([0, 1, 1, 1, 0] * 2)])


def test_arbitrary_grads_with_zero_boundaries_are_unchanged():
    seq = _sequence(_arbitrary_grad(first=0, last=0), pp.make_delay(10e-3), _arbitrary_grad(first=0, last=0))

    wave = seq.waveforms()[0]

    assert wave.shape[1] == 2 * (N + 2)
    np.testing.assert_allclose(_area(wave), 2 * _arbitrary_grad_area(0, 0))


@pytest.mark.parametrize(('gap', 'n_inserted'), [(DT, 0), (2 * DT, 2)])
def test_short_gaps(gap, n_inserted):
    # Gaps up to one gradient raster interval are interpolated linearly, as in MATLAB Pulseq
    seq = _sequence(_arbitrary_grad(first=0, last=A), pp.make_delay(gap), _arbitrary_grad(first=A, last=0))

    if n_inserted:
        with pytest.warns(UserWarning):
            wave = seq.waveforms()[0]
    else:
        wave = seq.waveforms()[0]

    assert wave.shape[1] == 2 * (N + 2) + n_inserted
    assert np.all(np.diff(wave[0]) > 0)


def test_tiny_nonzero_boundary_is_zeroed_silently():
    trap = _trapezoid()
    seq = _sequence(trap, pp.make_delay(10e-3), _arbitrary_grad(first=0.5, last=0))

    wave = seq.waveforms()[0]  # Must not warn

    assert wave.shape[1] == 4 + N + 2
    t_start = 11e-3
    i = np.flatnonzero(np.isclose(wave[0], t_start))
    assert len(i) == 1
    assert wave[1, i[0]] == 0


def test_oversampled_grads_with_zero_endpoints_separated_by_gap():
    # The 'first' and 'last' points of oversampled gradients are part of the waveform, so no ramps are forced
    waveform = A * np.array([1, 2, 3, 4, 5, 4, 3, 2, 1]) / 5
    grad = pp.make_arbitrary_grad(channel='x', waveform=waveform, first=0, last=0, oversampling=True, system=SYSTEM)
    gap = 1e-3
    seq = _sequence(grad, pp.make_delay(gap), grad)

    wave = seq.waveforms()[0]  # Must not warn

    t1 = np.concatenate(([0], grad.tt, [grad.shape_dur]))
    g1 = np.concatenate(([0], waveform, [0]))
    np.testing.assert_allclose(wave, [np.concatenate((t1, grad.shape_dur + gap + t1)), np.concatenate((g1, g1))])


def test_oversampled_grad_nonzero_last_before_gap():
    grad = pp.make_arbitrary_grad(
        channel='x', waveform=np.full(9, A), first=0, last=A, oversampling=True, system=SYSTEM
    )
    seq = _sequence(grad, pp.make_delay(1e-3), _trapezoid())

    with pytest.warns(UserWarning, match=RAMP_DOWN):
        wave = seq.waveforms()[0]

    # The 'last' point is kept at the end of the gradient, followed by the forced ramp-down
    t_end = grad.shape_dur
    i = np.flatnonzero(np.isclose(wave[0], t_end))
    assert len(i) == 1
    np.testing.assert_allclose(wave[:, i[0] : i[0] + 2], [[t_end, t_end + DT / 2], [A, 0]])


def test_calculate_kspace_adc_trajectory(tmp_path):
    """Readout gradient with non-zero 'first' after a gradient-free interval containing the excitation."""
    seq = pp.Sequence(SYSTEM)
    seq.add_block(_trapezoid())
    seq.add_block(pp.make_delay(20e-3))
    seq.add_block(pp.make_block_pulse(flip_angle=np.pi / 2, duration=100e-6, use='excitation', system=SYSTEM))
    seq.add_block(pp.make_delay(20e-3))
    waveform = np.full(N, A, dtype=float)
    waveform[-1] = A / 2
    gx = pp.make_arbitrary_grad(channel='x', waveform=waveform, first=A, last=0, system=SYSTEM)
    n_adc = 80
    seq.add_block(gx, pp.make_adc(num_samples=n_adc, dwell=DT, system=SYSTEM))

    seq.write(tmp_path / 'gradient_gap.seq')
    seq_read = pp.Sequence(SYSTEM)
    seq_read.read(tmp_path / 'gradient_gap.seq')

    # k-space starts at zero at the excitation; the forced ramp-up within DT/2 adds A*DT/4,
    # the readout gradient is constant (A) during the ADC with samples at (n + 0.5) * DT
    k_expected = A * DT / 4 + A * (np.arange(n_adc) + 0.5) * DT
    for s in (seq, seq_read):
        with pytest.warns(UserWarning, match=RAMP_UP):
            k_adc = s.calculate_kspace(output_as_dict=True)['k_traj_adc']
        np.testing.assert_allclose(k_adc[0], k_expected, rtol=1e-6)
        np.testing.assert_allclose(k_adc[1:], 0, atol=1e-9)
