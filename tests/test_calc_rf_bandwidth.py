import numpy as np
import pypulseq as pp
import pytest


def test_calc_rf_bandwidth_freq_offset():
    rf0 = pp.make_gauss_pulse(flip_angle=np.pi / 2, duration=3e-3, time_bw_product=4)
    rf_shifted = pp.make_gauss_pulse(flip_angle=np.pi / 2, duration=3e-3, time_bw_product=4, freq_offset=1000)

    bw0 = pp.calc_rf_bandwidth(rf0)
    bw_shifted, spec_shifted, w_shifted = pp.calc_rf_bandwidth(rf_shifted, return_spectrum=True, return_axis=True)

    assert np.all(np.isfinite(spec_shifted))
    np.testing.assert_allclose(bw_shifted, bw0)
    assert w_shifted[np.argmax(np.abs(spec_shifted))] == pytest.approx(1000, abs=10)

    rf_large_offset = pp.make_gauss_pulse(flip_angle=np.pi / 2, duration=3e-3, time_bw_product=4, freq_offset=50000)
    bw_large, spec_large = pp.calc_rf_bandwidth(rf_large_offset, return_spectrum=True)
    assert np.all(np.isfinite(spec_large))
    np.testing.assert_allclose(bw_large, bw0)


def test_calc_rf_bandwidth_freq_ppm():
    rf0 = pp.make_gauss_pulse(flip_angle=np.pi / 2, duration=3e-3, time_bw_product=4)
    rf_ppm = pp.make_gauss_pulse(flip_angle=np.pi / 2, duration=3e-3, time_bw_product=4, freq_ppm=3.5)

    bw0 = pp.calc_rf_bandwidth(rf0)
    with pytest.warns(UserWarning, match='calc_rf_bandwidth'):
        bw_ppm, spec_ppm, w_ppm = pp.calc_rf_bandwidth(rf_ppm, return_spectrum=True, return_axis=True)

    sys = pp.Opts()
    expected_freq = 3.5e-6 * sys.gamma * sys.B0
    np.testing.assert_allclose(bw_ppm, bw0)
    assert w_ppm[np.argmax(np.abs(spec_ppm))] == pytest.approx(expected_freq, abs=10)


def test_calc_rf_bandwidth_block_pulse():
    # Analytical FWHM of a rectangular pulse of duration T is ~1.2067 / T (sinc(f * T) = 0.5).
    rf_block = pp.make_block_pulse(flip_angle=np.pi / 2, duration=1e-3)
    bw = pp.calc_rf_bandwidth(rf_block)
    assert bw == pytest.approx(1206.7, abs=20)


def test_calc_rf_bandwidth_grid_alignment():
    rf0 = pp.make_gauss_pulse(flip_angle=np.pi / 2, duration=3e-3, time_bw_product=4)
    _, spec, w = pp.calc_rf_bandwidth(rf0, dw=10, dt=1e-6, return_spectrum=True, return_axis=True)

    assert len(w) == round(1 / 10 / 1e-6)
    assert len(spec) == len(w)
    assert w[np.argmax(np.abs(spec))] == 0
