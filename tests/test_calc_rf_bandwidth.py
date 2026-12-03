import numpy as np
import pypulseq as pp
import pytest
from pypulseq.calc_rf_bandwidth import __find_flank


def test_calc_rf_bandwidth_freq_offset():
    rf0 = pp.make_gauss_pulse(flip_angle=np.pi / 2, duration=3e-3, time_bw_product=4)
    rf_shifted = pp.make_gauss_pulse(flip_angle=np.pi / 2, duration=3e-3, time_bw_product=4, freq_offset=1000)

    bw0 = pp.calc_rf_bandwidth(rf0)
    bw_shifted, spec_shifted, w_shifted = pp.calc_rf_bandwidth(rf_shifted, return_spectrum=True, return_axis=True)

    assert isinstance(bw0, float)
    assert isinstance(bw_shifted, float)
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
    np.testing.assert_allclose(bw_ppm, bw0, rtol=1e-4)
    assert w_ppm[np.argmax(np.abs(spec_ppm))] == pytest.approx(expected_freq, abs=10)


def test_calc_rf_bandwidth_block_pulse():
    # Analytical FWHM of a rectangular pulse of duration T is ~1.2067 / T (sinc(f * T) = 0.5).
    rf_block = pp.make_block_pulse(flip_angle=np.pi / 2, duration=1e-3)
    bw = pp.calc_rf_bandwidth(rf_block)
    assert bw == pytest.approx(1206.7, abs=5)


def test_calc_rf_bandwidth_grid_alignment():
    rf0 = pp.make_gauss_pulse(flip_angle=np.pi / 2, duration=3e-3, time_bw_product=4)
    _, spec, w = pp.calc_rf_bandwidth(rf0, dw=10, dt=1e-6, return_spectrum=True, return_axis=True)

    assert len(w) == round(1 / 10 / 1e-6)
    assert len(spec) == len(w)
    assert w[np.argmax(np.abs(spec))] == 0


def test_calc_rf_bandwidth_linear_flank_interpolation():
    # Coarse frequency grid (dw=100 Hz) should still closely match fine grid (dw=1 Hz) via linear interpolation.
    rf_block = pp.make_block_pulse(flip_angle=np.pi / 2, duration=1e-3)
    bw_fine = pp.calc_rf_bandwidth(rf_block, dw=1)
    bw_coarse = pp.calc_rf_bandwidth(rf_block, dw=100)
    assert bw_coarse == pytest.approx(bw_fine, abs=1.0)

    # Direct checks of __find_flank: ascending, descending, exact hit, and first-element boundary.
    x = np.array([0.0, 10.0, 20.0])
    xf_asc = __find_flank(x, np.array([0.2, 0.8, 1.0]), 0.5)
    assert isinstance(xf_asc, float)
    assert xf_asc == pytest.approx(5.0)

    xf_desc = __find_flank(x[::-1], np.array([0.2, 0.8, 1.0]), 0.5)
    assert isinstance(xf_desc, float)
    assert xf_desc == pytest.approx(15.0)

    assert __find_flank(x, np.array([0.5, 0.8, 1.0]), 0.5) == pytest.approx(0.0)

    xf_first = __find_flank(x, np.array([0.6, 0.8, 1.0]), 0.5)
    assert isinstance(xf_first, float)
    assert xf_first == 0.0
