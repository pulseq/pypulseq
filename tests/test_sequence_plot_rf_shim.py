"""Unit tests for the pTx RF shim plots of Sequence.plot(show_rf_shim=True)."""

import math

import matplotlib.pyplot as plt
import numpy as np
import pypulseq as pp
import pytest


def create_shim_sequence(shims):
    """GRE-like sequence: one RF block per entry of `shims` (None = block without RF shim extension)."""
    seq = pp.Sequence()
    for shim in shims:
        rf = pp.make_block_pulse(flip_angle=math.pi / 8, duration=1e-3)
        if shim is None:
            seq.add_block(rf)
        else:
            seq.add_block(rf, pp.make_rf_shim(shim))
        seq.add_block(pp.make_delay(1e-3))
    return seq


def test_plot_rf_shim_creates_one_row_per_channel():
    plt.close('all')
    shim = 0.5 * np.exp(1j * np.deg2rad([0, -45, -90, -135]))
    seq = create_shim_sequence([shim, shim])

    result = seq.plot(plot_now=False, show_rf_shim=True)

    assert isinstance(result.fig3, plt.Figure)
    assert isinstance(result.fig4, plt.Figure)
    assert len(result.ax3) == 4
    assert len(result.ax4) == 4
    assert len(result.fig3.get_axes()) == 4
    assert len(result.fig4.get_axes()) == 4
    plt.close('all')


def test_plot_rf_shim_default_creates_no_additional_figures():
    plt.close('all')
    seq = create_shim_sequence([np.ones(2, dtype=complex)])

    result = seq.plot(plot_now=False)

    assert result.fig3 is None
    assert result.fig4 is None
    assert result.ax3 == ()
    assert result.ax4 == ()
    plt.close('all')


def test_plot_rf_shim_draws_each_channel_scaled_by_its_shim_weight():
    plt.close('all')
    shim = np.array([1.0, 0.5 * np.exp(1j * np.pi / 3), 0.25 * np.exp(-1j * np.pi / 2)])
    seq = create_shim_sequence([shim])
    peak = np.max(np.abs(seq.get_block(1).rf.signal))

    result = seq.plot(plot_now=False, show_rf_shim=True)

    for i_ch, ax in enumerate(result.ax3):
        y = ax.lines[0].get_ydata()
        assert np.isclose(np.max(y), np.abs(shim[i_ch]) * peak)
        assert np.isclose(np.min(y), 0.0)  # zero outside the RF pulse
    plt.close('all')


def test_plot_rf_shim_signed_waveform_of_real_pulse_matches_rf_plot():
    """A real sinc pulse keeps its negative lobes on every channel (like the RF plot of the sequence)."""
    plt.close('all')
    seq = pp.Sequence()
    rf = pp.make_sinc_pulse(flip_angle=math.pi / 6, duration=1e-3, time_bw_product=4, apodization=0.5)
    seq.add_block(rf, pp.make_rf_shim(np.array([1.0, 0.5j])))

    result = seq.plot(plot_now=False, show_rf_shim=True)

    rf_plot_y = result.ax1[1].lines[0].get_ydata()  # RF plot of the sequence (unshimmed pulse)
    y_ch1, y_ch2 = (ax.lines[0].get_ydata() for ax in result.ax3)
    assert np.allclose(y_ch1, rf_plot_y)
    assert np.allclose(y_ch2, 0.5 * rf_plot_y)
    assert np.min(y_ch1) < 0  # negative lobes preserved
    plt.close('all')


def test_plot_rf_shim_shows_shim_phase():
    plt.close('all')
    shim = np.array([0.35 * np.exp(1j * np.deg2rad(p)) for p in [0, -90, 90, 180]])
    seq = create_shim_sequence([shim])

    result = seq.plot(plot_now=False, show_rf_shim=True)

    for i_ch, ax in enumerate(result.ax4):
        y = ax.lines[0].get_ydata()
        y_active = y[np.abs(result.ax3[i_ch].lines[0].get_ydata()) > 0]
        # The block pulse is real and positive: its phase is the phase of the shim weight
        assert np.allclose(np.exp(1j * y_active), np.exp(1j * np.angle(shim[i_ch])))
    plt.close('all')


def test_plot_rf_shim_block_without_shim_has_unit_weight():
    plt.close('all')
    shim = np.array([0.5, 0.5j])
    seq = create_shim_sequence([shim, None])
    peak = np.max(np.abs(seq.get_block(1).rf.signal))

    result = seq.plot(plot_now=False, show_rf_shim=True)

    # One line per RF block and channel; the second RF block has no shim extension
    for ax in result.ax3:
        assert len(ax.lines) == 2
        assert np.isclose(np.max(ax.lines[1].get_ydata()), peak)
    plt.close('all')


def test_plot_rf_shim_without_shim_extension_prints_message(capsys):
    plt.close('all')
    seq = create_shim_sequence([None, None])

    result = seq.plot(plot_now=False, show_rf_shim=True)

    assert 'no RF shim extension' in capsys.readouterr().out
    assert result.fig3 is None
    assert result.fig4 is None
    plt.close('all')


def test_plot_rf_shim_no_message_if_any_block_has_shim(capsys):
    """The message is only printed if no block of the whole sequence contains an RF shim extension."""
    plt.close('all')
    seq = create_shim_sequence([None, np.ones(2, dtype=complex), None])

    result = seq.plot(plot_now=False, show_rf_shim=True)

    assert 'no RF shim extension' not in capsys.readouterr().out
    assert len(result.ax3) == 2
    plt.close('all')


def test_plot_rf_shim_different_channel_numbers_raise():
    plt.close('all')
    seq = create_shim_sequence([np.ones(2, dtype=complex), np.ones(4, dtype=complex)])

    with pytest.raises(ValueError, match='different numbers of transmit channels'):
        seq.plot(plot_now=False, show_rf_shim=True)
    plt.close('all')


@pytest.mark.parametrize('time_disp', ['s', 'ms', 'us'])
def test_plot_rf_shim_time_units_and_range(time_disp):
    plt.close('all')
    seq = create_shim_sequence([np.ones(2, dtype=complex)] * 3)
    factor = {'s': 1, 'ms': 1e3, 'us': 1e6}[time_disp]

    result = seq.plot(plot_now=False, show_rf_shim=True, time_disp=time_disp, time_range=(0, 3e-3))

    assert np.allclose(result.ax3[0].get_xlim(), [0, 3e-3 * factor])
    plt.close('all')
