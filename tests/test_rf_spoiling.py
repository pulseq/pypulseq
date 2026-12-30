"""Tests for the rf_spoiling module"""

import numpy as np
import pypulseq as pp
import pytest


@pytest.fixture
def rf():
    return pp.make_block_pulse(flip_angle=0.2, duration=1e-3, use='excitation')


@pytest.fixture
def adc():
    return pp.make_adc(num_samples=64, duration=1e-3)


def assert_same_phase(actual, expected):
    """Compare phases in radians modulo 2 pi."""
    np.testing.assert_allclose(np.exp(1j * np.asarray(actual)), np.exp(1j * np.asarray(expected)), atol=1e-9)


@pytest.mark.parametrize('increment', [117, 50.5, -117, 0])
def test_quadratic_phase(rf, adc, increment):
    spoiling = pp.RfSpoiling(increment)
    phases = [[event.phase_offset for event in spoiling.apply(rf, adc)] for _ in range(500)]
    n = np.arange(500)
    expected = np.deg2rad(increment * n * (n + 1) / 2 % 360)
    assert_same_phase(np.array(phases), np.stack([expected, expected], axis=-1))


def test_default_increment(rf):
    spoiling = pp.RfSpoiling()
    phases = [spoiling.apply(rf).phase_offset for _ in range(4)]
    assert_same_phase(phases, np.deg2rad([0, 117, 351, 342]))


def test_phase_repeats_exactly(rf):
    """Long sequences only use a few distinct phases."""
    spoiling = pp.RfSpoiling(117)
    phases = {spoiling.apply(rf).phase_offset for _ in range(20000)}
    assert len(phases) <= 80


def test_events_are_not_modified(rf, adc):
    rf.phase_offset, adc.phase_offset = 0.3, 0.7
    spoiling = pp.RfSpoiling(117)
    spoiling.apply(rf, adc)
    spoiled_rf, spoiled_adc = spoiling.apply(rf, adc)
    # The phase of the events themselves is preserved
    assert (rf.phase_offset, adc.phase_offset) == (0.3, 0.7)
    assert_same_phase(spoiled_rf.phase_offset, 0.3 + np.deg2rad(117))
    assert_same_phase(spoiled_adc.phase_offset, 0.7 + np.deg2rad(117))


def test_multiple_adcs(rf, adc):
    spoiling = pp.RfSpoiling(117)
    spoiling.apply(rf)
    events = spoiling.apply(rf, adc, adc)
    assert [event.type for event in events] == ['rf', 'adc', 'adc']
    assert_same_phase([event.phase_offset for event in events], np.deg2rad([117] * 3))


def test_reset(rf):
    spoiling = pp.RfSpoiling(117)
    first = [spoiling.apply(rf).phase_offset for _ in range(5)]
    spoiling.reset()
    assert [spoiling.apply(rf).phase_offset for _ in range(5)] == first


def test_registered_events(rf, adc):
    """The phase is also applied to the events registered beforehand."""
    seq = pp.Sequence()
    rf.id, rf.shape_IDs = seq.register_rf_event(rf)
    adc.id, _ = seq.register_adc_event(adc)
    spoiling = pp.RfSpoiling(117)
    for _ in range(3):
        rf_tr, adc_tr = spoiling.apply(rf, adc)
        seq.add_block(rf_tr)
        seq.add_block(adc_tr)
    expected = np.deg2rad([0, 117, 351])
    assert_same_phase([seq.get_block(i).rf.phase_offset for i in (1, 3, 5)], expected)
    assert_same_phase([seq.get_block(i).adc.phase_offset for i in (2, 4, 6)], expected)


@pytest.mark.parametrize('increment', [np.nan, np.inf])
def test_invalid_increment(increment):
    with pytest.raises(ValueError, match='must be finite'):
        pp.RfSpoiling(increment)


def test_invalid_events(rf):
    spoiling = pp.RfSpoiling(117)
    with pytest.raises(ValueError, match='At least one'):
        spoiling.apply()
    with pytest.raises(ValueError, match='Only RF and ADC'):
        spoiling.apply(rf, pp.make_delay(1e-3))
    # A rejected call does not change the phase
    assert spoiling.phase == 0
