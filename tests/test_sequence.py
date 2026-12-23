import importlib
import math
import os
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import matplotlib.pyplot as plt
import numpy as np
import pypulseq as pp
import pytest
from pypulseq import Sequence

if hasattr(pytest, 'Approx'):
    ApproxBase = pytest.Approx  # public since pytest 9.2
else:
    from _pytest.python_api import ApproxBase  # older pytest

expected_output_path = Path(__file__).parent / 'expected_output'


class Approx(ApproxBase):
    """
    Extension of pytest.approx that also handles approximate equality
    recursively within dicts, lists, tuples, and SimpleNamespace
    """

    def __init__(self, expected, rel=None, abs=None, nan_ok=False):  # noqa: A002
        super().__init__(expected, rel=rel, abs=abs, nan_ok=nan_ok)

    def __repr__(self):
        return str(self.expected)

    def __eq__(self, actual):
        # if type(actual) != type(self.expected):
        #     return False
        if isinstance(self.expected, dict):
            if set(self.expected.keys()) != set(actual.keys()):
                return False

            for k in self.expected:
                if actual[k] != Approx(self.expected[k], rel=self.rel, abs=self.abs, nan_ok=self.nan_ok):
                    return False
            return True
        elif isinstance(self.expected, (list, tuple)):
            if len(self.expected) != len(actual):
                return False

            for e, a in zip(self.expected, actual, strict=False):
                if a != Approx(e, rel=self.rel, abs=self.abs, nan_ok=self.nan_ok):
                    return False
            return True
        elif isinstance(self.expected, SimpleNamespace):
            return actual.__dict__ == Approx(self.expected.__dict__, rel=self.rel, abs=self.abs, nan_ok=self.nan_ok)
        elif isinstance(self.expected, (str, bytes, bool, type(None))):
            return actual == self.expected
        else:
            return actual == pytest.approx(self.expected, rel=self.rel, abs=self.abs, nan_ok=self.nan_ok)

    def _repr_compare(self, actual):
        # if type(actual) != type(self.expected):
        #     return [f'Actual and expected types do not match: {type(actual)} != {type(self.expected)}']
        if isinstance(self.expected, dict):
            if set(self.expected.keys()) != set(actual.keys()):
                return [f'Actual and expected keys do not match: {set(actual.keys())} != {set(self.expected.keys())}']

            r = []
            for k in self.expected:
                approx_obj = Approx(self.expected[k], rel=self.rel, abs=self.abs, nan_ok=self.nan_ok)
                if actual[k] != approx_obj:
                    r += [f'{k} does not match:']
                    r += [f'  {x}' for x in approx_obj._repr_compare(actual[k])]
            return r
        elif isinstance(self.expected, (list, tuple)):
            if len(self.expected) != len(actual):
                return [f'Actual and expected lengths do not match: {len(actual)} != {len(self.expected)}']
            r = []
            for i, (e, a) in enumerate(zip(self.expected, actual, strict=False)):
                approx_obj = Approx(e, rel=self.rel, abs=self.abs, nan_ok=self.nan_ok)
                if a != approx_obj:
                    r += [f'Index {i} does not match:']
                    r += [f'  {x}' for x in approx_obj._repr_compare(a)]
            return r
        elif isinstance(self.expected, SimpleNamespace):
            return Approx(self.expected.__dict__, rel=self.rel, abs=self.abs, nan_ok=self.nan_ok)._repr_compare(
                actual.__dict__
            )
        elif isinstance(self.expected, (str, bytes, bool, type(None))):
            return [f'Values do not match: {actual!r} != {self.expected!r}']
        else:
            return pytest.approx(self.expected, rel=self.rel, abs=self.abs, nan_ok=self.nan_ok)._repr_compare(actual)


# Dummy sequence which contains only gaussian pulses with different parameters
def seq_make_gauss_pulses():
    seq = Sequence()
    seq.add_block(pp.make_gauss_pulse(flip_angle=1))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_gauss_pulse(flip_angle=1, delay=1e-3))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_gauss_pulse(flip_angle=math.pi / 2))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_gauss_pulse(flip_angle=math.pi / 2, duration=1e-3))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_gauss_pulse(flip_angle=math.pi / 2, duration=2e-3, phase_offset=math.pi / 2))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_gauss_pulse(flip_angle=math.pi / 2, duration=1e-3, phase_offset=math.pi / 2, freq_offset=1e3))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_gauss_pulse(flip_angle=math.pi / 2, duration=1e-3, time_bw_product=1))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_gauss_pulse(flip_angle=math.pi / 2, duration=1e-3, apodization=0.1))

    return seq


# Dummy sequence which contains only sinc pulses with different parameters
def seq_make_sinc_pulses():
    seq = Sequence()
    seq.add_block(pp.make_sinc_pulse(flip_angle=1))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_sinc_pulse(flip_angle=1, delay=1e-3))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_sinc_pulse(flip_angle=math.pi / 2))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_sinc_pulse(flip_angle=math.pi / 2, duration=1e-3))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_sinc_pulse(flip_angle=math.pi / 2, duration=2e-3, phase_offset=math.pi / 2))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_sinc_pulse(flip_angle=math.pi / 2, duration=1e-3, phase_offset=math.pi / 2, freq_offset=1e3))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_sinc_pulse(flip_angle=math.pi / 2, duration=1e-3, time_bw_product=1))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_sinc_pulse(flip_angle=math.pi / 2, duration=1e-3, apodization=0.1))

    return seq


# Dummy sequence which contains only block pulses with different parameters
def seq_make_block_pulses():
    seq = Sequence()
    seq.add_block(pp.make_block_pulse(flip_angle=1, duration=4e-3))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_block_pulse(flip_angle=1, delay=1e-3, duration=4e-3))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_block_pulse(flip_angle=math.pi / 2, duration=4e-3))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_block_pulse(flip_angle=math.pi / 2, duration=1e-3))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_block_pulse(flip_angle=math.pi / 2, duration=2e-3, phase_offset=math.pi / 2))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_block_pulse(flip_angle=math.pi / 2, duration=1e-3, phase_offset=math.pi / 2, freq_offset=1e3))
    seq.add_block(pp.make_delay(1))
    seq.add_block(pp.make_block_pulse(flip_angle=math.pi / 2, duration=1e-3, time_bw_product=1))

    return seq


# Basic sequence with gradients in all channels, some which are identical after rounding.
def seq1():
    seq = Sequence()
    seq.add_block(pp.make_block_pulse(math.pi / 4, duration=1e-3))
    seq.add_block(pp.make_trapezoid('x', area=1000))
    seq.add_block(pp.make_trapezoid('y', area=-500.00001))
    seq.add_block(pp.make_trapezoid('z', area=100))
    seq.add_block(pp.make_trapezoid('x', area=-1000), pp.make_trapezoid('y', area=500))
    seq.add_block(pp.make_trapezoid('y', area=-500), pp.make_trapezoid('z', area=1000))
    seq.add_block(pp.make_trapezoid('x', area=-1000), pp.make_trapezoid('z', area=1000.00001))

    return seq


# Basic spin-echo sequence structure
def seq2():
    seq = Sequence()
    seq.add_block(pp.make_block_pulse(math.pi / 2, duration=1e-3))
    seq.add_block(pp.make_trapezoid('x', area=1000))
    seq.add_block(pp.make_trapezoid('x', area=-1000))
    seq.add_block(pp.make_block_pulse(math.pi, duration=1e-3))
    seq.add_block(pp.make_trapezoid('x', area=-500))
    seq.add_block(pp.make_trapezoid('x', area=1000, duration=10e-3), pp.make_adc(num_samples=100, duration=10e-3))

    return seq


# Basic GRE sequence with INC labels
def seq3():
    seq = Sequence()

    for i in range(10):
        seq.add_block(pp.make_block_pulse(math.pi / 8, duration=1e-3))
        seq.add_block(pp.make_trapezoid('x', area=1000))
        seq.add_block(pp.make_trapezoid('y', area=-500 + i * 100))
        seq.add_block(pp.make_trapezoid('x', area=-500))
        seq.add_block(
            pp.make_trapezoid('x', area=1000, duration=10e-3),
            pp.make_adc(num_samples=100, duration=10e-3),
            pp.make_label(label='LIN', type='INC', value=1),
        )

    return seq


# Basic GRE sequence with SET labels
def seq4():
    seq = Sequence()

    for i in range(10):
        seq.add_block(pp.make_block_pulse(math.pi / 8, duration=1e-3))
        seq.add_block(pp.make_trapezoid('x', area=1000))
        seq.add_block(pp.make_trapezoid('y', area=-500 + i * 100))
        seq.add_block(pp.make_trapezoid('x', area=-500))
        seq.add_block(
            pp.make_trapezoid('x', area=1000, duration=10e-3),
            pp.make_adc(num_samples=100, duration=10e-3),
            pp.make_label(label='LIN', type='SET', value=i),
        )

    return seq


# GRE sequence with preceding noise acquisition and labels
def seq5():
    sys = pp.Opts()
    seq = Sequence(sys)
    rf, gz, gzr = pp.make_sinc_pulse(flip_angle=math.pi / 8, duration=1e-3, slice_thickness=3e-3, return_gz=True)
    gx = pp.make_trapezoid(channel='x', flat_area=32 * 1 / 0.3, flat_time=32 * 1e-4, system=sys)
    adc = pp.make_adc(num_samples=32, duration=gx.flat_time, delay=gx.rise_time, system=sys)
    gx_pre = pp.make_trapezoid(channel='x', area=-gx.area / 2, duration=1e-3, system=sys)
    phase_areas = -(np.arange(32) - 32 / 2) * (1 / 0.3)

    seq.add_block(pp.make_label(label='LIN', type='SET', value=0), pp.make_label(label='SLC', type='SET', value=0))
    seq.add_block(pp.make_adc(num_samples=1000, duration=1e-3), pp.make_label(label='NOISE', type='SET', value=True))
    seq.add_block(pp.make_label(label='NOISE', type='SET', value=False))
    seq.add_block(pp.make_delay(sys.rf_dead_time))

    for pe in range(32):
        gy_pre = pp.make_trapezoid(channel='y', area=phase_areas[pe], duration=1e-3, system=sys)

        seq.add_block(rf, gz)
        seq.add_block(gx_pre, gy_pre, gzr)
        seq.add_block(gx, adc, pp.make_label(label='LIN', type='SET', value=pe))

        gy_pre.amplitude = -gy_pre.amplitude
        seq.add_block(gx_pre, gy_pre, pp.make_delay(10e-3))

    return seq


# Basic GRE sequence with Soft Delay
def seq6():
    seq = Sequence()

    for i in range(10):
        seq.add_block(pp.make_block_pulse(math.pi / 8, duration=1e-3))
        seq.add_block(pp.make_trapezoid('x', area=1000))
        seq.add_block(pp.make_trapezoid('y', area=-500 + i * 100))
        seq.add_block(pp.make_trapezoid('x', area=-500))
        seq.add_block(pp.make_soft_delay(numID=0, hint='TE', offset=1, factor=1.0, default_duration=10e-6))
        seq.add_block(
            pp.make_trapezoid('x', area=1000, duration=10e-3),
            pp.make_adc(num_samples=100, duration=10e-3),
        )

    return seq


# Basic GRE sequence with RF shim (following MATLAB demoSeq/writeGRE_rfShim.m: no shim in the first repetition)
def seq_rf_shim():
    seq = Sequence()
    n_rep = 4

    for r in range(n_rep):
        rf = pp.make_block_pulse(math.pi / 8, duration=1e-3)
        if r == 0:
            seq.add_block(rf)
        else:
            seq.add_block(rf, pp.make_rf_shim([1, np.exp(1j * 2 * np.pi / n_rep * r)]))
        seq.add_block(pp.make_trapezoid('x', area=-500), pp.make_trapezoid('y', area=-500 + r * 250))
        seq.add_block(
            pp.make_trapezoid('x', area=1000, duration=10e-3),
            pp.make_adc(num_samples=100, duration=10e-3),
        )

    return seq


# Dummy seq ending with [TRAP] section
def seq_trap_only():
    seq = Sequence()
    seq.add_block(pp.make_trapezoid('x', area=1000))

    return seq


# Dummy seq ending with [ADC] section
def seq_adc_only():
    seq = Sequence()
    seq.add_block(pp.make_adc(num_samples=100, duration=10e-3))

    return seq


# Dummy seq ending with [EXTENSION] section
def seq_ext_only():
    seq = Sequence()
    seq.add_block(pp.make_adc(num_samples=1000, duration=1e-3), pp.make_label(label='NOISE', type='SET', value=True))

    return seq


# Dummy seq with oversampled arbitrary gradients (time shape ID -1), two of which are identical after rounding
def seq_oversampled_grad():
    seq = Sequence()
    waveform = 10000 * np.array([1, 2, 3, 4, 5, 6, 7, 8, 9, 8, 7, 6, 5, 4, 3, 2, 1])
    seq.add_block(pp.make_arbitrary_grad('x', waveform, first=0, last=0, oversampling=True))
    seq.add_block(pp.make_arbitrary_grad('x', waveform * 1.0000001, first=0, last=0, oversampling=True))
    seq.add_block(
        pp.make_arbitrary_grad('y', -waveform, first=0, last=0, oversampling=True),
        pp.make_arbitrary_grad('z', waveform, first=0, last=0, oversampling=True),
    )

    return seq


# List of all sequence functions that will be tested with the test functions below.
sequence_zoo = [
    seq_make_gauss_pulses,
    seq_make_sinc_pulses,
    seq_make_block_pulses,
    seq1,
    seq2,
    seq3,
    seq4,
    seq5,
    seq6,
    seq_rf_shim,
    seq_trap_only,
    seq_adc_only,
    seq_ext_only,
    seq_oversampled_grad,
]


# List of example sequences in pypulseq/seq_examples/scripts/ to add as
# sequence tests.
seq_examples = [
    'write_gre',
    'write_gre_label',
    'write_gre_label_softdelay',
    'write_haste',
    'write_radial_gre',
    'write_radial_gre_rot',
    'write_tse',
    'write_epi',
    'write_epi_label',
    'write_epi_se',
    'write_epi_se_rs',
    'write_mprage',
    'write_ute',
]

# Create a seq_func for each example script and add it to the list of sequences.
# Defining a new function ensures that pytest understands the name is
# e.g. `write_gre` instead of `main`.
# Derive the relative path from the test file to the examples folder
examples_dir = Path(__file__).resolve().parents[1] / 'examples' / 'scripts'


def make_test_func(example):
    def test_func(module_name=f'examples.{example}'):
        spec = importlib.util.spec_from_file_location(module_name, examples_dir / f'{example}.py')
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module.main()

    test_func.__name__ = example

    return test_func


for example in seq_examples:
    sequence_zoo.append(make_test_func(example))


def test_remove_duplicates_oversampled_grad():
    seq = seq_oversampled_grad()
    seq_dedup = seq.remove_duplicates()

    # The oversampling sentinel time_id = -1 is not a shape library ID and must survive deduplication
    for grad_id, data in seq_dedup.grad_library.data.items():
        if seq_dedup.grad_library.type[grad_id] == 'g':
            assert data[4] == -1

    # Blocks 1 and 2 differ only in the 7th digit of the amplitude and must be merged into one gradient event
    assert seq.block_events[1][2] != seq.block_events[2][2]
    assert seq_dedup.block_events[1][2] == seq_dedup.block_events[2][2]
    assert len(seq_dedup.grad_library.data) == len(seq.grad_library.data) - 1

    # Deduplicated gradients keep their timing
    gx = seq_dedup.get_block(1).gx
    assert gx.shape_dur == pytest.approx(seq.get_block(1).gx.shape_dur)
    ok, errors = seq_dedup.check_timing()
    assert ok, errors


def test_calculate_kspace_numpy_scalar_args():
    # Numpy scalars are accepted for trajectory_delay and gradient_offset
    seq = pp.Sequence()
    seq.add_block(pp.make_trapezoid('x', area=1000, duration=1e-3))
    seq.add_block(pp.make_delay(1e-3))

    expected = seq.calculate_kspace(trajectory_delay=0, gradient_offset=0)
    actual = seq.calculate_kspace(trajectory_delay=np.int64(0), gradient_offset=np.int32(0))
    for a, b in zip(actual, expected, strict=True):
        if isinstance(a, np.ndarray):
            np.testing.assert_allclose(a, b)
        else:
            assert a == b


@pytest.mark.parametrize('path_type', [str, Path])
def test_from_file_matches_read(tmp_path, path_type):
    original = pp.Sequence()
    original.set_definition('Name', 'from_file_test')
    original.add_block(pp.make_trapezoid('x', area=1000))
    original.add_block(pp.make_delay(1e-3))
    path = tmp_path / 'test.seq'
    original.write(str(path))

    system = pp.Opts(B0=2.89)
    expected = pp.Sequence(system=system, use_block_cache=False)
    expected.read(str(path), remove_duplicates=False)
    actual = pp.Sequence.from_file(path_type(path), system=system, use_block_cache=False, remove_duplicates=False)

    assert actual.system is system
    assert not actual.use_block_cache
    assert actual.definitions == expected.definitions
    assert list(actual.block_events) == list(expected.block_events)
    for block_index in expected.block_events:
        assert actual.get_block(block_index) == Approx(expected.get_block(block_index))


# Main Sequence test class
# Note that pytest creates a new instance of the TestSequence class for each
# test. To prevent calling seq_func() over and over, we assign it as a class
# variable, and by using parametrize with scope='class' the order of the tests
# is per seq_func instead of per test.
@pytest.mark.parametrize('seq_func', sequence_zoo, scope='class')
class TestSequence:
    # Base test that just runs the sequence function and keeps the result
    # for the next tests.
    def test_sequence(self, seq_func):
        # Reset TestSequence.seq in case seq_func throws an exception (the
        # other tests will still run, but will result in AttributeErrors)
        TestSequence.seq = None
        TestSequence.seq = seq_func()

    # This "test" rewrites the expected .seq output files when SAVE_EXPECTED is
    # set in the environment variables.
    # E.g. in a unix-based system, run: SAVE_EXPECTED=1 pytest test_sequence.py
    @pytest.mark.skipif(not os.environ.get('SAVE_EXPECTED'), reason='Only save sequence files when requested')
    def test_save_expected(self, seq_func):
        seq_name = str(seq_func.__name__)
        TestSequence.seq.write(expected_output_path / (seq_name + '.seq'))

    # Test sequence.plot() method
    def test_plot(self, seq_func):
        if seq_func.__name__ in ['seq1', 'seq2', 'seq3', 'seq4', 'seq5']:
            with patch('matplotlib.pyplot.show'):
                TestSequence.seq.plot()
                TestSequence.seq.plot(show_blocks=True)
                TestSequence.seq.plot(time_range=(0, 1e-3))
                TestSequence.seq.plot(time_disp='ms')
                TestSequence.seq.plot(grad_disp='mT/m')
                plt.close('all')

    # Test sequence.test_report() method
    def test_test_report(self, seq_func):
        if seq_func.__name__ in seq_examples or seq_func.__name__ in [
            'seq2',
            'seq3',
            'seq4',
            'seq5',
            'seq6',
            'seq_rf_shim',
        ]:
            report = TestSequence.seq.test_report()
            assert isinstance(report, str), 'test_report() did not return a string'
            assert len(report) > 0, 'test_report() returned an empty string'

    # Test sequence.test_report_dict() method
    def test_test_report_dict(self, seq_func):
        if seq_func.__name__ in seq_examples or seq_func.__name__ in [
            'seq2',
            'seq3',
            'seq4',
            'seq5',
            'seq6',
            'seq_rf_shim',
        ]:
            data = TestSequence.seq.test_report_dict()

            # Check return type
            assert isinstance(data, dict), 'test_report_dict() did not return a dict'

            # Check required keys exist
            required_keys = [
                'num_blocks',
                'event_count',
                'duration',
                'TE',
                'TR',
                'flip_angles_deg',
                'unique_k_positions',
                'max_gradient',
                'max_slew_rate',
                'timing_ok',
                'timing_error_report',
            ]
            for key in required_keys:
                assert key in data, f'test_report_dict() missing required key: {key}'

            # Check event_count structure
            assert isinstance(data['event_count'], dict), 'event_count should be a dict'
            for event_key in ['rf', 'gx', 'gy', 'gz', 'adc', 'delay']:
                assert event_key in data['event_count'], f'event_count missing key: {event_key}'

            # Check max_gradient structure
            assert isinstance(data['max_gradient'], dict), 'max_gradient should be a dict'
            for grad_key in ['per_channel_Hz_m', 'per_channel_mT_m', 'absolute_Hz_m', 'absolute_mT_m']:
                assert grad_key in data['max_gradient'], f'max_gradient missing key: {grad_key}'

            # Check max_slew_rate structure
            assert isinstance(data['max_slew_rate'], dict), 'max_slew_rate should be a dict'
            for slew_key in ['per_channel_Hz_m_s', 'per_channel_T_m_s', 'absolute_Hz_m_s', 'absolute_T_m_s']:
                assert slew_key in data['max_slew_rate'], f'max_slew_rate missing key: {slew_key}'

            # Check types of key values
            assert isinstance(data['num_blocks'], int), 'num_blocks should be an int'
            assert isinstance(data['duration'], (int, float)), 'duration should be numeric'
            assert isinstance(data['timing_ok'], bool), 'timing_ok should be a bool'
            assert isinstance(data['timing_error_report'], list), 'timing_error_report should be a list'

    # Test whether the sequence is the approximately the same after writing a .seq
    # file and reading it back in.
    def test_writeread(self, seq_func, tmp_path, compare_seq_file):
        seq_name = str(seq_func.__name__)
        output_filename = tmp_path / (seq_name + '.seq')

        seq = TestSequence.seq

        # Write sequence to file
        seq.write(output_filename)

        # Check if written sequence file matches expected sequence file
        compare_seq_file(output_filename, expected_output_path / (seq_name + '.seq'))

        # Read written sequence file back in
        seq2 = pp.Sequence(system=seq.system)
        seq2.read(output_filename)

        # Clean up written sequence file
        output_filename.unlink()

        # Test that the signature is described in the same way after write and after read
        assert seq.signature_file == 'text'
        assert (seq2.signature_type, seq2.signature_file) == (seq.signature_type, seq.signature_file)

        # Test for approximate equality of all blocks
        assert list(seq2.block_events.keys()) == list(seq.block_events.keys()), 'Sequence block IDs are not identical'
        for block_counter in seq.block_events:
            block_orig = seq.get_block(block_counter)
            block_compare = seq2.get_block(block_counter)

            # if hasattr(block_orig, 'rf') and hasattr(block_orig.rf, 'use'):
            #     from copy import deepcopy

            #     block_orig = deepcopy(block_orig)
            #     block_orig.rf.use = 'undefined'

            assert block_compare == Approx(block_orig, abs=1e-5, rel=1e-5), f'Block {block_counter} does not match'

        # Test for approximate equality of all gradient waveforms
        for a, b, channel in zip(seq2.get_gradients(), seq.get_gradients(), ['x', 'y', 'z'], strict=False):
            if a is None and b is None:
                continue
            assert a is not None and b is not None

            # TODO: C[0] is slope of gradient, on the order of max_slew? So expect abs rounding errors in range of 1e2?
            assert a.x == Approx(b.x, abs=1e-5, rel=1e-5), (
                f'Time axis of gradient waveform for channel {channel} does not match'
            )
            assert a.c[0] == Approx(b.c[0], abs=1e2, rel=1e-3), (
                f'First-order coefficients of piecewise-polynomial gradient waveform for channel {channel} do not match'
            )
            # Rotation quaternions are stored with %g precision in the .seq file, which slightly
            # amplifies rounding differences in the rotated (physical) gradient waveforms
            c1_rel = 1e-4 if seq_func.__name__ in ['write_radial_gre_rot'] else 1e-5
            assert a.c[1] == Approx(b.c[1], abs=1e-5, rel=c1_rel), (
                f'Zero-order coefficients of piecewise-polynomial gradient waveform for channel {channel} do not match'
            )

        # Restore RF use for k-space calculation
        for block_counter in seq.block_events:
            block_orig = seq.get_block(block_counter)
            # if hasattr(block_orig, 'rf') and hasattr(block_orig.rf, 'use'):
            #     block_compare = seq2.get_block(block_counter)
            #     block_compare.rf.use = block_orig.rf.use

        # Test for approximate equality of kspace calculation
        assert seq2.calculate_kspace(output_as_dict=True) == Approx(
            seq.calculate_kspace(output_as_dict=True), abs=1e-1, nan_ok=True
        )

        # Test whether labels are the same
        labels_seq = seq.evaluate_labels(evolution='blocks')
        labels_seq2 = seq2.evaluate_labels(evolution='blocks')

        assert labels_seq.keys() == labels_seq2.keys(), 'Sequences do not contain the same set of labels'

        for label in labels_seq:
            assert (labels_seq[label] == labels_seq2[label]).all(), f'Label {label} does not match'

    def test_writeread_no_signature(self, seq_func, tmp_path):
        seq_name = str(seq_func.__name__)
        output_filename = tmp_path / (seq_name + '.seq')

        seq = TestSequence.seq

        # Write sequence to file
        seq.write(output_filename, create_signature=False)

        # Read written sequence file back in
        seq2 = pp.Sequence(system=seq.system)
        seq2.read(output_filename)

        # Clean up written sequence file
        output_filename.unlink()

        assert len(seq2.block_events) == len(seq.block_events)

    def test_writeread_v141(self, seq_func, tmp_path):
        # soft delays (seq6, write_gre_label_softdelay), oversampled gradients (seq_oversampled_grad)
        # and the rotation extension (write_radial_gre_rot) are not supported in v141
        if seq_func.__name__ not in [
            'seq6',
            'write_gre_label_softdelay',
            'seq_oversampled_grad',
            'write_radial_gre_rot',
            'seq_rf_shim',
        ]:
            seq_name = str(seq_func.__name__)
            output_filename = tmp_path / (seq_name + '.seq')

            seq = TestSequence.seq

            # Write sequence to file
            seq.write(output_filename, v141_compat=True)

            # Read written sequence file back in
            seq2 = pp.Sequence(system=seq.system)
            seq2.read(output_filename)

            # Clean up written sequence file
            output_filename.unlink()

            # Test for approximate equality of all blocks
            assert list(seq2.block_events.keys()) == list(seq.block_events.keys()), (
                'Sequence block IDs are not identical'
            )
            for block_counter in seq.block_events:
                block_orig = seq.get_block(block_counter)
                block_compare = seq2.get_block(block_counter)

                if hasattr(block_orig, 'rf') and hasattr(block_orig.rf, 'use'):
                    block_compare.rf.use = block_orig.rf.use

                assert block_compare == Approx(block_orig, abs=1e-5, rel=1e-5), f'Block {block_counter} does not match'

            # Test for approximate equality of all gradient waveforms
            for a, b, channel in zip(seq2.get_gradients(), seq.get_gradients(), ['x', 'y', 'z'], strict=False):
                if a is None and b is None:
                    continue
                assert a is not None and b is not None

                # TODO: C[0] is slope of gradient, on the order of max_slew? So expect abs rounding errors in range of 1e2?
                assert a.x == Approx(b.x, abs=1e-5, rel=1e-5), (
                    f'Time axis of gradient waveform for channel {channel} does not match'
                )
                assert a.c[0] == Approx(b.c[0], abs=1e2, rel=1e-3), (
                    f'First-order coefficients of piecewise-polynomial gradient waveform for channel {channel} do not match'
                )
                assert a.c[1] == Approx(b.c[1], abs=1e-5, rel=1e-5), (
                    f'Zero-order coefficients of piecewise-polynomial gradient waveform for channel {channel} do not match'
                )

            # Restore RF use for k-space calculation
            for block_counter in seq.block_events:
                block_orig = seq.get_block(block_counter)
                if hasattr(block_orig, 'rf') and hasattr(block_orig.rf, 'use'):
                    block_compare = seq2.get_block(block_counter)
                    block_compare.rf.use = block_orig.rf.use
                    if seq_func.__name__ == 'write_ute':
                        # Bug in make_sinc_pulse: it allows to specify center_pos,
                        # but the argument does not affect pulse shape, only the
                        # 'center' attribute
                        block_compare.rf.center = block_orig.rf.center

            # Test for approximate equality of kspace calculation
            assert seq2.calculate_kspace(output_as_dict=True) == Approx(
                seq.calculate_kspace(output_as_dict=True), abs=1e-1, nan_ok=True
            )

            # Test whether labels are the same
            labels_seq = seq.evaluate_labels(evolution='blocks')
            labels_seq2 = seq2.evaluate_labels(evolution='blocks')

            assert labels_seq.keys() == labels_seq2.keys(), 'Sequences do not contain the same set of labels'

            for label in labels_seq:
                assert (labels_seq[label] == labels_seq2[label]).all(), f'Label {label} does not match'

    def test_recreate(self, seq_func):  # noqa: ARG002
        seq = TestSequence.seq

        # Insert blocks from sequence into a new sequence
        seq2 = pp.Sequence(system=seq.system)
        for b in seq.block_events:
            seq2.add_block(seq.get_block(b))

        # Test for approximate equality of all blocks
        assert list(seq2.block_events.keys()) == list(seq.block_events.keys()), 'Sequence block IDs are not identical'
        for block_counter in seq.block_events:
            assert seq2.get_block(block_counter) == Approx(seq.get_block(block_counter), abs=1e-9, rel=1e-9), (
                f'Block {block_counter} does not match'
            )

        # Test for approximate equality of all gradient waveforms
        for a, b, channel in zip(seq2.get_gradients(), seq.get_gradients(), ['x', 'y', 'z'], strict=False):
            if a is None and b is None:
                continue
            assert a is not None and b is not None

            assert a.x == Approx(b.x, abs=1e-9, rel=1e-9), (
                f'Time axis of gradient waveform for channel {channel} does not match'
            )
            assert a.c[0] == Approx(b.c[0], abs=1e-9, rel=1e-9), (
                f'First-order coefficients of piecewise-polynomial gradient waveform for channel {channel} do not match'
            )
            assert a.c[1] == Approx(b.c[1], abs=1e-9, rel=1e-9), (
                f'Zero-order coefficients of piecewise-polynomial gradient waveform for channel {channel} do not match'
            )

        # Test for approximate equality of kspace calculation
        assert seq2.calculate_kspace(output_as_dict=True) == Approx(
            seq.calculate_kspace(output_as_dict=True), abs=1e-6, nan_ok=True
        )

        # Test whether labels are the same
        labels_seq = seq.evaluate_labels(evolution='blocks')
        labels_seq2 = seq2.evaluate_labels(evolution='blocks')

        assert labels_seq.keys() == labels_seq2.keys(), 'Sequences do not contain the same set of labels'

        for label in labels_seq:
            assert (labels_seq[label] == labels_seq2[label]).all(), f'Label {label} does not match'
