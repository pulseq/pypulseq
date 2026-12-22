"""Tests for the write_seq module"""

import hashlib

import numpy as np
import pypulseq as pp
import pytest


@pytest.mark.parametrize('v141_compat', [False, True])
def test_write_seq_line_endings_and_signature(tmp_path, v141_compat):
    seq = pp.Sequence()
    seq.add_block(pp.make_trapezoid('x', area=1000))
    seq.add_block(pp.make_delay(1e-3))
    seq.add_block(pp.make_trapezoid('y', area=-500), pp.make_adc(num_samples=50, duration=1e-3))

    file_name = tmp_path / 'test.seq'
    md5 = seq.write(file_name, v141_compat=v141_compat)

    content = file_name.read_bytes()
    # .seq files must be byte-identical across platforms: LF only, never CRLF
    assert b'\r' not in content

    # The signature hash must match the md5 of the file content up to (and excluding) the
    # newline preceding [SIGNATURE], as documented in the file itself.
    body, signature = content.split(b'\n[SIGNATURE]\n')
    assert hashlib.md5(body).hexdigest() == md5
    assert f'Hash {md5}'.encode() in signature


@pytest.mark.parametrize(
    'definition_value,expected_substring,v141_compat',
    [
        (np.int64(64), 'Nx 64', False),
        (np.int64(64), 'Nx 64', True),
        ([np.int64(64), np.int32(32)], 'Nx 64 32', False),
    ],
)
def test_write_definitions_numpy_scalars(tmp_path, definition_value, expected_substring, v141_compat):
    # Numpy scalars are accepted in sequence definitions
    seq = pp.Sequence()
    seq.add_block(pp.make_trapezoid('x', area=1000))
    seq.set_definition('Nx', definition_value)

    file_name = tmp_path / 'test.seq'
    seq.write(file_name, v141_compat=v141_compat)

    assert expected_substring in file_name.read_text()


def test_adc_phase_modulation_shape_is_remapped_when_duplicate_shapes_are_removed(tmp_path):
    # The second RF magnitude differs from the first below the shape precision, so writing merges the two shapes
    # and renumbers the shapes after them, including the ADC phase modulation
    n = 50
    signal = np.sinc(np.linspace(-2, 2, n))
    phase_modulation = np.linspace(0, 1, n)
    seq = pp.Sequence()
    seq.add_block(pp.make_arbitrary_rf(signal, np.pi / 2, dwell=1e-5))
    seq.add_block(pp.make_arbitrary_rf(signal * (1 + 1e-12), np.pi / 2, dwell=1e-5))
    seq.add_block(pp.make_adc(n, dwell=1e-5, phase_modulation=phase_modulation))
    path = tmp_path / 'phase_modulation.seq'
    seq.write(str(path))
    seq2 = pp.Sequence()
    seq2.read(str(path))
    np.testing.assert_allclose(seq2.get_block(3).adc.phase_modulation, phase_modulation, atol=1e-6)
