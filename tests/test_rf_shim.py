from pathlib import Path

import numpy as np
import pypulseq as pp
import pytest


# Basic sequence with rf shim
@pytest.fixture
def create_test_data():
    seq = pp.Sequence()
    rf = pp.make_block_pulse(flip_angle=0.5 * np.pi, duration=1e-3)

    # Generate rf shim pattern for an 8ch transmit coil
    n_tx_channels = 8
    phases = np.arange(n_tx_channels, dtype=float) / n_tx_channels * 2 * np.pi
    amplitudes = np.ones(n_tx_channels, dtype=float)

    # Shims
    shim_vec = amplitudes * np.exp(1j * phases)

    seq.add_block(rf, pp.make_rf_shim(shim_vec))

    return seq, shim_vec


def test_roundtrip_shim(create_test_data, tmp_path):
    seq, expected = create_test_data

    # Create a temporary file path using tmp_path
    filename = tmp_path / 'test_sequence.seq'

    # Write the sequence to file
    seq.write(str(filename))

    # Read the sequence back
    seq_loaded = pp.Sequence(system=seq.system)
    seq_loaded.read(filename)

    # Extract shim vectors from the loaded sequence
    loaded_shims = []
    for block_counter in seq_loaded.block_events:
        block = seq_loaded.get_block(block_counter)
        if block.rf_shim is not None:
            loaded_shims.append(block.rf_shim.shim_vector)

    # There should be one shim in this test
    assert len(loaded_shims) == 1

    # Compare loaded shim with original shim (magnitudes and phases are written with 6 significant digits)
    np.testing.assert_allclose(loaded_shims[0], expected, atol=1e-5)


def test_get_block_without_shim():
    seq = pp.Sequence()
    seq.add_block(pp.make_block_pulse(flip_angle=0.5 * np.pi, duration=1e-3))

    assert seq.get_block(1).rf_shim is None


def test_multiple_shims_per_block_raise():
    seq = pp.Sequence()
    rf = pp.make_block_pulse(flip_angle=0.5 * np.pi, duration=1e-3)

    with pytest.raises(RuntimeError, match='Only one RF shim extension is allowed per block'):
        seq.add_block(rf, pp.make_rf_shim([1, 1j]), pp.make_rf_shim([1, -1j]))


def test_shim_without_rf_warns():
    seq = pp.Sequence()

    with pytest.warns(UserWarning, match='contains no RF event') as record:
        seq.add_block(pp.make_delay(1e-3), pp.make_rf_shim([1, 1j]))

    assert Path(record[0].filename).samefile(__file__)


def test_write_v141_raises_before_writing(create_test_data, tmp_path):
    seq, _ = create_test_data
    filename = tmp_path / 'test_sequence.seq'

    with pytest.raises(RuntimeError, match=r'not supported by the file format v1\.4\.1'):
        seq.write(filename, v141_compat=True)

    assert not filename.exists()


def test_read_shim_data_as_float(create_test_data, tmp_path):
    seq, _ = create_test_data
    filename = tmp_path / 'test_sequence.seq'
    seq.write(filename)

    seq_loaded = pp.Sequence(system=seq.system)
    seq_loaded.read(filename)

    # Magnitudes of 1 and phases of 0 are written as '1' and '0' but must be read back as floats
    for data in seq_loaded.rf_shim_library.data.values():
        assert all(type(d) is float for d in data)


def test_read_invalid_shim_data_raises(create_test_data, tmp_path):
    seq, _ = create_test_data
    filename = tmp_path / 'test_sequence.seq'
    seq.write(filename)

    # Corrupt the channel count of the first RF shim entry
    lines = filename.read_text().splitlines(keepends=True)
    idx = next(i for i, line in enumerate(lines) if line.startswith('extension RF_SHIMS')) + 1
    lines[idx] = lines[idx].replace(' 8 ', ' 7 ', 1)
    filename.write_text(''.join(lines))

    with pytest.raises(ValueError, match='Error reading RF shim extension data'):
        pp.Sequence().read(filename)
