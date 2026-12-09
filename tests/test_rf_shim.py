from pathlib import Path

import numpy as np
import pypulseq as pp
import pytest
from pypulseq.Sequence.block import get_block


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


@pytest.mark.parametrize(
    'shim_input',
    [
        [1, 1j, -1],
        (1, 1j, -1),
        np.array([1, 1j, -1]),
        np.array([[1, 1j, -1]]),
        np.array([[1], [1j], [-1]]),
    ],
)
def test_make_rf_shim_returns_1d_complex(shim_input):
    rf_shim = pp.make_rf_shim(shim_input)

    assert rf_shim.type == 'rf_shim'
    assert rf_shim.shim_vector.shape == (3,)
    assert rf_shim.shim_vector.dtype == complex
    np.testing.assert_array_equal(rf_shim.shim_vector, [1, 1j, -1])


@pytest.mark.parametrize('shim_input', [[], np.ones((2, 2))])
def test_make_rf_shim_invalid_input_raises(shim_input):
    with pytest.raises(ValueError, match='shim_vec'):
        pp.make_rf_shim(shim_input)


def test_identical_shims_share_library_entry():
    seq = pp.Sequence()
    rf = pp.make_block_pulse(flip_angle=0.5 * np.pi, duration=1e-3)

    seq.add_block(rf, pp.make_rf_shim([1, 1j]))
    seq.add_block(rf, pp.make_rf_shim([1, 1j]))
    seq.add_block(rf, pp.make_rf_shim([1, -1j]))

    assert len(seq.rf_shim_library.data) == 2


def test_get_block_add_ids():
    seq = pp.Sequence()
    rf = pp.make_block_pulse(flip_angle=0.5 * np.pi, duration=1e-3)

    seq.add_block(rf, pp.make_rf_shim([1, 1j]))
    seq.add_block(rf, pp.make_rf_shim([1, -1j]))
    seq.add_block(rf, pp.make_rf_shim([1, 1j]))

    ids = [get_block(seq, i, add_IDs=True).rf_shim.id for i in seq.block_events]
    assert ids == [1, 2, 1]

    # An event with ID is reused as-is when added to a block
    shim_with_id = get_block(seq, 2, add_IDs=True).rf_shim
    seq.add_block(rf, shim_with_id)
    assert len(seq.rf_shim_library.data) == 2
    assert get_block(seq, 4, add_IDs=True).rf_shim.id == 2


def test_write_shim_section(tmp_path):
    seq = pp.Sequence()
    rf = pp.make_block_pulse(flip_angle=0.5 * np.pi, duration=1e-3)
    seq.add_block(rf, pp.make_rf_shim([1, 0.5 * np.exp(1j * np.pi / 3)]))
    seq.add_block(rf, pp.make_rf_shim([1, 1j]))

    filename = tmp_path / 'test_sequence.seq'
    seq.write(filename)
    text = filename.read_text()

    expected = (
        '# Extension specification for RF shimming:\n'
        '# id num_chan magn_c1 phase_c1 magn_c2 phase_c2 ...\n'
        'extension RF_SHIMS 1\n'
        '1 2 1 0 0.5 1.0472\n'
        '2 2 1 0 1 1.5708\n'
        '\n'
    )
    assert expected in text
