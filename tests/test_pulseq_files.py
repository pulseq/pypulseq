"""Tests for reading and writing Pulseq files with mr1's own reader and writer."""

import math
import re
import warnings
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pypulseq as pp
import pytest
import torch
from mr2.data import Rotation

import mr1.seq as ms
from mr1.seq import Block, Label, Sequence
from mr1.seq.pulseq import PulseqError, format_sequence, parse
from tests.helper import assert_same_sequence
from tests.sequences import bssfp, epi, flash, tse

SYSTEM = ms.Opts(max_grad=30, grad_unit='mT/m', max_slew=120, slew_unit='T/m/s', rf_dead_time=100e-6,
                 rf_ringdown_time=30e-6, adc_dead_time=10e-6)  # fmt: skip
SYSTEM_5US = ms.Opts(grad_raster_time=5e-6, block_duration_raster=5e-6)
CORPUS = Path(__file__).parents[1] / 'reference' / 'pulseq-readers' / 'pf_test-seqs'


def everything() -> Sequence:
    """Build a sequence with every kind of event and extension mr1 writes."""
    seq = Sequence(system=SYSTEM)
    rf, gz, gzr = ms.make_sinc_pulse(math.pi / 2, duration=2e-3, slice_thickness=5e-3, return_gz=True, system=SYSTEM)
    seq.add_block(rf, gz, ms.make_trigger('physio1', duration=1e-3, system=SYSTEM), ms.make_rf_shim([1, 0.5j]))
    seq.add_block(gzr, ms.make_label('LIN', 3), ms.make_label('NAV', 1))
    spiral = 2e5 * torch.sin(torch.linspace(0, math.pi, 101))
    adc = ms.make_adc(100, duration=1e-3, delay=10e-6, freq_ppm=1.0, phase_ppm=0.5, system=SYSTEM,
                      phase_modulation=torch.linspace(0, 1, 100))  # fmt: skip
    seq.add_block(ms.make_arbitrary_grad('x', spiral, system=SYSTEM), adc, ms.make_label('LIN', 2, 'INC'))
    seq.add_block(ms.make_arbitrary_grad('y', spiral[::2].contiguous(), oversampling=True, system=SYSTEM))
    seq.add_block(ms.make_extended_trapezoid('z', [0, 1e5, 1e5, 0], [0, 1e-4, 5e-4, 6e-4], system=SYSTEM))
    seq.add_block(ms.make_soft_delay('TE', default_duration=2e-3))
    rotation = Rotation.from_euler('xyz', torch.tensor([0.1, 0.2, 0.3], dtype=torch.float64))
    seq.add_block(ms.make_trapezoid('x', area=200.0, duration=1e-3, system=SYSTEM), rotation)
    seq.add_block(ms.make_arbitrary_rf(np.hanning(150) * np.exp(0.2j * np.arange(150)), 0.3, dwell=2e-6, system=SYSTEM))
    seq.add_block(ms.make_trigger('osc0', duration=1e-4, system=SYSTEM), ms.make_delay(1e-3))
    seq.definitions['FOV'] = [0.2, 0.2, 0.005]
    seq.definitions['Name'] = 'everything'
    return seq


def test_roundtrip_keeps_everything(tmp_path: Path) -> None:
    seq = everything()
    seq.write(tmp_path / 'everything.seq')
    loaded = Sequence.read(tmp_path / 'everything.seq', larmor_frequency=123e6)
    assert len(loaded) == len(seq) and loaded.definitions['Name'] == 'everything'
    torch.testing.assert_close(torch.stack([b.duration for b in loaded]), torch.stack([b.duration for b in seq]))
    assert loaded[1].labels == (Label('LIN', 3), Label('NAV', 1)) and loaded[2].labels == (Label('LIN', 2, 'INC'),)
    assert loaded[0].triggers[0].channel == 'physio1' and loaded[8].triggers[0].kind == 'output'
    assert loaded[5].soft_delay is not None and loaded[5].soft_delay.hint == 'TE'
    torch.testing.assert_close(loaded[6].rotation.as_matrix(), seq[6].rotation.as_matrix(), atol=1e-8, rtol=0)
    torch.testing.assert_close(loaded[0].rf_shim.weights, seq[0].rf_shim.weights, atol=1e-8, rtol=0)
    for a, b in zip(seq, loaded, strict=True):
        assert [getattr(a, s) is None for s in ('rf', 'gx', 'gy', 'gz', 'adc')] == [
            getattr(b, s) is None for s in ('rf', 'gx', 'gy', 'gz', 'adc')
        ]
    torch.testing.assert_close(loaded[0].rf.signal, seq[0].rf.signal, atol=1e-3 * float(seq[0].rf.amplitude), rtol=0)
    torch.testing.assert_close(loaded[7].rf.sample_times, seq[7].rf.sample_times)
    torch.testing.assert_close(loaded[2].adc.phase_modulation, seq[2].adc.phase_modulation)
    seq.larmor_frequency = 123e6
    torch.testing.assert_close(loaded.calculate_kspace().k_adc, seq.calculate_kspace().k_adc, atol=1e-3, rtol=1e-5)
    assert format_sequence(loaded) == format_sequence(Sequence.read(tmp_path / 'everything.seq'))  # stable


def test_pypulseq_reads_our_files(tmp_path: Path) -> None:
    seq = everything()
    seq.blocks = [b for b in seq.blocks if b.rotation is None]  # pypulseq cannot read rotations
    seq.blocks[0] = seq.blocks[0].replace(rf_shim=None)  # nor RF shims (pypulseq 1.5.0)
    seq.write(tmp_path / 'ours.seq')
    theirs = pp.Sequence()
    theirs.read(str(tmp_path / 'ours.seq'))
    np.testing.assert_allclose(list(theirs.block_durations.values()), [float(b.duration) for b in seq])
    np.testing.assert_allclose(theirs.calculate_kspace()[0], seq.calculate_kspace().k_adc.numpy(), atol=1e-2)


@pytest.mark.parametrize('builder', [flash, bssfp, tse, epi])
def test_builders_roundtrip(builder: Callable[..., Sequence], tmp_path: Path) -> None:
    built = builder(16)
    built.write(tmp_path / 'built.seq')
    loaded = Sequence.read(tmp_path / 'built.seq')
    assert_same_sequence(built, loaded)
    assert built.definitions.items() <= {k: list(v) if np.ndim(v) else v for k, v in loaded.definitions.items()}.items()
    theirs = pp.Sequence()
    theirs.read(str(tmp_path / 'built.seq'))
    np.testing.assert_allclose(theirs.calculate_kspace()[0], built.calculate_kspace().k_adc.numpy(), atol=1e-2)


CORPUS_FILES = sorted(
    f for f in CORPUS.glob('**/*.seq') if re.search(r'major\s+1\s+minor\s+[45]\b', f.read_text(errors='ignore'))
) if CORPUS.exists() else []  # fmt: skip


@pytest.mark.skipif(not CORPUS_FILES, reason='the pulseq-frame/test-seqs corpus is not checked out')
@pytest.mark.parametrize('path', CORPUS_FILES, ids=[f.name for f in CORPUS_FILES])
def test_corpus_matches_pypulseq(path: Path) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        seq = Sequence.read(path)
        theirs = pp.Sequence()
        try:
            theirs.read(str(path))
        except ValueError:
            assert 'rot3d' in path.name  # pypulseq cannot read the rotation extension
            assert any(b.rotation is not None for b in seq)
            return
    np.testing.assert_allclose(float(seq.duration), sum(theirs.block_durations.values()), atol=1e-6)
    # pypulseq counts 1.4 pulses (use 'undefined') as excitations, also refocusing ones; ssTSE: pypulseq draws
    # gradients through empty blocks.
    refocusing = any(b.rf is not None and b.rf.use == 'undefined' and b.rf.flip_angle > 1.8 for b in seq)
    if len(seq) < 10000 and path.name != 'ssTSE.seq' and not refocusing:
        k, expected = seq.calculate_kspace().k_adc.numpy(), theirs.calculate_kspace()[0]
        np.testing.assert_allclose(k, expected, atol=1e-5 * np.abs(expected).max())


HEADER = (
    '[VERSION]\nmajor 1\nminor 5\nrevision 0\n\n[DEFINITIONS]\nAdcRasterTime 1e-07\nBlockDurationRaster 1e-05\n'
    'GradientRasterTime 1e-05\nRadiofrequencyRasterTime 1e-06\n\n'
)
USE_SHAPE_1 = '[GRADIENTS]\n1 1000 0 0 1 0 0\n[BLOCKS]\n1 10 0 1 0 0 0 0\n'


@pytest.mark.parametrize(
    ('body', 'match'),
    [
        ('[BLOCKS]\n1 10 0 0 0 0 0 0\n', None),
        ('[BLOCKS]\n1 10 0 0 0 0 0\n', 'line 13: expected 8 fields'),
        ('[BLOCKS]\n1 10 0 1 0 0 0 0\n', 'line 13: gradient 1 does not exist'),
        ('[BLOCKS]\n1 10.5 0 0 0 0 0 0\n', 'block duration must be an integer'),
        ('[TRAP]\n1 1000 10 10 10 0\n[GRADIENTS]\n1 1000 0 0 1 0 0\n', 'share the IDs'),
        ('[TRAP]\n1 1000 10 10 10 0\n1 2000 10 10 10 0\n', r'\[TRAP\] ID 1 appears twice'),
        ('[GRADIENTS]\n1 1000 0 0 7 0 0\n[BLOCKS]\n1 10 0 1 0 0 0 0\n', 'shape 7 does not exist'),
        (USE_SHAPE_1 + '[SHAPES]\nshape_id 1\nnum_samples 5\n0 0 9\n', 'more than 5 samples'),
        (USE_SHAPE_1 + '[SHAPES]\nshape_id 1\nnum_samples 5\n1 1 -1\n', 'invalid run count'),
        (USE_SHAPE_1 + '[SHAPES]\nshape_id 1\nnum_samples 0\n', 'at least one sample'),
        (
            USE_SHAPE_1.replace('1 0 0\n[B', '1 -2 0\n[B') + '[SHAPES]\nshape_id 1\nnum_samples 3\n1 1 1\n',
            'invalid time shape ID -2',
        ),
        ('[EXTENSIONS]\n1 1 1 2\n2 1 1 1\nextension LABELSET 1\n1 3 LIN\n[BLOCKS]\n1 10 0 0 0 0 0 1\n', 'cycle'),
        ('[RF]\n1 100 1 1 -1 0 0 0 0 0 0 u\n', None),  # unused rows are not checked
    ],
)
def test_invalid_files_name_the_line(body: str, match: str | None) -> None:
    if match is None:
        parse(HEADER + body)
        return
    with pytest.raises(PulseqError, match=match):
        _ = parse(HEADER + body).duration


def test_versions_rasters_and_signature() -> None:
    with pytest.raises(PulseqError, match=r'only 1\.4 and 1\.5'):
        parse(HEADER.replace('minor 5', 'minor 3'))
    with pytest.raises(PulseqError, match='lack the rasters'):
        parse(HEADER.replace('AdcRasterTime 1e-07\n', ''))
    with pytest.raises(PulseqError, match='unknown extensions'):
        parse(HEADER.replace('[DEFINITIONS]\n', '[DEFINITIONS]\nRequiredExtensions FANCY\n'))
    text = format_sequence(flash(8))
    parse(text)  # a valid signature: no warning
    with pytest.warns(UserWarning, match='signature'):
        parse(text.replace('[BLOCKS]\n1 ', '[BLOCKS]\n 1 ').replace('major 1', 'major  1'))


def test_writing_checks_rasters() -> None:
    seq = Sequence([Block.from_events(min_duration=1.5e-5)])
    with pytest.raises(ValueError, match='block duration raster'):
        format_sequence(seq)
    gradient = ms.make_trapezoid('x', area=10.0, duration=1e-3)
    gradient.delay = torch.tensor(1.5e-6, dtype=torch.float64)
    with pytest.raises(ValueError, match='whole number of microseconds'):
        format_sequence(Sequence([Block.from_events(gradient, min_duration=2e-3)]))


def test_definitions_keep_their_precision() -> None:
    seq = Sequence([Block.from_events(min_duration=1e-3)], system=SYSTEM)
    seq.definitions['TE'] = torch.tensor(2.5e-3, dtype=torch.float64)  # a 0-d tensor, as scripts compute it
    seq.definitions['FOV'] = [0.256, 0.256, 0.003]
    text = format_sequence(seq)
    assert 'BlockDurationRaster 1e-05\n' in text and 'TE 0.0025\n' in text and 'FOV 0.256 0.256 0.003\n' in text


def test_shape_compression_keeps_close_values() -> None:
    """Shape compression does not collide consecutive derivatives under :.9g formatting."""
    phase = np.cumsum([0.0, 100.0, 100.0000001, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    seq_shape = Sequence([Block.from_events(ms.make_adc(len(phase), dwell=1e-5, phase_modulation=phase))])
    loaded_shape = parse(format_sequence(seq_shape))
    assert loaded_shape[0].adc is not None and loaded_shape[0].adc.phase_modulation is not None
    np.testing.assert_allclose(loaded_shape[0].adc.phase_modulation.numpy(), phase, atol=1e-5)


def test_rf_with_its_own_dwell_roundtrip() -> None:
    """RF with dwell != rf_raster_time preserves duration and flip angle across round-trip."""
    rf = ms.make_arbitrary_rf(np.ones(10), math.pi / 2, dwell=10e-6)
    loaded_rf = parse(format_sequence(Sequence([Block.from_events(rf)])))[0].rf
    assert loaded_rf is not None and loaded_rf.time is None and float(loaded_rf.dwell) == pytest.approx(10e-6)
    assert float(loaded_rf.duration) == pytest.approx(100e-6)
    assert float(loaded_rf.flip_angle) == pytest.approx(math.pi / 2, rel=1e-5)


def test_soft_delays_roundtrip() -> None:
    """Soft delays keep default_duration (even < 10 us), work with apply_soft_delay, and reject hint/ID conflicts."""
    seq_sd = Sequence([Block.from_events(ms.make_soft_delay('TE', default_duration=5e-6))], system=SYSTEM_5US)
    loaded_sd = parse(format_sequence(seq_sd))
    assert loaded_sd[0].soft_delay is not None
    assert float(loaded_sd[0].soft_delay.default_duration) == pytest.approx(5e-6)
    assert loaded_sd.check_timing() == []
    loaded_sd.apply_soft_delay(TE=15e-6)
    assert float(loaded_sd.duration) == pytest.approx(15e-6)
    conflict = Sequence(
        [Block.from_events(ms.make_soft_delay('TE', num_id=0)), Block.from_events(ms.make_soft_delay('TE', num_id=1))]
    )
    assert any(e.field == 'num_id' for e in conflict.check_timing())
    with pytest.raises(ValueError, match='conflicting num_ids'):
        format_sequence(conflict)
    numbered = Sequence(
        [Block.from_events(ms.make_soft_delay('TE')), Block.from_events(ms.make_soft_delay('TR', num_id=0))]
    )
    numbers = {b.soft_delay.hint: b.soft_delay.num_id for b in parse(format_sequence(numbered))}
    assert numbers['TR'] == 0 and numbers['TE'] == 1  # the lowest free number


def test_custom_rasters_roundtrip() -> None:
    """The rasters of a file are read into the definitions, so check_timing passes; read gradients carry channels."""
    g5 = ms.make_trapezoid('x', area=1.0, duration=55e-6, rise_time=15e-6, system=SYSTEM_5US)
    loaded_g5 = parse(format_sequence(Sequence([Block.from_events(g5)], system=SYSTEM_5US)))
    assert loaded_g5.check_timing() == []
    assert loaded_g5[0].gx is not None and loaded_g5[0].gx.channel == 'x'
    assert len(ms.rotate(loaded_g5[0].gx, angle=0.5, axis='z', system=SYSTEM_5US)) == 2


def test_required_extensions() -> None:
    """RequiredExtensions list on write and empty definition on read."""
    seq_rot = Sequence([Block.from_events(ms.make_trapezoid('x', area=10.0, duration=1e-3), ms.make_rotation(phi=0.3))])
    seq_rot.definitions['RequiredExtensions'] = ['ROTATIONS']
    text_rot = format_sequence(seq_rot)
    assert 'RequiredExtensions ROTATIONS\n' in text_rot
    assert parse(text_rot)[0].rotation is not None
    empty_def = (
        HEADER.replace('[DEFINITIONS]\n', '[DEFINITIONS]\nRequiredExtensions\n') + '[BLOCKS]\n1 10 0 0 0 0 0 0\n'
    )
    assert parse(empty_def).definitions['RequiredExtensions'] == ''


def test_v14_extended_trapezoid_first_and_last() -> None:
    """Pulseq 1.4 extended trapezoid gets first/last from waveform endpoints."""
    v14 = (
        '[VERSION]\nmajor 1\nminor 4\nrevision 1\n\n[DEFINITIONS]\nAdcRasterTime 1e-07\nBlockDurationRaster 1e-05\n'
        'GradientRasterTime 1e-05\nRadiofrequencyRasterTime 1e-06\n\n[BLOCKS]\n1 2 0 1 0 0 0 0\n\n'
        '[GRADIENTS]\n1 1000 1 2 0\n\n[SHAPES]\nshape_id 1\nnum_samples 2\n1.0\n0.0\n\n'
        'shape_id 2\nnum_samples 2\n0\n2\n'
    )
    loaded_v14 = parse(v14)
    assert loaded_v14[0].gx is not None
    assert float(loaded_v14[0].gx.first) == pytest.approx(1000.0) and float(loaded_v14[0].gx.last) == pytest.approx(0.0)


def test_v14_gradient_reused_after_a_different_gradient() -> None:
    """In Pulseq 1.4, `first` follows the previous gradient on the axis, also for a gradient used before."""
    text = (
        '[VERSION]\nmajor 1\nminor 4\nrevision 1\n\n[DEFINITIONS]\nAdcRasterTime 1e-07\nBlockDurationRaster 1e-05\n'
        'GradientRasterTime 1e-05\nRadiofrequencyRasterTime 1e-06\n\n'
        '[BLOCKS]\n1 2 0 1 0 0 0 0\n2 2 0 2 0 0 0 0\n3 2 0 1 0 0 0 0\n\n'
        '[GRADIENTS]\n1 1000 1 0 0\n2 1000 2 0 0\n\n'
        '[SHAPES]\nshape_id 1\nnum_samples 2\n0.5\n1\n\nshape_id 2\nnum_samples 2\n1\n1\n'
    )
    seq = parse(text)
    assert [float(block.gx.first) for block in seq] == pytest.approx([0.0, 1250.0, 1000.0])
    assert [float(block.gx.last) for block in seq] == pytest.approx([1250.0, 1000.0, 1250.0])


def test_one_sample_rf_roundtrip() -> None:
    """A one-sample pulse with a dwell other than the RF raster keeps its duration and flip angle."""
    rf = ms.make_arbitrary_rf(torch.ones(1), math.pi / 2, dwell=1e-5, system=SYSTEM)
    (loaded,) = parse(format_sequence(Sequence([Block.from_events(rf)], system=SYSTEM)))
    assert loaded.rf is not None and loaded.rf.time is None
    torch.testing.assert_close(loaded.rf.duration, rf.duration)
    torch.testing.assert_close(loaded.rf.flip_angle, rf.flip_angle)


def test_writer_refuses_values_an_interpreter_would_misread() -> None:
    """Soft-delay offsets and factors and ADC dwell times, which Pulseq stores as integers."""

    def soft(**fields: object) -> Sequence:
        return Sequence([Block(soft_delay=ms.make_soft_delay('te', default_duration=1e-3).replace(**fields))])

    assert 'DELAYS' in format_sequence(soft(factor=2.0, offset=-5e-6))
    for fields, match in (
        ({'factor': 0.5}, 'factor'),
        ({'factor': 0.0}, 'factor'),
        ({'offset': 2.5e-7}, 'offset'),
        ({'hint': 'echo time'}, 'hint'),
        ({'hint': 'x' * 32}, 'hint'),
    ):
        with pytest.raises(ValueError, match=match):
            format_sequence(soft(**fields))
    adc = ms.make_adc(10, dwell=2e-6)
    with pytest.raises(ValueError, match='dwell'):
        format_sequence(Sequence([Block(adc=adc.replace(dwell=2e-6 + 5e-10), min_duration=1e-4)]))
    triggers = (ms.make_trigger('physio1', duration=1e-4), ms.make_trigger('osc0', duration=1e-4))
    assert len(parse(format_sequence(Sequence([Block(triggers=triggers)])))[0].triggers) == 2  # the format allows it


def test_writer_updates_a_total_duration() -> None:
    seq = Sequence([Block(min_duration=1e-3)] * 3)
    seq.definitions['TotalDuration'] = 1.0  # e.g. from a file that was then shortened
    assert parse(format_sequence(seq)).definitions['TotalDuration'] == pytest.approx(3e-3)
    assert 'TotalDuration' not in parse(format_sequence(Sequence([Block(min_duration=1e-3)]))).definitions


def test_reader_refuses_events_that_do_not_fit_the_block() -> None:
    text = format_sequence(Sequence([Block(gx=ms.make_trapezoid('x', area=100.0, duration=1e-3))]))
    shortened = re.sub(r'(\[BLOCKS\]\n(?:#.*\n)*1 )100 ', r'\g<1>50 ', text)
    assert shortened != text
    with warnings.catch_warnings(), pytest.raises(PulseqError, match='after the block duration'):
        warnings.simplefilter('ignore')  # the signature no longer matches
        parse(shortened)
    trigger = ms.make_trigger('physio1', duration=5e-4)
    soft = ms.make_soft_delay('TE', default_duration=5e-4)
    text = format_sequence(Sequence([Block(soft_delay=soft, triggers=(trigger,))]))
    for ticks, match in (('10', 'after the block duration'), ('-10', 'negative')):
        changed = re.sub(r'(\[BLOCKS\]\n(?:#.*\n)*1 )50 ', rf'\g<1>{ticks} ', text)
        assert changed != text
        with warnings.catch_warnings(), pytest.raises(PulseqError, match=match):
            warnings.simplefilter('ignore')
            parse(changed)


def test_gradient_dwell_and_the_file_raster() -> None:
    oversampled = ms.make_arbitrary_grad('x', [0.0, 2e4, 4e4, 2e4, 0.0], first=0.0, last=0.0, oversampling=True)
    assert float(oversampled.dwell) == pytest.approx(5e-6)  # half the gradient raster
    loaded = parse(format_sequence(Sequence([Block(gx=oversampled)])))[0].gx
    assert isinstance(loaded, ms.ArbitraryGradient) and loaded.oversampled
    assert float(loaded.dwell) == pytest.approx(5e-6)
    slow = oversampled.replace(oversampled=False, dwell=torch.tensor(2e-5, dtype=torch.float64))
    with pytest.raises(ValueError, match='not the file raster'):
        format_sequence(Sequence([Block(gx=slow)]))
