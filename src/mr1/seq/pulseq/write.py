"""Writing Pulseq 1.5 files.

Events and shapes become library rows, one per distinct value (as pypulseq and MATLAB do);
labels, triggers, soft delays, rotations and RF shims become extensions. The file is signed with MD5.
"""

from __future__ import annotations

import hashlib
import math
import numbers
from collections.abc import Iterable
from os import PathLike
from pathlib import Path
from typing import Any

import numpy as np
import torch

from mr1.seq.analysis import effective_system, soft_delay_numbers
from mr1.seq.events import ADC, RF, TRIGGER_CHANNELS, ArbitraryGradient, TrapezoidGradient, to_float
from mr1.seq.pulseq.format import EXTENSIONS, RASTERS, USE_LETTERS
from mr1.seq.pulseq.shapes import compress
from mr1.seq.rotation import rotation_to_quaternion
from mr1.seq.sequence import Block, Sequence
from mr1.seq.timing import Timing

_LETTERS = {name: letter for letter, name in USE_LETTERS.items()}
_EXTENSION_IDS = {name: i for i, name in enumerate(EXTENSIONS, start=1)}


def _number(value: float) -> str:
    return f'{value:.9g}'


def _microseconds(value: torch.Tensor | float, what: str) -> int:
    """Time in integer microseconds, as the file stores delays and trapezoid times."""
    us = to_float(value) * 1e6
    if abs(us - round(us)) > 1e-3:
        raise ValueError(f'{what} {to_float(value)} s is not a whole number of microseconds')
    return round(us)


def _integer(value: torch.Tensor | float, what: str) -> int:
    """Get a number that the file stores as an integer."""
    exact = to_float(value)
    if abs(exact - round(exact)) > 1e-6:
        raise ValueError(f'{what} {exact} is not an integer')
    return round(exact)


class _Writer:
    def __init__(self, seq: Sequence) -> None:
        self.blocks = seq.blocks
        self.definitions: dict[str, Any] = dict(seq.definitions)
        if 'TotalDuration' in self.definitions:  # e.g. from a read file: the duration that is written
            self.definitions['TotalDuration'] = to_float(seq.duration)
        system = effective_system(seq)
        if system.rasters is None:
            raise ValueError('A Pulseq file needs raster times; snap the sequence to them first: seq.snap(system)')
        for name, attribute in RASTERS.items():
            self.definitions[name] = to_float(getattr(system, attribute))
        self.grad_raster, self.rf_raster, self.adc_raster, self.block_raster = (
            to_float(self.definitions[name]) for name in RASTERS
        )
        self.shapes: dict[tuple, int] = {}
        self.shape_ids: dict[bytes, int] = {}  # by sample values
        self.rf: dict[tuple, int] = {}
        self.adc: dict[tuple, int] = {}
        self.gradients: dict[tuple, int] = {}  # one ID space for [GRADIENTS] and [TRAP]: rows tagged 'g' or 't'
        self.extension_tables: dict[str, dict[tuple, int]] = {}
        self.extension_lists: dict[tuple, int] = {}
        self.event_ids: dict[int, int] = {}  # by id(object), so shared objects are converted once
        self.soft_delay_numbers, conflicts = soft_delay_numbers(seq)
        if conflicts:
            raise ValueError(str(conflicts[0]))

    def shape(self, values: torch.Tensor) -> int:
        samples = values.detach().cpu().to(torch.float64)
        key = samples.numpy().tobytes()  # snapshots repeat shapes: compress each distinct one once
        if key not in self.shape_ids:
            row = (len(samples), compress(samples))
            self.shape_ids[key] = self.shapes.setdefault(row, len(self.shapes) + 1)
        return self.shape_ids[key]

    def rf_id(self, rf: RF) -> int:
        if id(rf) in self.event_ids:
            return self.event_ids[id(rf)]
        signal = rf.signal.detach().cpu().to(torch.complex128)
        amplitude = to_float(signal.abs().max())
        magnitude_id = self.shape(signal.abs() / amplitude if amplitude else signal.abs())
        phase_id = self.shape(torch.remainder(signal.angle() / (2 * math.pi), 1.0))
        if rf.time is not None:
            time_id = self.shape(rf.time.detach().cpu() / self.rf_raster)
        elif math.isclose(to_float(rf.dwell), self.rf_raster):
            time_id = 0
        else:  # samples every dwell, each held for one dwell: explicit times at the centers
            time_id = self.shape(rf.sample_times.detach().cpu() / self.rf_raster)
        row = (
            _number(amplitude), magnitude_id, phase_id, time_id, _number(to_float(rf.center) * 1e6),
            _microseconds(rf.delay, 'The RF delay'), _number(to_float(rf.freq_ppm)), _number(to_float(rf.phase_ppm)),
            _number(to_float(rf.freq_offset)), _number(to_float(rf.phase_offset)), _LETTERS[rf.use],
        )  # fmt: skip
        self.event_ids[id(rf)] = self.rf.setdefault(row, len(self.rf) + 1)
        return self.event_ids[id(rf)]

    def gradient_id(self, grad: TrapezoidGradient | ArbitraryGradient) -> int:
        if id(grad) in self.event_ids:
            return self.event_ids[id(grad)]
        if isinstance(grad, TrapezoidGradient):
            times = (grad.rise_time, grad.flat_time, grad.fall_time, grad.delay)
            row: tuple = (
                't',
                _number(to_float(grad.amplitude)),
                *(_microseconds(t, 'A trapezoid time') for t in times),
            )
        else:
            waveform = grad.waveform.detach().cpu().to(torch.float64)
            amplitude = to_float(waveform.abs().max())
            shape_id = self.shape(waveform / amplitude if amplitude else waveform)
            if grad.time is not None:
                time_id = self.shape(grad.time.detach().cpu() / self.grad_raster)
            elif math.isclose(to_float(grad.dwell) * (2 if grad.oversampled else 1), self.grad_raster):
                time_id = -1 if grad.oversampled else 0
            else:
                spacing = 'half the file raster' if grad.oversampled else 'the file raster'
                raise ValueError(
                    f'A gradient dwell of {to_float(grad.dwell)} s is not {spacing}; snap it to the raster'
                )
            row = (
                'g', _number(amplitude), _number(to_float(grad.first)), _number(to_float(grad.last)), shape_id, time_id,
                _microseconds(grad.delay, 'A gradient delay'),
            )  # fmt: skip
        self.event_ids[id(grad)] = self.gradients.setdefault(row, len(self.gradients) + 1)
        return self.event_ids[id(grad)]

    def adc_id(self, adc: ADC) -> int:
        if id(adc) in self.event_ids:
            return self.event_ids[id(adc)]
        modulation = adc.phase_modulation
        row = (
            adc.num_samples, _integer(to_float(adc.dwell) * 1e9, 'The ADC dwell [ns]'),
            _microseconds(adc.delay, 'The ADC delay'),
            _number(to_float(adc.freq_ppm)), _number(to_float(adc.phase_ppm)), _number(to_float(adc.freq_offset)),
            _number(to_float(adc.phase_offset)), self.shape(modulation) if modulation is not None else 0,
        )  # fmt: skip
        self.event_ids[id(adc)] = self.adc.setdefault(row, len(self.adc) + 1)
        return self.event_ids[id(adc)]

    def extension(self, name: str, row: tuple) -> tuple[str, int]:
        table = self.extension_tables.setdefault(name, {})
        return name, table.setdefault(row, len(table) + 1)

    def extension_list(self, block: Block) -> int:
        entries: list[tuple[str, int]] = []
        for label in block.labels:
            entries.append(
                self.extension('LABELSET' if label.operation == 'SET' else 'LABELINC', (label.value, label.label))
            )
        for trigger in block.triggers:
            kind = 1 if trigger.kind == 'output' else 2
            channels = TRIGGER_CHANNELS[trigger.kind]
            if trigger.channel not in channels:
                raise ValueError(f'The {trigger.kind} trigger channel {trigger.channel!r} is not one of {channels}')
            row = (kind, channels.index(trigger.channel) + 1, _microseconds(trigger.delay, 'A trigger delay'),
                   _microseconds(trigger.duration, 'A trigger duration'))  # fmt: skip
            entries.append(self.extension('TRIGGERS', row))
        if (soft := block.soft_delay) is not None:
            if not soft.hint or len(soft.hint.encode()) > 31 or any(c.isspace() for c in soft.hint):
                raise ValueError(f'A soft delay hint has 1 to 31 bytes (UTF-8) and no white space, got {soft.hint!r}')
            if (factor := _integer(soft.factor, 'A soft delay factor')) == 0:
                raise ValueError('A soft delay factor cannot be 0')
            offset = _microseconds(soft.offset, 'A soft delay offset')
            if (number := self.soft_delay_numbers[soft.hint]) < 0:
                raise ValueError(f'A soft delay number is not negative, got {number}')
            entries.append(self.extension('DELAYS', (number, offset, factor, soft.hint)))
        if block.rotation is not None:
            entries.append(
                self.extension(
                    'ROTATIONS', tuple(_number(q + 0.0) for q in rotation_to_quaternion(block.rotation))
                )  # no -0
            )
        if block.rf_shim is not None:
            weights = block.rf_shim.weights.detach().cpu().to(torch.complex128)
            weights = torch.complex(weights.real + 0.0, weights.imag + 0.0)  # no -0: the phase of -1 is π
            pairs = torch.stack((weights.abs(), weights.angle()), 1).flatten().tolist()  # as MATLAB: phase in (-π, π]
            entries.append(self.extension('RF_SHIMS', (len(weights), *(_number(v) for v in pairs))))
        list_id = 0
        for name, ref in reversed(entries):  # linked list, terminated by 0
            list_id = self.extension_lists.setdefault(
                (_EXTENSION_IDS[name], ref, list_id), len(self.extension_lists) + 1
            )
        return list_id


def _definition(value: object) -> str:
    if isinstance(value, str):
        return value
    if isinstance(value, torch.Tensor):
        value = value.detach().cpu().to(torch.float64).reshape(-1).tolist()
    elif isinstance(value, np.ndarray | numbers.Number):
        value = np.asarray(value, dtype=np.float64).reshape(-1).tolist()
    if not isinstance(value, Iterable):
        raise TypeError(f'A definition is a string, a number or numbers, got {value!r}')
    return ' '.join(v if isinstance(v, str) else _number(to_float(v)) for v in value)


def _section(comments: list[str], header: str, rows: Iterable[tuple[int, tuple]]) -> list[str]:
    """Format a table: comments, the header and one line per row (ID first), or nothing without rows."""
    lines = [' '.join(str(v) for v in (row_id, *row)) for row_id, row in rows]
    return [*comments, header, *lines, ''] if lines else []


def format_sequence(seq: Sequence) -> str:
    """Write a sequence as the text of a Pulseq 1.5 file, see `write`."""
    writer = _Writer(seq)
    durations = Timing(seq).duration.detach().cpu().tolist()  # validated: finite and nonnegative
    block_rows = []
    for number, (block, duration) in enumerate(zip(seq.blocks, durations, strict=True), start=1):
        ticks = duration / writer.block_raster
        if abs(ticks - round(ticks)) > 1e-6:
            raise ValueError(f'Block {number - 1} lasts {duration} s, not a whole number of block duration rasters')
        ids = (
            writer.rf_id(block.rf) if block.rf is not None else 0,
            *(writer.gradient_id(g) if g is not None else 0 for g in (block.gx, block.gy, block.gz)),
            writer.adc_id(block.adc) if block.adc is not None else 0,
            writer.extension_list(block),
        )
        block_rows.append((number, round(ticks), *ids))
    definitions = writer.definitions
    if 'ROTATIONS' in writer.extension_tables:  # RF shims are optional for interpreters, as in MATLAB Pulseq
        req_raw = definitions.get('RequiredExtensions', '')
        required = (
            req_raw.split()
            if isinstance(req_raw, str)
            else [str(x) for x in req_raw]
            if isinstance(req_raw, Iterable)
            else [str(req_raw)]
        )
        definitions['RequiredExtensions'] = ' '.join(dict.fromkeys([*required, 'ROTATIONS']))

    out = ['# Pulseq sequence file', '# Created by mr1', '', '[VERSION]', 'major 1', 'minor 5']
    revision = int(any(name in writer.extension_tables for name in ('ROTATIONS', 'RF_SHIMS')))  # new in 1.5.1
    out += [f'revision {revision}', '']
    out += ['[DEFINITIONS]', *(f'{key} {_definition(value)}' for key, value in sorted(definitions.items())), '']
    out += _section(['# NUM DUR RF  GX  GY  GZ  ADC  EXT'], '[BLOCKS]', [(row[0], row[1:]) for row in block_rows])
    out += _section(
        [
            '# id amplitude mag_id phase_id time_shape_id center delay freqPPM phasePPM freq phase use',
            '# ..        Hz     ..       ..            ..     us    us     ppm  rad/MHz   Hz   rad  ..',
        ],
        '[RF]',
        ((row_id, row) for row, row_id in writer.rf.items()),
    )
    gradients = [(row_id, row) for row, row_id in writer.gradients.items()]
    out += _section(
        ['# id amplitude first last amp_shape_id time_shape_id delay', '# ..      Hz/m  Hz/m Hz/m  ..  ..  us'],
        '[GRADIENTS]',
        [(row_id, row[1:]) for row_id, row in gradients if row[0] == 'g'],
    )
    out += _section(
        ['# id amplitude rise flat fall delay', '# ..      Hz/m   us   us   us    us'],
        '[TRAP]',
        [(row_id, row[1:]) for row_id, row in gradients if row[0] == 't'],
    )
    out += _section(
        [
            '# id num dwell delay freqPPM phasePPM freq phase phase_id',
            '# ..  ..    ns    us  ppm  rad/MHz  Hz  rad  ..',
        ],
        '[ADC]',
        ((row_id, row) for row, row_id in writer.adc.items()),
    )
    out += _section(
        ['# id type ref next_id'],
        '[EXTENSIONS]',
        ((row_id, row) for row, row_id in writer.extension_lists.items()),
    )
    for name, comment in EXTENSIONS.items():
        if name in writer.extension_tables:
            rows = ((row_id, row) for row, row_id in writer.extension_tables[name].items())
            out += _section([comment], f'extension {name} {_EXTENSION_IDS[name]}', rows)
    if writer.shapes:
        out += ['# Sequence Shapes', '[SHAPES]', '']
        for (count, values), shape_id in writer.shapes.items():
            out += [f'shape_id {shape_id}', f'num_samples {count}', *values, '']
    text = '\n'.join(out) + '\n'
    signature = hashlib.md5(text.encode()).hexdigest()
    return (
        text + f'\n[SIGNATURE]\n# MD5 of the text before the newline before [SIGNATURE]\nType md5\nHash {signature}\n'
    )


def write(seq: Sequence, path: str | PathLike) -> None:
    """Write a sequence as a Pulseq 1.5 file.

    The rasters come from ``seq.system``, else from the definitions, else the defaults of
    `mr1.seq.Opts`; block durations and event times must lie on them. Distinct values become
    one library row each; rotations and RF shims are written as the ROTATIONS and RF_SHIMS
    extensions (version 1.5.1).
    Labels are written as operations, as stored on the blocks.

    Parameters
    ----------
    seq
        The sequence; tensors are detached.
    path
        Path of the file; ``.seq`` is appended if missing.
    """
    path = Path(path)
    if path.suffix != '.seq':
        path = path.with_suffix(path.suffix + '.seq')
    path.write_text(format_sequence(seq), newline='\n')
