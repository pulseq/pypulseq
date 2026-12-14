"""Reading Pulseq files, versions 1.4 and 1.5.

The file is split into sections first, keeping line numbers, so that errors point at the line.
Events with the same ID become one object shared by the blocks that play them.
"""

from __future__ import annotations

import dataclasses
import hashlib
import importlib
import io
import math
import re
from dataclasses import dataclass
from os import PathLike
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal
from unittest import mock

import torch

from mr1._warn import warn
from mr1.seq.definitions import Definitions
from mr1.seq.events import (
    ADC,
    EPS,
    GRADIENT_SLOTS,
    LABEL_COUNTERS,
    LABEL_FLAGS,
    RF,
    TRIGGER_CHANNELS,
    ArbitraryGradient,
    Gradient,
    Label,
    RFShim,
    SoftDelay,
    TrapezoidGradient,
    Trigger,
    as_float64,
    peak_center,
)
from mr1.seq.pulseq.format import EXTENSIONS, RASTERS, USE_LETTERS
from mr1.seq.pulseq.shapes import decompress
from mr1.seq.rotation import quaternion_to_rotation
from mr1.seq.sequence import Block, Sequence

if TYPE_CHECKING:
    import pypulseq

# Columns of each table, per minor version.
_COLUMNS = {
    4: {'BLOCKS': 8, 'RF': 8, 'GRADIENTS': 5, 'TRAP': 6, 'ADC': 6},
    5: {'BLOCKS': 8, 'RF': 12, 'GRADIENTS': 7, 'TRAP': 6, 'ADC': 9},
}


class PulseqError(ValueError):
    """An invalid Pulseq file; the message names the line."""


@dataclass
class _Line:
    number: int
    tokens: list[str]

    def error(self, message: str) -> PulseqError:
        return PulseqError(f'line {self.number}: {message}')

    def numbers(self, count: int | None = None, start: int = 0, total: int | None = None) -> list[float]:
        if total is not None:
            if len(self.tokens) != total:
                raise self.error(f'expected {total} fields, got {len(self.tokens)}')
            tokens = self.tokens[start : start + (count if count is not None else total - start)]
        else:
            tokens = self.tokens[start:]
            if count is not None and len(tokens) != count:
                raise self.error(f'expected {count + start} fields, got {len(self.tokens)}')
        try:
            values = [float(t) for t in tokens]
        except ValueError:
            raise self.error(f'expected numbers, got {" ".join(tokens)!r}') from None
        if not all(math.isfinite(v) for v in values):
            raise self.error('numbers must be finite')
        return values

    def integer(self, value: float, what: str) -> int:
        if value != math.floor(value):
            raise self.error(f'{what} must be an integer, got {value}')
        return int(value)


class _Reader:
    def __init__(self, text: str) -> None:
        self.sections: dict[str, list[_Line]] = {}
        self.extension_tables: dict[int, tuple[str, list[_Line]]] = {}
        self.raw_shapes: dict[int, tuple[_Line, int, list[float]]] = {}
        self.signature: dict[str, str] = {}
        self._split(text)

        version = {line.tokens[0]: line for line in self.sections.get('VERSION', [])}
        if 'major' not in version or 'minor' not in version:
            raise PulseqError('the file has no [VERSION] section with major and minor version')
        major = version['major'].integer(version['major'].numbers(1, start=1)[0], 'the major version')
        self.minor = version['minor'].integer(version['minor'].numbers(1, start=1)[0], 'the minor version')
        if major != 1 or self.minor not in _COLUMNS:
            raise PulseqError(f'Pulseq {major}.{self.minor} is not supported, only 1.4 and 1.5')

        self.definitions = self._definitions()
        missing = [name for name in RASTERS if name not in self.definitions]
        if missing:
            raise PulseqError(f'the definitions lack the rasters {missing}')
        rasters = {
            attr: r
            for name, attr in RASTERS.items()
            if isinstance(r := self.definitions[name], float) and math.isfinite(r) and r > 0
        }
        if len(rasters) != len(RASTERS):
            raise PulseqError(f'the rasters {tuple(RASTERS)} must be positive numbers')
        self.grad_raster = rasters['grad_raster_time']
        self.rf_raster = rasters['rf_raster_time']
        self.block_raster = rasters['block_duration_raster']

        req_raw = self.definitions.get('RequiredExtensions', '')
        required = (
            req_raw.split()
            if isinstance(req_raw, str)
            else [str(x) for x in req_raw]
            if isinstance(req_raw, list)
            else []
        )
        unknown = sorted(set(required) - EXTENSIONS.keys())
        if unknown:
            raise PulseqError(f'the file requires the unknown extensions {unknown}')

        self.shapes: dict[int, torch.Tensor] = {}
        self.tables: dict[str, dict[int, tuple[_Line, list[float]]]] = {}
        for section, columns in _COLUMNS[self.minor].items():
            if section == 'BLOCKS':
                continue
            text_cols = int(section == 'RF' and self.minor == 5)
            rows: dict[int, tuple[_Line, list[float]]] = {}
            for line in self.sections.get(section, []):
                values = line.numbers(columns - text_cols, total=columns)
                row_id = line.integer(values[0], 'the ID')
                if row_id <= 0:
                    raise line.error(f'IDs must be positive, got {row_id}')
                if row_id in rows:
                    raise line.error(f'[{section}] ID {row_id} appears twice')
                rows[row_id] = (line, values[1:])
            self.tables[section] = rows

        shared = set(self.tables['GRADIENTS']) & set(self.tables['TRAP'])
        if shared:
            raise PulseqError(f'[GRADIENTS] and [TRAP] share the IDs {sorted(shared)}')
        self.rfs: dict[int, RF] = {}
        self.gradients: dict[tuple[int, str], Gradient] = {}
        self.adcs: dict[int, ADC] = {}

    def _split(self, text: str) -> None:
        current: list[_Line] | None = None
        name = ''
        shape: tuple[_Line, int, int | None, list[float]] | None = None  # header line, id, num_samples, values

        def finish_shape() -> None:
            nonlocal shape
            if shape is not None:
                line, shape_id, count, values = shape
                if count is None:
                    raise line.error(f'shape {shape_id} has no num_samples')
                self.raw_shapes[shape_id] = (line, count, values)
                shape = None

        for number, raw in enumerate(text.splitlines(), start=1):
            stripped = raw.strip()
            if not stripped or stripped[0] == '#':
                continue
            if stripped[0] == '[' and stripped[-1] == ']' and re.fullmatch(r'\[[A-Z_]+\]', stripped):
                finish_shape()
                name = stripped[1:-1]
                if name in self.sections:
                    raise _Line(number, [stripped]).error(f'section [{name}] appears twice')
                current = self.sections.setdefault(name, [])
                continue
            tokens = stripped.split()
            line = _Line(number, tokens)
            if current is None:
                raise line.error('content before the first section')
            if name == 'EXTENSIONS' and tokens[0] == 'extension':
                if len(tokens) != 3:
                    raise line.error('expected "extension NAME ID"')
                type_id = line.integer(line.numbers(1, start=2)[0], 'the extension ID')
                if type_id in self.extension_tables:
                    raise line.error(f'extension ID {type_id} is defined twice')
                table: list[_Line] = []
                self.extension_tables[type_id] = (tokens[1], table)
                current = table
                continue
            if name == 'SHAPES':
                if tokens[0] == 'shape_id':
                    finish_shape()
                    shape_id = line.integer(line.numbers(1, start=1)[0], 'the shape ID')
                    if shape_id in self.raw_shapes:
                        raise line.error(f'shape {shape_id} is defined twice')
                    shape = (line, shape_id, None, [])
                elif shape is None:
                    raise line.error('shape samples without a shape_id')
                elif tokens[0] == 'num_samples':
                    num_samples = line.integer(line.numbers(1, start=1)[0], 'num_samples')
                    if num_samples < 1:
                        raise line.error('a shape needs at least one sample')
                    shape = (shape[0], shape[1], num_samples, shape[3])
                else:
                    shape[3].extend(line.numbers())
                continue
            if name == 'SIGNATURE':
                if len(tokens) == 2:
                    self.signature[tokens[0]] = tokens[1]
                continue
            current.append(line)
        finish_shape()

    def _definitions(self) -> Definitions:
        definitions: dict[str, Any] = {}
        for line in self.sections.get('DEFINITIONS', []):
            key, values = line.tokens[0], line.tokens[1:]
            if key in definitions:
                warn(f'Pulseq definition {key} appears twice (line {line.number}); the last one counts')
            if not values:
                definitions[key] = ''
                continue
            try:
                numbers = [float(v) for v in values]
                definitions[key] = numbers[0] if len(numbers) == 1 else numbers
            except ValueError:
                definitions[key] = ' '.join(values)
        return Definitions(**definitions)

    def shape(self, shape_id: int, line: _Line, scale: float = 1.0) -> torch.Tensor:
        if shape_id not in self.shapes:
            if shape_id not in self.raw_shapes:
                raise line.error(f'shape {shape_id} does not exist')
            header, count, values = self.raw_shapes[shape_id]
            try:
                self.shapes[shape_id] = decompress(values, count, f'shape {shape_id}')
            except ValueError as error:
                raise header.error(str(error)) from None
        raw = self.shapes[shape_id]
        return raw if scale == 1.0 else raw * scale

    def rf(self, rf_id: int, block_line: _Line) -> RF:
        if rf_id in self.rfs:
            return self.rfs[rf_id]
        if rf_id not in self.tables['RF']:
            raise block_line.error(f'RF {rf_id} does not exist')
        line, row = self.tables['RF'][rf_id]
        if self.minor == 5:
            amplitude, mag_id, phase_id, time_id, center, delay, freq_ppm, phase_ppm, freq, phase = row
            use = line.tokens[-1]
            if use not in USE_LETTERS:
                raise line.error(f'unknown RF use {use!r}')
        else:
            amplitude, mag_id, phase_id, time_id, delay, freq, phase = row
            center, freq_ppm, phase_ppm, use = math.nan, 0.0, 0.0, 'u'
        time_id = line.integer(time_id, 'the time shape ID')
        if time_id < 0:
            raise line.error('RF pulses have no oversampled time shape (-1)')
        magnitude = self.shape(line.integer(mag_id, 'the magnitude shape ID'), line)
        phase_shape = self.shape(line.integer(phase_id, 'the phase shape ID'), line, 2 * math.pi)
        time = self.shape(time_id, line, self.rf_raster) if time_id else None
        if time is not None and len(time) != len(magnitude):
            raise line.error('the time shape and the magnitude shape differ in length')
        if len(phase_shape) != len(magnitude):
            raise line.error('the phase shape and the magnitude shape differ in length')
        dwell = self.rf_raster
        if time is not None:
            step = float(time[1] - time[0]) if len(time) >= 2 else 2 * float(time[0])  # one sample: at its center
            if step > 0 and torch.allclose(
                time, (torch.arange(len(time), dtype=torch.float64) + 0.5) * step, atol=EPS, rtol=0
            ):
                time, dwell = None, step
        signal = amplitude * torch.polar(magnitude, phase_shape)
        if math.isnan(center):  # 1.4: the middle of the samples at the peak, as MATLAB
            times = time if time is not None else (torch.arange(len(signal), dtype=torch.float64) + 0.5) * dwell
            center = float(peak_center(magnitude, times)) * 1e6
        rf = RF(
            signal=signal,
            center=as_float64(center * 1e-6),
            time=time,
            dwell=as_float64(dwell),
            delay=as_float64(line.integer(delay, 'the delay') * 1e-6),
            freq_ppm=as_float64(freq_ppm),
            phase_ppm=as_float64(phase_ppm),
            freq_offset=as_float64(freq),
            phase_offset=as_float64(phase),
            use=USE_LETTERS[use],
        )
        self.rfs[rf_id] = rf
        return rf

    def gradient(self, grad_id: int, channel: str, block_line: _Line) -> Gradient:
        key = (grad_id, channel)
        if key in self.gradients:
            return self.gradients[key]
        if grad_id in self.tables['TRAP']:
            line, (amplitude, *times) = self.tables['TRAP'][grad_id]
            rise, flat, fall, delay = (line.integer(t, 'a trapezoid time') * 1e-6 for t in times)
            gradient: Gradient = TrapezoidGradient(
                as_float64(amplitude),
                as_float64(rise),
                as_float64(flat),
                as_float64(fall),
                delay=as_float64(delay),
                channel=channel,
            )
        elif grad_id in self.tables['GRADIENTS']:
            line, row = self.tables['GRADIENTS'][grad_id]
            if self.minor == 5:
                amplitude, first, last, shape_id, time_id, delay = row
            else:
                (amplitude, shape_id, time_id, delay), first, last = row, math.nan, math.nan
            time_id = line.integer(time_id, 'the time shape ID')
            if time_id < -1:
                raise line.error(f'invalid time shape ID {time_id}')
            waveform = self.shape(line.integer(shape_id, 'the shape ID'), line, amplitude)
            if time_id == -1 and len(waveform) % 2 == 0:
                raise line.error('an oversampled gradient needs an odd number of samples')
            time = self.shape(time_id, line, self.grad_raster) if time_id > 0 else None
            if time is not None and (len(time) != len(waveform) or bool((time.diff() < 0).any())):
                raise line.error('the time shape must match the waveform and must not decrease')
            gradient = ArbitraryGradient(
                waveform,
                as_float64(first),
                as_float64(last),
                time=time,
                oversampled=time_id == -1,
                dwell=as_float64(self.grad_raster / 2 if time_id == -1 else self.grad_raster),
                delay=as_float64(line.integer(delay, 'the delay') * 1e-6),
                channel=channel,
            )
        else:
            raise block_line.error(f'gradient {grad_id} does not exist')
        self.gradients[key] = gradient
        return gradient

    def adc(self, adc_id: int, block_line: _Line) -> ADC:
        if adc_id in self.adcs:
            return self.adcs[adc_id]
        if adc_id not in self.tables['ADC']:
            raise block_line.error(f'ADC {adc_id} does not exist')
        line, row = self.tables['ADC'][adc_id]
        if self.minor == 5:
            num, dwell, delay, freq_ppm, phase_ppm, freq, phase, phase_id = row
        else:
            (num, dwell, delay, freq, phase), freq_ppm, phase_ppm, phase_id = row, 0.0, 0.0, 0.0
        phase_id = line.integer(phase_id, 'the phase shape ID')
        modulation = self.shape(phase_id, line) if phase_id else None
        num_samples = line.integer(num, 'the number of samples')
        if modulation is not None and len(modulation) != num_samples:
            raise line.error('the phase modulation needs one value per sample')
        adc = ADC(
            num_samples=num_samples,
            dwell=as_float64(dwell * 1e-9),
            delay=as_float64(line.integer(delay, 'the delay') * 1e-6),
            freq_ppm=as_float64(freq_ppm),
            phase_ppm=as_float64(phase_ppm),
            freq_offset=as_float64(freq),
            phase_offset=as_float64(phase),
            phase_modulation=modulation,
        )
        self.adcs[adc_id] = adc
        return adc

    def extensions(self) -> dict[int, list[tuple[str, object]]]:
        """Get the extension objects of each extension list ID, as (name, object)."""
        tables: dict[str, dict[int, object]] = {}
        names: dict[int, str] = {}
        for type_id, (name, lines) in self.extension_tables.items():
            names[type_id] = name
            if name not in EXTENSIONS:
                warn(f'Pulseq extension {name} is not supported and is ignored')
                continue
            tables[name] = {}
            for line in lines:
                row_id = line.integer(line.numbers(1, total=len(line.tokens))[0], 'the ID')
                if row_id in tables[name]:
                    raise line.error(f'{name} ID {row_id} appears twice')
                tables[name][row_id] = self._extension(name, line)
        lists: dict[int, tuple[_Line, list[float]]] = {}
        for line in self.sections.get('EXTENSIONS', []):
            values = line.numbers(4)
            list_id = line.integer(values[0], 'the ID')
            if list_id in lists:
                raise line.error(f'[EXTENSIONS] ID {list_id} appears twice')
            lists[list_id] = (line, values[1:])
        result: dict[int, list[tuple[str, object]]] = {}
        for list_id in lists:
            chain, seen, current = [], set(), list_id
            while current:
                if current in seen:
                    raise lists[list_id][0].error(f'the extension list {list_id} has a cycle')
                seen.add(current)
                if current not in lists:
                    raise lists[list_id][0].error(f'extension list entry {current} does not exist')
                line, (type_value, ref, following) = lists[current]
                type_id = line.integer(type_value, 'the extension type ID')
                ref_id = line.integer(ref, 'the extension reference ID')
                next_id = line.integer(following, 'the next extension list ID')
                name = names.get(type_id, '')
                if not name:
                    raise line.error(f'extension type {type_id} is not defined')
                if name in tables:
                    if ref_id not in tables[name]:
                        raise line.error(f'{name} {ref_id} does not exist')
                    chain.append((name, tables[name][ref_id]))
                current = next_id
            result[list_id] = chain
        return result

    def _extension(self, name: str, line: _Line) -> object:
        tokens = line.tokens
        if name in ('LABELSET', 'LABELINC'):
            if len(tokens) != 3:
                raise line.error(f'expected "id value label" for {name}')
            value = line.integer(line.numbers(2, total=3)[1], 'the label value')
            label = 'NOSCL' if tokens[2] == 'NOSLC' else tokens[2]
            if label not in LABEL_COUNTERS and label not in LABEL_FLAGS:
                warn(f'line {line.number}: unknown label {tokens[2]} is ignored')
                return None
            try:
                return Label(label, value, 'SET' if name == 'LABELSET' else 'INC')
            except ValueError as error:
                raise line.error(str(error)) from None
        if name == 'TRIGGERS':
            _, kind, channel, delay, duration = line.numbers(5)
            kind_i = line.integer(kind, 'the trigger type')
            channel_i = line.integer(channel, 'the trigger channel')
            if kind_i not in (1, 2):
                raise line.error(f'unknown trigger type {kind_i}')
            kind_name: Literal['input', 'output'] = 'output' if kind_i == 1 else 'input'
            channels = TRIGGER_CHANNELS[kind_name]
            if not 1 <= channel_i <= len(channels):
                raise line.error(f'unknown {kind_name} trigger channel {channel_i}')
            return Trigger(
                channels[channel_i - 1],
                delay=as_float64(delay * 1e-6),
                duration=as_float64(duration * 1e-6),
                kind=kind_name,
            )
        if name == 'DELAYS':
            _, num, offset, factor = line.numbers(4, total=5)
            if factor == 0:
                raise line.error('a soft delay needs a nonzero factor')
            return SoftDelay(
                tokens[4],
                line.integer(num, 'the soft delay number'),
                offset=as_float64(offset * 1e-6),
                factor=as_float64(factor),
            )
        if name == 'RF_SHIMS':
            values = line.numbers()
            if len(values) < 2 or values[1] < 1 or len(values) != 2 + 2 * line.integer(values[1], 'the channel count'):
                raise line.error('expected "id channels (magnitude phase) per channel" for RF_SHIMS')
            magnitude, phase = torch.tensor(values[2:], dtype=torch.float64).reshape(-1, 2).unbind(1)
            return RFShim(torch.polar(magnitude, phase))
        # ROTATIONS
        _, w, x, y, z = line.numbers(5)
        norm = math.sqrt(w * w + x * x + y * y + z * z)
        if abs(norm - 1) > 1e-3:
            raise line.error(f'the rotation quaternion has norm {norm}, not 1')
        return quaternion_to_rotation(torch.tensor([w, x, y, z], dtype=torch.float64))


def _resolve_arbitrary_endpoints(grad: ArbitraryGradient, previous_last: float) -> ArbitraryGradient:
    """Fill in Pulseq 1.4 `first` and `last` of an arbitrary gradient."""
    if grad.time is not None:
        first, last = grad.waveform[0], grad.waveform[-1]
    else:
        first = as_float64(previous_last)
        if len(grad.waveform) < 2:
            last = grad.waveform[-1]
        else:  # extrapolated, as pypulseq; MATLAB's alternating recurrence amplifies rounding errors
            last = (3 * grad.waveform[-1] - grad.waveform[-2]) / 2
    return dataclasses.replace(grad, first=first, last=last)


def _first_and_last(blocks: list[dict[str, Any]], durations: list[float]) -> None:
    """Fill in `first` and `last` of 1.4 arbitrary gradients: walk the blocks per axis, as MATLAB and pypulseq.

    `first` is the `last` of the previous gradient on the axis if that one ended with its block, else 0.
    Time-shaped gradients take `first` and `last` from their waveform endpoints.
    """
    resolved: dict[tuple[int, float | None], ArbitraryGradient] = {}
    for axis in GRADIENT_SLOTS.values():
        previous_last = 0.0
        for block, duration in zip(blocks, durations, strict=True):
            grad = block.get(axis)
            if not isinstance(grad, ArbitraryGradient):
                previous_last = 0.0
                continue
            if float(grad.delay) > 0:
                previous_last = 0.0
            if math.isnan(float(grad.first)):  # a copy: blocks share the gradient of an ID, but not its `first`
                key = (id(grad), None if grad.time is not None else previous_last)
                if key not in resolved:
                    resolved[key] = _resolve_arbitrary_endpoints(grad, previous_last)
                grad = block[axis] = resolved[key]
            previous_last = float(grad.last)
            if float(grad.end) + 1e-9 < duration:
                previous_last = 0.0


def parse(text: str, larmor_frequency: float | None = None) -> Sequence:
    """Read a Pulseq 1.4 or 1.5 file from its text, see `read`."""
    reader = _Reader(text)
    marker = text.find('\n[SIGNATURE]')
    # The hash covers the text before the newline before [SIGNATURE].
    signed = hashlib.md5(text[:marker].encode()).hexdigest() if marker >= 0 else None
    if 'Hash' in reader.signature and signed is not None and signed != reader.signature['Hash'].lower():
        warn('The signature of the Pulseq file does not match its content')
    extensions = reader.extensions()
    blocks: list[dict[str, Any]] = []  # the arguments of each Block
    durations: list[float] = []
    soft_delays: dict[tuple[int, float], SoftDelay] = {}
    previous_id: int | None = None
    for line in reader.sections.get('BLOCKS', []):
        values = line.numbers(8)
        block_id = line.integer(values[0], 'the block ID')
        if previous_id is not None and block_id <= previous_id:
            warn(f'line {line.number}: block IDs are not increasing; the order in the file counts')
        previous_id = block_id
        ticks, rf, gx, gy, gz, adc, extension = values[1:]
        ids = [line.integer(v, 'an event ID') for v in (rf, gx, gy, gz, adc, extension)]
        duration = line.integer(ticks, 'the block duration') * reader.block_raster
        if duration < 0:
            raise line.error(f'the block duration {duration * 1e6:.3f} us is negative')
        block: dict[str, Any] = {
            'rf': reader.rf(ids[0], line) if ids[0] else None,
            'gx': reader.gradient(ids[1], 'x', line) if ids[1] else None,
            'gy': reader.gradient(ids[2], 'y', line) if ids[2] else None,
            'gz': reader.gradient(ids[3], 'z', line) if ids[3] else None,
            'adc': reader.adc(ids[4], line) if ids[4] else None,
            'min_duration': as_float64(duration),
        }
        if ids[5]:
            if ids[5] not in extensions:
                raise line.error(f'extension list {ids[5]} does not exist')
            objects = extensions[ids[5]]
            sets = [o for n, o in objects if n == 'LABELSET' and isinstance(o, Label)]
            increments = [o for n, o in objects if n == 'LABELINC' and isinstance(o, Label)]
            block['labels'] = (*sets, *increments)  # all sets, then all increments, as the specification
            block['triggers'] = tuple(o for n, o in objects if n == 'TRIGGERS' and isinstance(o, Trigger))
            for name, slot in (('DELAYS', 'soft_delay'), ('ROTATIONS', 'rotation'), ('RF_SHIMS', 'rf_shim')):
                found = [o for n, o in objects if n == name]
                if len(found) > 1:
                    raise line.error(f'a block has at most one {name} extension')
                if found:
                    if name == 'DELAYS':
                        template = found[0]
                        assert isinstance(template, SoftDelay)
                        key = (id(template), duration)
                        if key not in soft_delays:
                            soft_delays[key] = template.replace(default_duration=as_float64(duration))
                        block['soft_delay'] = soft_delays[key]
                        block['min_duration'] = None
                    else:
                        block[slot] = found[0]
        events = [block[slot] for slot in ('rf', 'gx', 'gy', 'gz', 'adc') if block[slot] is not None]
        end = max((float(e.end) for e in (*events, *block.get('triggers', ()))), default=0.0)
        if end > duration + 1e-9:
            raise line.error(f'the events end at {end * 1e6:.3f} us, after the block duration {duration * 1e6:.3f} us')
        blocks.append(block)
        durations.append(duration)
    if reader.minor == 4:
        _first_and_last(blocks, durations)
    # Events with the same ID stay one shared object. A .seq file records rasters (in the definitions), not B0.
    return Sequence(
        [Block(**block) for block in blocks], definitions=reader.definitions, larmor_frequency=larmor_frequency
    )


def read(path: str | PathLike, larmor_frequency: float | None = None) -> Sequence:
    """Read a Pulseq file, version 1.4 or 1.5.

    Events with the same ID become one object shared by the blocks that play them. Labels,
    triggers, soft delays, rotations (as `mr2.data.Rotation`) and RF shims are read; unknown extensions
    are ignored with a warning. A ``.seq`` file does not record the field strength, so give the
    Larmor frequency for ppm offsets.

    Parameters
    ----------
    path
        Path to the file.
    larmor_frequency
        Larmor frequency of the scanner [Hz], e.g. ``42.577e6 * 3.0`` at 3 T.

    Raises
    ------
    PulseqError
        If the file is invalid; the message names the line.
    """
    return parse(Path(path).read_text(), larmor_frequency)


def from_pypulseq(seq: pypulseq.Sequence, larmor_frequency: float | None = None) -> Sequence:
    """Convert a `pypulseq.Sequence` by way of the Pulseq text it writes, in memory.

    pypulseq writes only to paths, so its writer module gets an `open` that captures the text.
    It writes amplitudes with six significant digits, so values are rounded accordingly.

    Parameters
    ----------
    seq
        The pypulseq sequence.
    larmor_frequency
        Larmor frequency of the scanner [Hz], for ppm offsets.
    """
    writer = importlib.import_module('pypulseq.Sequence.write_seq')  # `pypulseq.Sequence` is also a class

    class Capture(io.StringIO):
        text = ''

        def close(self) -> None:
            Capture.text = self.getvalue()
            super().close()

    def capture(*_: Any, **__: Any) -> Capture:
        return Capture()

    with mock.patch.object(writer, 'open', capture, create=True):
        seq.write('memory.seq', create_signature=False)
    if not Capture.text:
        raise RuntimeError('Failed to capture Pulseq text from pypulseq.Sequence.write')
    return parse(Capture.text, larmor_frequency)
