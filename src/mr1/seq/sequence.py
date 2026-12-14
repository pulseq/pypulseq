"""Sequences as lists of blocks, stored like a Pulseq file without library IDs.

Blocks that play the same event share the Python object.
"""

from __future__ import annotations

import copy
import dataclasses
import math
import numbers
import operator
from collections.abc import Callable, Iterable, Mapping, MutableSequence
from dataclasses import dataclass, field
from os import PathLike
from typing import TYPE_CHECKING, Any, Literal, overload

import numpy as np
import torch
from typing_extensions import Self

from mr1._func import differentiated
from mr1.seq import analysis
from mr1.seq.analysis import ADCTimes, Issue, KSpace, RFTimes
from mr1.seq.definitions import Definitions
from mr1.seq.events import (
    ADC,
    GRADIENT_SLOTS,
    RF,
    TIME_FIELDS,
    ArbitraryGradient,
    BlockItem,
    Delay,
    Event,
    Gradient,
    Label,
    RFShim,
    Scalar,
    SoftDelay,
    TrapezoidGradient,
    Trigger,
    as_float64,
)
from mr1.seq.system import RASTERS, Opts
from mr1.seq.timing import Timing

if TYPE_CHECKING:
    import pypulseq
    from mr2.data import KTrajectory, Rotation, SpatialDimension


def _new_leaf(tensor: torch.Tensor, _is_time: bool) -> torch.Tensor:
    """Copy a tensor as a new leaf, keeping ``requires_grad``."""
    return tensor.detach().clone().requires_grad_(tensor.requires_grad)


@dataclass(eq=False, kw_only=True)
class Block:
    """One block of a sequence, as in a Pulseq file: events that play during one time slot.

    The block holds the given events themselves; `from_events` builds a block from loose events
    like ``pypulseq.Sequence.add_block``. The block lasts until its last event ends, at least `min_duration`:
    its `duration` follows the current events, e.g. after ``block.replace(gx=longer_gradient)``.
    """

    rf: RF | None = None
    gx: Gradient | None = None
    gy: Gradient | None = None
    gz: Gradient | None = None
    adc: ADC | None = None
    soft_delay: SoftDelay | None = None
    """Duration the scanner operator can adjust; only in blocks without RF, gradient or ADC events."""
    rotation: Rotation | None = None
    """Rotation of the gradients, as in Pulseq's rotation extension: the gradient vector played is
    ``rotation.as_matrix() @ (gz, gy, gx)``."""
    rf_shim: RFShim | None = None
    """Transmit weights of the RF pulse of the block, as Pulseq's RF shim extension."""
    labels: tuple[Label, ...] = ()
    """Label operations, applied in order (all ``'SET'`` before ``'INC'``) at the start of the block."""
    triggers: tuple[Trigger, ...] = ()
    min_duration: Scalar | None = None
    """Minimum block duration [s], e.g. a delay; None: until the last event ends. A number becomes a float64 tensor."""

    def __setattr__(self, name: str, value: Any) -> None:
        """Set a field; a `min_duration` given as a number becomes a 0-d float64 tensor."""
        if name == 'min_duration' and value is not None:
            if isinstance(value, bool) or not isinstance(value, torch.Tensor | numbers.Real):
                raise TypeError(f'A minimum block duration is a number or a tensor, got {value!r}')
            value = as_float64(value)
            if value.ndim != 0:
                raise ValueError(f'A block duration must be a scalar, got shape {tuple(value.shape)}')
            if not 0 <= float(value.detach()) < math.inf:
                raise ValueError(f'A minimum block duration must be finite and nonnegative, got {float(value)}')
        object.__setattr__(self, name, value)

    @classmethod
    def from_events(cls, *events: BlockItem | Block | None, min_duration: Scalar | None = None) -> Block:
        """Create a block from events, like ``pypulseq.Sequence.add_block``.

        The block holds copies of the events (`Event.snapshot`), so changing an event afterwards, also
        in place, does not change the block; tensors that require gradients stay shared. Gradients go to
        the slot of their `channel`. `Delay`s, numbers and `min_duration` are minimum durations, of which the
        longest counts; a `Block` adds its events, labels, triggers and minimum duration. None is skipped.

        Parameters
        ----------
        events
            RF pulse, gradients, ADC, labels, triggers, a soft delay, an RF shim, a rotation
            (`mr2.data.Rotation`), delays and blocks; at most one RF pulse, ADC, soft delay, RF shim, rotation
            and gradient per channel.
        min_duration
            Minimum block duration [s], like a delay among the events.
        """
        from mr2.data import Rotation

        block = cls()
        minimum: list[torch.Tensor] = []
        labels: list[Label] = []
        triggers: list[Trigger] = []

        def put(slot: str, value: Any) -> None:
            if getattr(block, slot) is not None:
                raise ValueError(f'A block has only one {slot} event')
            setattr(block, slot, value)

        if min_duration is not None:
            checked = cls(min_duration=min_duration).min_duration  # validated
            assert checked is not None
            minimum.append(as_float64(checked))
        for event in events:
            if event is None:
                continue
            if isinstance(event, Block):
                for slot in ('rf', 'gx', 'gy', 'gz', 'adc', 'soft_delay', 'rf_shim'):
                    if (value := getattr(event, slot)) is not None:
                        put(slot, value.snapshot())
                if event.rotation is not None:
                    put('rotation', event.rotation)
                triggers += [trigger.snapshot() for trigger in event.triggers]
                labels += event.labels
                if event.min_duration is not None:
                    minimum.append(as_float64(event.min_duration))
            elif isinstance(event, bool):
                raise TypeError(f'Not an event: {event!r}')
            elif isinstance(event, torch.Tensor | numbers.Real):
                value = as_float64(event if isinstance(event, torch.Tensor) else float(event))
                if value.ndim != 0:
                    raise ValueError(f'A block delay must be a scalar, got shape {tuple(value.shape)}')
                minimum.append(value)
            elif isinstance(event, Delay):
                minimum.append(event.delay)
            elif isinstance(event, Label):
                labels.append(event)
            elif isinstance(event, Trigger):
                triggers.append(event.snapshot())
            elif isinstance(event, Rotation):
                if event.shape != ():
                    raise ValueError(f'A block needs a single rotation, got shape {tuple(event.shape)}')
                put('rotation', event)
            elif isinstance(event, RF):
                put('rf', event.snapshot())
            elif isinstance(event, ADC):
                put('adc', event.snapshot())
            elif isinstance(event, SoftDelay):
                put('soft_delay', event.snapshot())
            elif isinstance(event, RFShim):
                put('rf_shim', event.snapshot())
            elif isinstance(event, TrapezoidGradient | ArbitraryGradient):
                put(GRADIENT_SLOTS[event.channel], event.snapshot())
            else:
                raise TypeError(f'Not an event: {event!r}')

        block.labels = (
            *[label for label in labels if label.operation == 'SET'],
            *[label for label in labels if label.operation == 'INC'],
        )
        block.triggers = tuple(triggers)
        if block.soft_delay is not None:
            if any(e is not None for e in (block.rf, block.gx, block.gy, block.gz, block.adc)):
                raise ValueError('A soft delay cannot be combined with RF, gradient or ADC events')
            if minimum:
                raise ValueError('A soft delay sets its own duration; do not give delays or min_duration=')
        if any(float(m.detach()) < 0 for m in minimum):
            raise ValueError('A block delay must be nonnegative')
        if len(minimum) == 1:
            block.min_duration = minimum[0] if differentiated(minimum[0]) else minimum[0].clone()
        elif minimum:
            block.min_duration = torch.stack([m.to(minimum[0].device) for m in minimum]).max()
        return block

    def replace(self, **changes: Any) -> Block:
        """Get a block with some fields changed; the other events stay shared, see `copy`."""
        return dataclasses.replace(self, **changes)

    def copy(self) -> Block:
        """Get a copy with copies of the events; the tensors stay shared, so gradients still reach them."""
        return self._map(lambda t, _: t, {})

    def clone(self) -> Block:
        """Get a copy with copies of the events and new leaf tensors (keeping ``requires_grad``)."""
        return self._map(_new_leaf, {})

    def _map(self, function: Callable[[torch.Tensor, bool], torch.Tensor], memo: dict[tuple[int, bool], Any]) -> Block:
        """Copy the block and its events, applying ``function(tensor, is_time)`` to every tensor.

        Objects already in `memo` (by id) are reused, so events shared between blocks stay shared.
        """
        from mr2.data import Rotation

        def convert(obj: Any, is_time: bool = False) -> Any:
            if obj is None:
                return None
            key = (id(obj), is_time)
            if key in memo:
                return memo[key]
            if isinstance(obj, torch.Tensor):
                out: Any = function(obj, is_time)
            elif isinstance(obj, Rotation):
                out = Rotation.from_quat(function(obj.as_quat(), False))
            else:
                out = copy.copy(obj)
                for name, tensor in obj.tensors():
                    object.__setattr__(out, name, convert(tensor, name in TIME_FIELDS))
            memo[key] = out
            return out

        return dataclasses.replace(
            self,
            rf=convert(self.rf),
            gx=convert(self.gx),
            gy=convert(self.gy),
            gz=convert(self.gz),
            adc=convert(self.adc),
            soft_delay=convert(self.soft_delay),
            rf_shim=convert(self.rf_shim),
            rotation=convert(self.rotation),
            triggers=tuple(convert(t) for t in self.triggers),
            min_duration=convert(self.min_duration, True),
        )

    def events(self) -> list[Event]:
        """Get the events that are present: RF, gradients, ADC, soft delay, RF shim and triggers."""
        slots = (self.rf, self.gx, self.gy, self.gz, self.adc, self.soft_delay, self.rf_shim, *self.triggers)
        return [event for event in slots if event is not None]

    @property
    def end(self) -> torch.Tensor:
        """End of the last event after the start of the block, including RF ringdown and ADC dead time [s]."""
        ends = [event.end for event in self.events()]
        if not ends:
            return torch.zeros((), dtype=torch.float64)
        return torch.stack([e.to(ends[0].device) for e in ends]).max()

    @property
    def duration(self) -> torch.Tensor:
        """Block duration [s]: the end of the last event, at least `min_duration`.

        Where the last event ends exactly at `min_duration`, the derivative goes to `min_duration`.
        """
        if self.min_duration is None:
            return self.end
        minimum = as_float64(self.min_duration)
        return minimum + torch.relu(self.end.to(minimum.device) - minimum)

    def __repr__(self) -> str:
        """Show the events that are present."""
        present = [(f.name, getattr(self, f.name)) for f in dataclasses.fields(self)]
        names = [name for name, value in present if value is not None and not (isinstance(value, tuple) and not value)]
        return f'Block({", ".join(names)})'


@dataclass(eq=False)
class Sequence(MutableSequence[Block]):
    """A list of blocks played one after another, plus Pulseq definitions such as the encoding FOV.

    Like a list, it holds the blocks themselves: ``+``, ``+=``, ``*``, slicing and ``append`` share blocks and
    events, so changing a shared event changes every block that holds it. Sharing is cheap: a sequence that
    repeats parts stores their waveforms once. For a local change, take `copy` (own blocks and events, same
    tensors) or `Block.replace`; `clone` also makes new tensors. `add_block` is the exception, like
    ``pypulseq.Sequence.add_block`` it stores copies of the events (see `Block.from_events`).
    """

    blocks: list[Block] = field(default_factory=list)
    definitions: Definitions = field(default_factory=Definitions, kw_only=True)
    """Pulseq definitions, e.g. ``FOV`` [m] in (x, y, z) order; see `Definitions` for the known keys."""
    system: Opts | None = field(default=None, kw_only=True)
    """System limits; its raster times become the raster definitions of a written file."""
    larmor_frequency: float | None = field(default=None, kw_only=True)
    """Larmor frequency [Hz] of the system, needed for ppm offsets; ``system.larmor_frequency`` if not given."""

    def __post_init__(self) -> None:
        """Copy the blocks and definitions, and take the Larmor frequency of the system if none is given."""
        self.blocks = list(self.blocks)
        self.definitions = _copy_definitions(self.definitions)
        if self.larmor_frequency is None and self.system is not None:
            self.larmor_frequency = self.system.larmor_frequency

    def add_block(self, *events: BlockItem | Block | None, min_duration: Scalar | None = None) -> None:
        """Append a block of events, ``seq.append(Block.from_events(*events))``, like ``pypulseq.Sequence.add_block``.

        The block holds copies of the events (see `Block.from_events`), so changing an event afterwards does
        not change blocks that were added before. A block among the events adds its events, e.g.
        to label one block of a part: ``seq.add_block(readout[0], make_label('LIN', 3))``.
        """
        self.append(Block.from_events(*events, min_duration=min_duration))

    @property
    def duration(self) -> torch.Tensor:
        """Total duration [s]: the sum of the block durations."""
        return Timing(self).duration.sum()

    def soft_delays(self) -> dict[str, torch.Tensor]:
        """Get the current input value [s] of each soft delay by hint: ``(default_duration - offset) * factor``."""
        values: dict[str, torch.Tensor] = {}
        for block in self.blocks:
            if (soft := block.soft_delay) is not None and soft.hint not in values:
                values[soft.hint] = (soft.default_duration - soft.offset) * soft.factor
        return values

    def apply_soft_delay(self, **inputs: Scalar) -> None:
        """Update soft-delay block durations in place from operator inputs [s].

        Like ``pypulseq.Sequence.apply_soft_delay``: each matching `SoftDelay` is replaced by one with
        ``default_duration = input / factor + offset``, in the blocks of this sequence only; other sequences
        that share its blocks keep theirs. Tensor inputs stay differentiable. Raises if a hint is unknown or
        produces a non-positive duration.
        """
        known = {b.soft_delay.hint for b in self.blocks if b.soft_delay is not None}
        unknown = sorted(set(inputs) - known)
        if unknown:
            raise ValueError(f'Unknown soft delay hint(s): {unknown}; available: {sorted(known)}')
        seen: set[int] = set()
        updates: list[tuple[SoftDelay, torch.Tensor]] = []
        for block in self.blocks:
            soft = block.soft_delay
            if soft is None or soft.hint not in inputs or id(soft) in seen:
                continue
            seen.add(id(soft))
            duration = as_float64(inputs[soft.hint]) / soft.factor + soft.offset
            if not (torch.isfinite(duration.detach()) and float(duration.detach()) > 0):
                raise ValueError(
                    f'Soft delay {soft.hint!r} would have non-positive duration {float(duration.detach())} s'
                )
            updates.append((soft, duration))
        replaced = {id(soft): soft.replace(default_duration=duration) for soft, duration in updates}
        self.blocks = [
            block.replace(soft_delay=replaced[id(block.soft_delay)]) if id(block.soft_delay) in replaced else block
            for block in self.blocks
        ]

    def check_timing(self) -> list[Issue]:
        """Check rasters, dead times and ringdown times against `system`; no issues: the timing is valid.

        See `mr1.seq.analysis.check_timing`; `check` also checks the gradients and the interpreter's rules.
        """
        return analysis.check_timing(self)

    def check(self, interpreter: Literal['siemens'] | None = 'siemens') -> list[Issue]:
        """Check the timing, the played gradients and the rules of `interpreter`; no issues: the sequence is valid.

        See `mr1.seq.analysis.check`.
        """
        return analysis.check(self, interpreter)

    def rf_times(self) -> RFTimes:
        """Get the centers and carrier of the excitation and refocusing pulses, see `mr1.seq.analysis.RFTimes`."""
        return analysis.rf_times(self)

    def adc_times(self) -> ADCTimes:
        """Get the times of the ADC samples and the receiver offsets, see `mr1.seq.analysis.ADCTimes`."""
        return analysis.adc_times(self)

    def calculate_kspace(
        self,
        trajectory_delay: float | tuple[float, float, float] = 0.0,
        gradient_offset: float | tuple[float, float, float] = 0.0,
    ) -> KSpace:
        """Calculate the k-space trajectory, see `mr1.seq.analysis.calculate_kspace`."""
        return analysis.calculate_kspace(self, trajectory_delay, gradient_offset)

    def trajectory(self) -> KTrajectory:
        """Get the k-space trajectory as `mr2.data.KTrajectory`, scaled by the FOV definition.

        See `mr1.seq.trajectory.trajectory`.
        """
        from mr1.seq.trajectory import trajectory

        return trajectory(self)

    def __add__(self, other: Iterable[Block]) -> Self:
        """Concatenate two sequences (or a sequence and blocks), raising on conflicting system or definitions."""
        result = copy.copy(self)
        result.blocks, result.definitions = [*self.blocks, *other], _copy_definitions(self.definitions)
        if isinstance(other, Sequence):
            result._merge(other)
        return result

    def __iadd__(self, other: Iterable[Block]) -> Self:
        """Append the blocks of another sequence (or any blocks), raising on conflicting system or definitions."""
        if isinstance(other, Sequence):
            self._merge(other)
            self.blocks.extend(other.blocks)
        else:
            self.blocks.extend(list(other))
        return self

    def __mul__(self, count: int) -> Self:
        """Repeat the sequence `count` times; like a list, the repetitions share the blocks."""
        try:
            count = operator.index(count)
        except TypeError:
            return NotImplemented
        result = copy.copy(self)
        result.blocks, result.definitions = self.blocks * count, _copy_definitions(self.definitions)
        return result

    __rmul__ = __mul__

    def __imul__(self, count: int) -> Self:
        """Repeat the sequence `count` times in place; like a list, the repetitions share the blocks."""
        try:
            count = operator.index(count)
        except TypeError:
            return NotImplemented
        self.blocks *= count
        return self

    def _merge(self, other: Sequence) -> None:
        """Take the system, Larmor frequency and missing definitions of `other`; raise on conflicts first."""
        if self.system is not None and other.system is not None and self.system != other.system:
            raise ValueError('Cannot concatenate sequences with different system limits')

        def rasters(seq: Sequence) -> list[float] | None:  # None: neither a system nor raster definitions
            if seq.system is None and not RASTERS.keys() & seq.definitions.keys():
                return None
            system = analysis.effective_system(seq)
            return [getattr(system, attribute) for attribute in RASTERS.values()]

        own, theirs = rasters(self), rasters(other)
        if own is not None and theirs is not None and own != theirs:
            raise ValueError('Cannot concatenate sequences with different raster times')
        if (
            self.larmor_frequency is not None
            and other.larmor_frequency is not None
            and self.larmor_frequency != other.larmor_frequency
        ):
            raise ValueError('Cannot concatenate sequences with different Larmor frequencies')
        for key, value in other.definitions.items():
            if key in self.definitions and not _same_definition(self.definitions[key], value):
                raise ValueError(f'Conflicting definition {key!r} when concatenating sequences')
        if self.system is None:
            self.system = other.system
        if self.larmor_frequency is None:
            self.larmor_frequency = other.larmor_frequency
        merged = _copy_definitions({**other.definitions, **self.definitions})
        self.definitions.clear()  # in place: references to the dict stay valid
        self.definitions.update(merged)

    def __len__(self) -> int:
        """Return the number of blocks."""
        return len(self.blocks)

    @overload
    def __getitem__(self, index: int) -> Block: ...
    @overload
    def __getitem__(self, index: slice) -> Self: ...
    def __getitem__(self, index: int | slice) -> Block | Self:
        """Get a block, or a sub-sequence for a slice."""
        if isinstance(index, slice):
            result = copy.copy(self)
            result.blocks, result.definitions = self.blocks[index], _copy_definitions(self.definitions)
            return result
        return self.blocks[index]

    @overload
    def __setitem__(self, index: int, value: Block) -> None: ...
    @overload
    def __setitem__(self, index: slice, value: Iterable[Block]) -> None: ...
    def __setitem__(self, index: int | slice, value: Block | Iterable[Block]) -> None:
        """Replace blocks."""
        if isinstance(index, slice) and not isinstance(value, Block):
            self.blocks[index] = list(value)
        elif isinstance(index, int) and isinstance(value, Block):
            self.blocks[index] = value
        else:
            raise TypeError('Assign a block to an index, or blocks to a slice')

    def __delitem__(self, index: int | slice) -> None:
        """Remove blocks."""
        del self.blocks[index]

    def insert(self, index: int, value: Block) -> None:
        """Insert a block."""
        self.blocks.insert(index, value)

    def __repr__(self) -> str:
        """Summarize the sequence."""
        rf = sum(b.rf is not None for b in self.blocks)
        adc = sum(b.adc is not None for b in self.blocks)
        return f'Sequence({len(self.blocks)} blocks, {rf} RF, {adc} ADC)'

    @property
    def fov(self) -> SpatialDimension[float] | None:
        """Encoding field of view from the ``FOV`` definition [m], or None."""
        from mr2.data import SpatialDimension

        fov = self.definitions.get('FOV')
        if fov is None:
            return None
        x, y, z = (float(f) for f in fov)
        return SpatialDimension(z, y, x)

    @property
    def recon_matrix(self) -> SpatialDimension[int] | None:
        """Reconstruction matrix from the ``ReconMatrix`` definition (x, y, z), or None."""
        from mr2.data import SpatialDimension

        matrix = self.definitions.get('ReconMatrix')
        if matrix is None:
            return None
        x, y, z = (int(m) for m in matrix)
        return SpatialDimension(z, y, x)

    def unique_events(self) -> list[Event]:
        """List the distinct event objects, in order of first use."""
        seen: dict[int, Event] = {}
        for block in self.blocks:
            for event in block.events():
                seen.setdefault(id(event), event)
        return list(seen.values())

    def parameters(self) -> list[torch.Tensor]:
        """List the distinct leaf tensors that require gradients, for a `torch.optim` optimizer.

        `Block.rotation` is excluded because `mr2.data.Rotation.as_quat` returns a fresh tensor on
        each call; optimize the angle or quaternion tensor it was built from instead.

        Raises
        ------
        ValueError
            If a field requires gradients but is not a leaf, e.g. computed by
            ``make_block_pulse(flip_angle=x)`` or `to`. Optimize the original leaf instead,
            or make independent leaves with `clone`.
        """
        fields: list[tuple[str, torch.Tensor]] = [
            (f'{type(event).__name__}.{name}', tensor)
            for event in self.unique_events()
            for name, tensor in event.tensors()
        ]
        fields += [
            ('Block.min_duration', as_float64(b.min_duration)) for b in self.blocks if b.min_duration is not None
        ]
        seen: dict[int, torch.Tensor] = {}
        for name, tensor in fields:
            if tensor.requires_grad:
                if not tensor.is_leaf:
                    raise ValueError(
                        f'{name} requires gradients but is not a leaf tensor; optimize the tensor it was computed '
                        'from, or use clone() to make independent leaves'
                    )
                seen.setdefault(id(tensor), tensor)
        return list(seen.values())

    def _map(self, function: Callable[[torch.Tensor, bool], torch.Tensor]) -> Self:
        """Copy the sequence, applying ``function(tensor, is_time)`` to every tensor, keeping sharing."""
        memo: dict[tuple[int, bool], Any] = {}
        result = copy.copy(self)
        result.blocks = [block._map(function, memo) for block in self.blocks]
        result.definitions = _copy_definitions(self.definitions)
        return result

    def copy(self) -> Self:
        """Copy with copies of the blocks and events; the tensors stay shared, so gradients still reach them.

        Events shared between blocks stay shared in the copy.
        """
        return self._map(lambda t, _: t)

    def to(self, device: torch.device | str | torch.dtype | None = None, dtype: torch.dtype | None = None) -> Self:
        """Move or convert the tensors, e.g. ``to('cuda')`` or ``to(torch.float32)``.

        A dtype applies to amplitudes, shapes and offsets; times (delays, ramp,
        flat and dwell times, centers, sample times, block durations) keep their
        precision. Like `torch.Tensor.to`, the result stays connected to the
        original tensors for autograd: optimize the original leaves (e.g. keep the
        sequence on the CPU; `mr1.pdg.lower` moves the events), or call `clone` on the
        result for independent leaves on the new device.

        Parameters
        ----------
        device
            Target device, or a dtype.
        dtype
            Target floating-point dtype.
        """
        if isinstance(device, torch.dtype):
            device, dtype = None, device

        def convert(t: torch.Tensor, is_time: bool) -> torch.Tensor:
            target = None
            if dtype is not None and not is_time and t.is_floating_point():
                target = dtype
            elif dtype is not None and t.is_complex():
                target = dtype.to_complex()
            return t.to(device=device, dtype=target)

        return self._map(convert)

    def clone(self) -> Self:
        """Like `copy`, with new leaf tensors (keeping ``requires_grad``)."""
        return self._map(_new_leaf)

    @staticmethod
    def read(path: str | PathLike, larmor_frequency: float | None = None) -> Sequence:
        """Read a Pulseq file, version 1.4 or 1.5, see `mr1.seq.pulseq.read`.

        Parameters
        ----------
        path
            Path to the file.
        larmor_frequency
            Larmor frequency of the scanner [Hz], for ppm offsets.
        """
        from mr1.seq.pulseq import read

        return read(path, larmor_frequency)

    @staticmethod
    def from_pypulseq(seq: pypulseq.Sequence, larmor_frequency: float | None = None) -> Sequence:
        """Convert a `pypulseq.Sequence` by way of the Pulseq text it writes, in memory.

        pypulseq writes amplitudes with six significant digits, so values are rounded accordingly.

        Parameters
        ----------
        seq
            The pypulseq sequence.
        larmor_frequency
            Larmor frequency of the scanner [Hz], for ppm offsets.
        """
        from mr1.seq.pulseq import from_pypulseq

        return from_pypulseq(seq, larmor_frequency)

    def write(self, path: str | PathLike) -> None:
        """Write a Pulseq 1.5 file, see `mr1.seq.pulseq.write`.

        Parameters
        ----------
        path
            Path to the file.
        """
        from mr1.seq.pulseq import write

        write(self, path)

    def snap(self, system: Opts | None = None) -> Sequence:
        """Get a copy with all times on the raster times of `system`, e.g. after optimizing them continuously.

        Times already on the rasters stay as they are, and so do their events, which stay shared. Otherwise,
        with gradients passing straight through the rounding:

        - trapezoids: ramps rounded up, flat top and delay to the nearest step, the amplitude scaled to keep
          the area;
        - arbitrary gradients and RF pulses: explicit times rounded; samples at another spacing resampled at
          the centers of the raster steps, RF scaled to keep its integral;
        - delays of RF pulses and ADCs (on the RF raster, at least the dead time), ADC dwell times, triggers
          and soft delays rounded;
        - blocks whose events end off the block raster get a minimum duration rounded up to it.

        Parameters
        ----------
        system
            The system with the raster times; None: `system`, else the rasters of the definitions.

        Returns
        -------
            The sequence on the rasters, with `system` as its system.
        """
        from mr1.seq.snap import snap

        return snap(self, analysis.effective_system(self) if system is None else system)


def _copy_definitions(definitions: Mapping[str, Any]) -> Definitions:
    """Copy definitions, with own copies of list and dict values."""
    return Definitions(
        **{key: copy.copy(value) if isinstance(value, list | dict) else value for key, value in definitions.items()}
    )


def _same_definition(a: Any, b: Any) -> bool:
    """Compare two definition values, also arrays and tensors."""
    if isinstance(a, torch.Tensor | np.ndarray) or isinstance(b, torch.Tensor | np.ndarray):
        a, b = (np.asarray(x.tolist() if isinstance(x, torch.Tensor) else x) for x in (a, b))
        return np.array_equal(a, b)
    return bool(a == b)
