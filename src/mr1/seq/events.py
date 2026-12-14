"""Sequence events: RF pulses, gradients, ADCs, delays and the Pulseq extensions (labels, triggers, RF shims, ...).

Every numeric field is a tensor (numbers are converted); units are SI. The fields follow
pypulseq, e.g. ``rf.signal``, ``grad.waveform``, ``grad.area`` and ``rf.duration``, so
code written for pypulseq events reads them unchanged.
"""

from __future__ import annotations

import copy
import dataclasses
import math
import numbers
from collections.abc import Iterator
from dataclasses import dataclass, field
from typing import Any, ClassVar, Literal

import numpy as np
import torch
from mr2.data import Rotation
from typing_extensions import Self

from mr1._func import differentiated

Scalar = float | torch.Tensor
"""A number or a 0-d tensor."""

GRADIENT_CHANNELS = ('x', 'y', 'z')
"""Gradient channels."""

GRADIENT_SLOTS = {'x': 'gx', 'y': 'gy', 'z': 'gz'}
"""Block attribute of each gradient channel."""

ZYX = ('z', 'y', 'x')
"""mr1's axis order, as mr2's."""

TIME_FIELDS = frozenset(
    {
        'delay',
        'center',
        'time',
        'rise_time',
        'flat_time',
        'fall_time',
        'dwell',
        'dead_time',
        'ringdown_time',
        'duration',
        'offset',
        'default_duration',
    }
)
"""Event fields that hold times [s]; `Sequence.to` keeps their precision."""

RF_USES = ('excitation', 'refocusing', 'inversion', 'saturation', 'preparation', 'other', 'undefined')
"""Pulseq RF uses."""

PulseRole = Literal['excitation', 'refocusing', 'none']
"""Role of a pulse in the nominal k-space trajectory: reset k to the origin, mirror it, or leave it."""


def pulse_role(use: str, flip_angle: float) -> PulseRole:
    """Get the role of a pulse in the nominal k-space trajectory from its use and flip angle [rad].

    Pulses of use ``'undefined'`` (every pulse of a Pulseq 1.4 file) refocus above 100° and excite otherwise.
    """
    if use == 'undefined':
        return 'refocusing' if abs(flip_angle) > math.radians(100) else 'excitation'
    if use == 'excitation':
        return 'excitation'
    return 'refocusing' if use == 'refocusing' else 'none'


LABEL_COUNTERS = ('SLC', 'SEG', 'REP', 'AVG', 'SET', 'ECO', 'PHS', 'LIN', 'PAR', 'ACQ', 'ONCE', 'TRID')
"""Pulseq value labels; ``ONCE`` is a three-state label (0, 1 or 2) and accepts only ``'SET'``."""

TRIGGER_CHANNELS = {'input': ('physio1', 'physio2'), 'output': ('osc0', 'osc1', 'ext1')}
"""Trigger channels; in Pulseq files numbered from 1 in this order."""

LABEL_FLAGS = ('NAV', 'REV', 'SMS', 'REF', 'IMA', 'OFF', 'NOISE', 'PMC', 'NOROT', 'NOPOS', 'NOSCL')
"""Pulseq labels that are binary flags (0 or 1, ``'SET'`` only)."""


EPS = 1e-9
"""Tolerance of timing and limit checks, as pypulseq's ``eps``."""


def _zero() -> torch.Tensor:  # a fresh tensor per event; a plain ``0.0`` default would not type-check
    return torch.tensor(0.0, dtype=torch.float64)


def as_float64(value: Scalar) -> torch.Tensor:
    """Turn numbers or tensors into float64 tensors (sequence times need the precision)."""
    return (
        value.to(torch.float64) if isinstance(value, torch.Tensor) else torch.tensor(float(value), dtype=torch.float64)
    )


def to_float(value: Scalar) -> float:
    """Get a number from a number or a 0-d tensor, without its gradient."""
    return float(value.detach()) if isinstance(value, torch.Tensor) else float(value)


def peak_center(signal: torch.Tensor, times: torch.Tensor) -> torch.Tensor:
    """Get the middle between the first and last sample at the peak magnitude, as ``pypulseq.calc_rf_center``."""
    magnitude = signal.detach().abs()
    peak = (magnitude >= magnitude.max() * 0.99999).nonzero().flatten()
    return (times[peak[0]] + times[peak[-1]]) / 2


def interp(x: torch.Tensor, xp: torch.Tensor, fp: torch.Tensor) -> torch.Tensor:
    """Interpolate linearly through the points (`xp`, `fp`), `xp` increasing; 0 outside, as ``numpy.interp``.

    Points within `EPS` of the ends count as inside; at a jump (equal `xp`), the later value counts.
    """
    xp, fp = xp.to(x), fp.to(x)
    right = torch.searchsorted(xp.detach().contiguous(), x.detach().contiguous(), right=True).clamp(1, len(xp) - 1)
    x0, x1, f0, f1 = xp[right - 1], xp[right], fp[right - 1], fp[right]
    width = x1 - x0
    fraction = torch.where(width > 0, (x - x0) / torch.where(width > 0, width, 1), 1.0)
    inside = (x >= xp[0] - EPS) & (x <= xp[-1] + EPS)
    return torch.where(inside, f0 + (f1 - f0) * fraction, 0.0)


@dataclass(eq=False)
class Event:
    """Base of the events: numbers and arrays assigned to numeric fields become tensors."""

    _plain: ClassVar[frozenset[str]] = frozenset()
    """Fields that are not converted."""

    def __setattr__(self, name: str, value: Any) -> None:
        """Set a field, converting real or complex numbers (also numpy scalars) and arrays to tensors; not bools.

        Real values become float64, complex values complex128; time fields are always float64.
        """
        convertible = isinstance(value, numbers.Number | np.ndarray | list | tuple) and not isinstance(value, bool)
        if name not in self._plain and convertible:
            array = np.asarray(value)
            value = torch.as_tensor(array.astype(np.complex128 if np.iscomplexobj(array) else np.float64))
        elif name in TIME_FIELDS and isinstance(value, torch.Tensor):
            value = value.to(torch.float64)
        object.__setattr__(self, name, value)

    def replace(self, **changes: Any) -> Self:
        """Get a copy with some fields changed."""
        return dataclasses.replace(self, **changes)

    def snapshot(self) -> Self:
        """Get a copy with own copies of the tensors that are not differentiated, like pypulseq's event library.

        Changing the original afterwards, also in place, leaves the copy as it was. Tensors that
        autograd differentiates (in reverse or forward mode) stay shared, so the copy stays connected to them.
        """
        new = copy.copy(self)
        for name, tensor in self.tensors():
            if not differentiated(tensor):
                object.__setattr__(new, name, tensor.clone())
        return new

    @property
    def end(self) -> torch.Tensor:
        """End of the event after the start of the block [s]."""
        raise NotImplementedError

    def tensors(self) -> Iterator[tuple[str, torch.Tensor]]:
        """Iterate over the fields that hold tensors, as (name, tensor)."""
        for f in dataclasses.fields(self):
            value = getattr(self, f.name)
            if isinstance(value, torch.Tensor):
                yield f.name, value


@dataclass(eq=False)
class RF(Event):
    """An RF pulse: the complex `signal` [Hz], sampled every `dwell` or at explicit times.

    Without `time`, each sample holds for one dwell, centered on ``(i + 0.5) · dwell``, and the
    pulse lasts ``n · dwell``. With `time`, the pulse is linear between the samples and ends at the
    last one. The PDG model simulates the shape, or with ``pulses='instantaneous'`` a rotation at `center`.
    """

    signal: torch.Tensor
    """Complex samples `(n,)` [Hz]."""

    center: torch.Tensor
    """Time of the pulse center after `delay` [s]."""

    time: torch.Tensor | None = None
    """Sample times `(n,)` after `delay` [s], or None for samples every `dwell`."""

    dwell: torch.Tensor = field(default_factory=lambda: torch.tensor(1e-6, dtype=torch.float64))
    """Sample spacing [s] without `time`, independent of the RF raster. With `time`, the length of the
    cells the PDG model splits the pulse into, and the hold time of a single sample."""

    delay: torch.Tensor = field(default_factory=_zero)
    """Delay after the start of the block [s]."""

    dead_time: torch.Tensor = field(default_factory=_zero)
    """Time before the pulse that the RF system needs [s]; not stored in Pulseq files."""

    ringdown_time: torch.Tensor = field(default_factory=_zero)
    """Time after the pulse that the RF system needs [s], part of the event duration; not stored in Pulseq files."""

    freq_ppm: torch.Tensor = field(default_factory=_zero)
    """Frequency offset relative to the Larmor frequency [ppm]."""

    phase_ppm: torch.Tensor = field(default_factory=_zero)
    """Phase offset [ppm of the Larmor frequency, in rad], as in Pulseq."""

    freq_offset: torch.Tensor = field(default_factory=_zero)
    """Frequency offset [Hz]."""

    phase_offset: torch.Tensor = field(default_factory=_zero)
    """Phase offset [rad]."""

    use: str = 'undefined'
    """Pulseq RF use, see `RF_USES`."""

    _plain: ClassVar[frozenset[str]] = frozenset({'use'})

    def __post_init__(self) -> None:
        """Check the use."""
        if self.use not in RF_USES:
            raise ValueError(f'Unknown RF use {self.use!r}, use one of {RF_USES}')

    @property
    def explicit(self) -> bool:
        """Whether the samples are at explicit times: `time` with at least two samples."""
        return self.time is not None and len(self.time) > 1

    @property
    def sample_times(self) -> torch.Tensor:
        """Sample times after `delay` [s]."""
        if self.time is not None:
            return self.time
        n = len(self.signal)
        return (torch.arange(n, dtype=torch.float64, device=self.signal.device) + 0.5) * self.dwell.to(
            self.signal.device
        )

    @property
    def duration(self) -> torch.Tensor:
        """Duration of the pulse shape [s]: ``n · dwell``, or the last explicit sample time."""
        if self.time is not None and self.explicit:
            return self.time[-1]
        return len(self.signal) * self.dwell.to(self.signal.device)

    @property
    def amplitude(self) -> torch.Tensor:
        """Peak magnitude of the signal [Hz]; setting it rescales the signal."""
        return self.signal.abs().max()

    @amplitude.setter
    def amplitude(self, value: Scalar) -> None:
        peak = self.signal.detach().abs().max()
        target = value.detach().item() if isinstance(value, torch.Tensor) else value
        if float(peak) == 0 and target != 0:
            raise ValueError('Cannot set a nonzero amplitude on a zero RF signal')
        self.signal = self.signal / torch.where(peak > 0, peak, 1) * value

    @property
    def end(self) -> torch.Tensor:
        """End of the pulse after the start of the block, including the ringdown time [s]."""
        return self.delay + self.duration + self.ringdown_time

    def integral(self) -> torch.Tensor:
        """Get the complex integral of the pulse, ``∫ signal dt`` [rad / 2π]."""
        return rf_integrals([self])[0]

    @property
    def flip_angle(self) -> torch.Tensor:
        """Flip angle [rad]."""
        return 2 * math.pi * self.integral().abs()

    def carrier(self, larmor_frequency: float | None = None) -> tuple[torch.Tensor, torch.Tensor]:
        """Get the carrier frequency and its phase at the pulse center, as Pulseq defines them.

        The pulse is ``signal(t) · exp(i (phase_offset + 2π f t))`` with ``t`` from the start of the shape, so
        the phase at the center is ``phase_offset + 2π f center`` (as ``pypulseq.Sequence.rf_times``). A phase
        ramp of the shape and a frequency offset are the same thing. Pulseq's spins precess as ``exp(+2πi f t)``,
        as raw scanner data do; the simulation returns the conjugate, k-space as `mr2.data.KData` holds it
        (see `mr1.pdg.lowering`).

        Parameters
        ----------
        larmor_frequency
            Larmor frequency [Hz], for the ppm offsets. None ignores them.

        Returns
        -------
            Frequency offset [Hz] and phase at the pulse center [rad].
        """
        frequency, phase = self.offsets(larmor_frequency)
        return frequency, phase + 2 * math.pi * frequency * self.center

    def offsets(self, larmor_frequency: float | None = None) -> tuple[torch.Tensor, torch.Tensor]:
        """Get the frequency [Hz] and phase [rad] offsets, with the ppm terms if the Larmor frequency is given."""
        if larmor_frequency is None:
            return self.freq_offset, self.phase_offset
        scale = 1e-6 * larmor_frequency
        return self.freq_offset + self.freq_ppm * scale, self.phase_offset + self.phase_ppm * scale


def trapezoid_corners(
    delay: torch.Tensor, rise: torch.Tensor, flat: torch.Tensor, fall: torch.Tensor, amplitude: torch.Tensor
) -> tuple[torch.Tensor, torch.Tensor]:
    """Get corner times and amplitudes `(..., 4)` of trapezoids with broadcastable parameters.

    Parameters
    ----------
    delay, rise, flat, fall
        Delay, ramp-up, flat-top and ramp-down times [s].
    amplitude
        Flat-top amplitude [Hz/m].

    Returns
    -------
        Corner times [s] and amplitudes [Hz/m].
    """
    t1 = delay + rise
    t2 = t1 + flat
    zero = torch.zeros_like(amplitude)
    return torch.stack((delay, t1, t2, t2 + fall), -1), torch.stack((zero, amplitude, amplitude, zero), -1)


@dataclass(eq=False)
class TrapezoidGradient(Event):
    """A trapezoidal gradient on one channel."""

    amplitude: torch.Tensor
    """Flat-top amplitude [Hz/m]."""

    rise_time: torch.Tensor
    """Ramp-up time [s]."""

    flat_time: torch.Tensor
    """Flat-top time [s]."""

    fall_time: torch.Tensor
    """Ramp-down time [s]."""

    delay: torch.Tensor = field(default_factory=_zero)
    """Delay after the start of the block [s]."""

    channel: str = field(kw_only=True)
    """Gradient channel ``'x'``, ``'y'`` or ``'z'``, where `Block` places it."""

    _plain: ClassVar[frozenset[str]] = frozenset({'channel'})

    def __post_init__(self) -> None:
        """Check the channel."""
        if self.channel not in GRADIENT_CHANNELS:
            raise ValueError(f"A gradient channel is 'x', 'y' or 'z', got {self.channel!r}")

    @property
    def area(self) -> torch.Tensor:
        """Total gradient moment [1/m]; setting it rescales the amplitude, as pypulseq scripts expect."""
        return self.amplitude * (self.flat_time + (self.rise_time + self.fall_time) / 2)

    @area.setter
    def area(self, value: Scalar) -> None:
        self.amplitude = value / (self.flat_time + (self.rise_time + self.fall_time) / 2)

    @property
    def flat_area(self) -> torch.Tensor:
        """Gradient moment of the flat top [1/m]; setting it rescales the amplitude."""
        return self.amplitude * self.flat_time

    @flat_area.setter
    def flat_area(self, value: Scalar) -> None:
        self.amplitude = value / self.flat_time

    @property
    def duration(self) -> torch.Tensor:
        """Duration of the trapezoid without its delay [s]."""
        return self.rise_time + self.flat_time + self.fall_time

    @property
    def end(self) -> torch.Tensor:
        """End of the gradient after the start of the block [s]."""
        return self.delay + self.duration

    @property
    def first(self) -> torch.Tensor:
        """Amplitude at the start [Hz/m]."""
        return torch.zeros_like(self.amplitude)

    @property
    def last(self) -> torch.Tensor:
        """Amplitude at the end [Hz/m]."""
        return torch.zeros_like(self.amplitude)

    def corners(self) -> tuple[torch.Tensor, torch.Tensor]:
        """Get corner times after the start of the block [s] and amplitudes [Hz/m] of the waveform."""
        return trapezoid_corners(self.delay, self.rise_time, self.flat_time, self.fall_time, self.amplitude)

    def sample(self, times: torch.Tensor) -> torch.Tensor:
        """Get the waveform at times after the start of the block [Hz/m]; 0 outside."""
        return interp(times, *self.corners())


@dataclass(eq=False)
class ArbitraryGradient(Event):
    """An arbitrary gradient or extended trapezoid on one channel: `waveform` [Hz/m], played piecewise linearly.

    - `time` given (extended trapezoid): samples at these times.
    - otherwise: samples every `dwell`, at ``(i + 0.5) · dwell``, or with `oversampled` at
      ``(i + 1) · dwell``; `first` and `last` are the values at the start and end.
    """

    waveform: torch.Tensor
    """Samples `(n,)` [Hz/m]."""

    first: torch.Tensor
    """Amplitude at the start [Hz/m]."""

    last: torch.Tensor
    """Amplitude at the end [Hz/m]."""

    time: torch.Tensor | None = None
    """Sample times `(n,)` after `delay` [s], or None for samples on the gradient raster."""

    oversampled: bool = False
    """Samples on the raster step edges and centers (Pulseq time shape ID -1, `dwell` half the raster);
    only without `time`."""

    dwell: torch.Tensor = field(default_factory=lambda: torch.tensor(1e-5, dtype=torch.float64))
    """Sample spacing [s] without `time`, independent of the gradient raster."""

    delay: torch.Tensor = field(default_factory=_zero)
    """Delay after the start of the block [s]."""

    channel: str = field(kw_only=True)
    """Gradient channel ``'x'``, ``'y'`` or ``'z'``, where `Block` places it."""

    _plain: ClassVar[frozenset[str]] = frozenset({'oversampled', 'channel'})

    def __post_init__(self) -> None:
        """Check the channel."""
        if self.channel not in GRADIENT_CHANNELS:
            raise ValueError(f"A gradient channel is 'x', 'y' or 'z', got {self.channel!r}")

    @property
    def sample_times(self) -> torch.Tensor:
        """Sample times after `delay` [s]."""
        if self.time is not None:
            return self.time
        index = torch.arange(len(self.waveform), dtype=torch.float64, device=self.waveform.device)
        return (index + (1 if self.oversampled else 0.5)) * self.dwell.to(self.waveform.device)

    @property
    def duration(self) -> torch.Tensor:
        """Duration of the waveform [s]."""
        if self.time is not None:
            return self.time[-1]
        n = len(self.waveform)
        return (n + 1 if self.oversampled else n) * self.dwell.to(self.waveform.device)

    @property
    def amplitude(self) -> torch.Tensor:
        """Peak magnitude of the waveform [Hz/m]; setting it rescales the waveform, first and last."""
        return self.waveform.abs().max()

    @amplitude.setter
    def amplitude(self, value: Scalar) -> None:
        peak = self.waveform.detach().abs().max()
        target = value.detach().item() if isinstance(value, torch.Tensor) else value
        if float(peak) == 0 and target != 0:
            raise ValueError('Cannot set a nonzero amplitude on a zero gradient waveform')
        scale = value / torch.where(peak > 0, peak, 1)
        self.waveform, self.first, self.last = self.waveform * scale, self.first * scale, self.last * scale

    @property
    def end(self) -> torch.Tensor:
        """End of the gradient after the start of the block [s]."""
        return self.delay + self.duration.to(self.delay.device, torch.float64)

    def corners(self) -> tuple[torch.Tensor, torch.Tensor]:
        """Get corner times after the start of the block [s] and amplitudes [Hz/m] of the waveform."""
        if self.time is not None:
            return self.delay + self.time, self.waveform
        duration = self.duration.reshape(1)
        times = torch.cat((torch.zeros_like(duration), self.sample_times, duration))
        values = (self.first.reshape(1).to(self.waveform), self.waveform, self.last.reshape(1).to(self.waveform))
        return self.delay + times, torch.cat(values)

    def sample(self, times: torch.Tensor) -> torch.Tensor:
        """Get the piecewise-linear waveform at times after the start of the block [Hz/m]; 0 outside."""
        return interp(times, *self.corners())

    def resample(self, raster: float) -> torch.Tensor:
        """Get samples at the centers of the steps of `raster` after `delay` [Hz/m], e.g. to join waveforms.

        The waveform itself if it is already sampled there; otherwise the piecewise-linear waveform at
        the step centers (as ``pypulseq.points_to_waveform``).
        """
        if self.time is None and not self.oversampled and math.isclose(float(self.dwell.detach()), raster):
            return self.waveform
        steps = round(float(self.duration.detach()) / raster)
        centers = (torch.arange(steps, dtype=torch.float64, device=self.waveform.device) + 0.5) * raster
        return self.sample(self.delay + centers)

    @property
    def area(self) -> torch.Tensor:
        """Total gradient moment [1/m] of the piecewise-linear waveform."""
        times, values = self.corners()
        return torch.trapezoid(values, times)


@dataclass(eq=False)
class ADC(Event):
    """An ADC event: sample i at ``delay + (i + 0.5) · dwell``."""

    num_samples: int
    """Number of samples."""

    dwell: torch.Tensor
    """Dwell time [s]."""

    delay: torch.Tensor = field(default_factory=_zero)
    """Delay after the start of the block [s]."""

    dead_time: torch.Tensor = field(default_factory=_zero)
    """Time after the samples that the receiver needs [s], part of the event duration; not stored in Pulseq files."""

    freq_ppm: torch.Tensor = field(default_factory=_zero)
    """Frequency offset relative to the Larmor frequency [ppm]."""

    phase_ppm: torch.Tensor = field(default_factory=_zero)
    """Phase offset [ppm of the Larmor frequency, in rad], as in Pulseq."""

    freq_offset: torch.Tensor = field(default_factory=_zero)
    """Frequency offset [Hz]."""

    phase_offset: torch.Tensor = field(default_factory=_zero)
    """Phase offset [rad]."""

    phase_modulation: torch.Tensor | None = None
    """Additional phase of each sample `(num_samples,)` [rad], or None."""

    _plain: ClassVar[frozenset[str]] = frozenset({'num_samples'})

    @property
    def duration(self) -> torch.Tensor:
        """Duration of the ADC samples without delay or dead time [s]."""
        return self.num_samples * self.dwell

    @property
    def end(self) -> torch.Tensor:
        """End of the ADC after the start of the block, including the dead time [s]."""
        return self.delay + self.duration + self.dead_time

    def offsets(self, larmor_frequency: float | None = None) -> tuple[torch.Tensor, torch.Tensor]:
        """Get the receiver frequency and phase offsets.

        Parameters
        ----------
        larmor_frequency
            Larmor frequency [Hz], for the ppm offsets. None ignores them.

        Returns
        -------
            Frequency offset [Hz] and phase offset [rad].
        """
        if larmor_frequency is None:
            return self.freq_offset, self.phase_offset
        scale = 1e-6 * larmor_frequency
        return self.freq_offset + self.freq_ppm * scale, self.phase_offset + self.phase_ppm * scale


@dataclass(eq=False)
class Delay(Event):
    """A minimum block duration, like ``pypulseq.make_delay``."""

    delay: torch.Tensor
    """Minimum duration of the block [s]."""

    @property
    def duration(self) -> torch.Tensor:
        """The minimum block duration [s]."""
        return self.delay

    @property
    def end(self) -> torch.Tensor:
        """The minimum block duration [s]."""
        return self.delay


@dataclass(frozen=True)
class Label:
    """A Pulseq label operation: set a label to a value, or increment it."""

    label: str
    """Label name, see `LABEL_COUNTERS` and `LABEL_FLAGS`."""

    value: int
    """Value to set, or increment; flags are 0 or 1."""

    operation: Literal['SET', 'INC'] = 'SET'
    """``'SET'`` or ``'INC'``."""

    def __post_init__(self) -> None:
        """Check the label, normalizing the spelling ``NOSLC`` and boolean values."""
        label = 'NOSCL' if self.label == 'NOSLC' else self.label
        if label not in LABEL_COUNTERS and label not in LABEL_FLAGS:
            raise ValueError(f'Unknown label {self.label!r}')
        if self.operation not in ('SET', 'INC'):
            raise ValueError(f"A label operation is 'SET' or 'INC', got {self.operation!r}")
        if (label in LABEL_FLAGS or label == 'ONCE') and self.operation == 'INC':
            raise ValueError(f'Label {label} cannot be incremented')
        value = int(self.value)
        if value != self.value:
            raise ValueError(f'Label {label} needs an integer value, got {self.value!r}')
        if label in LABEL_FLAGS and value not in (0, 1):
            raise ValueError(f'Flag {label} must be 0 or 1, got {value}')
        object.__setattr__(self, 'label', label)
        object.__setattr__(self, 'value', value)


@dataclass(eq=False)
class Trigger(Event):
    """A trigger: wait for an input (``kind='input'``, e.g. physio1) or send an output pulse (``kind='output'``)."""

    channel: str
    """Input or output channel, e.g. ``'physio1'`` or ``'osc0'``."""

    delay: torch.Tensor = field(default_factory=_zero)
    """Delay after the start of the block [s]."""

    duration: torch.Tensor = field(default_factory=_zero)
    """Duration of the trigger itself [s], as in pypulseq."""

    kind: Literal['input', 'output'] = 'input'
    """``'input'`` (wait for the trigger) or ``'output'``."""

    _plain: ClassVar[frozenset[str]] = frozenset({'channel', 'kind'})

    def __post_init__(self) -> None:
        """Check the channel."""
        if self.channel not in TRIGGER_CHANNELS.get(self.kind, ()):
            raise ValueError(
                f'An {self.kind} channel is one of {TRIGGER_CHANNELS.get(self.kind)}, got {self.channel!r}'
            )

    @property
    def end(self) -> torch.Tensor:
        """End of the trigger after the start of the block [s]."""
        return self.delay + self.duration


@dataclass(eq=False)
class SoftDelay(Event):
    """A block duration the scanner operator can adjust: ``duration = input / factor + offset``.

    Only in blocks without RF, gradient or ADC events.
    """

    hint: str
    """Name shown on the scanner, e.g. ``'TE'``."""

    num_id: int | None = None
    """Number of the soft delay; blocks with the same number share the input. None: by hint."""

    offset: torch.Tensor = field(default_factory=_zero)
    """Offset [s]."""

    factor: torch.Tensor = field(default_factory=lambda: torch.tensor(1.0, dtype=torch.float64))
    """Divisor of the input."""

    default_duration: torch.Tensor = field(default_factory=lambda: torch.tensor(10e-6, dtype=torch.float64))
    """Block duration without operator input [s]."""

    _plain: ClassVar[frozenset[str]] = frozenset({'hint', 'num_id'})

    @property
    def duration(self) -> torch.Tensor:
        """The default block duration [s]."""
        return self.default_duration

    @property
    def end(self) -> torch.Tensor:
        """The default block duration [s]."""
        return self.default_duration


@dataclass(eq=False)
class RFShim(Event):
    """Transmit weights of the RF pulse in the same block, one complex number per channel (Pulseq's RF shim).

    Channel ``c`` plays the pulse times ``weights[c]``, so the B1 field of the pulse is
    ``Σ_c weights[c] · B1_c`` with the field ``B1_c`` of each channel. A block without a shim plays
    every channel with weight 1; a shim in a block without an RF pulse has no effect.
    """

    weights: torch.Tensor
    """Complex weight of each transmit channel, `(channels,)`: the magnitude scales the channel's pulse, the phase
    adds to its phase like `RF.phase_offset`."""

    def __post_init__(self) -> None:
        """Check the shape and dtype: real or complex weights, kept as they are so that a leaf stays a leaf."""
        if not (self.weights.is_complex() or self.weights.is_floating_point()):
            raise TypeError(f'RF shim weights need a real or complex dtype, got {self.weights.dtype}')
        if self.weights.ndim != 1 or len(self.weights) == 0:
            raise ValueError(f'RF shim weights need shape (channels,), got {tuple(self.weights.shape)}')

    @property
    def channels(self) -> int:
        """Number of transmit channels."""
        return len(self.weights)

    @property
    def end(self) -> torch.Tensor:
        """Zero: a shim does not last."""
        return torch.zeros((), dtype=torch.float64, device=self.weights.device)


Gradient = TrapezoidGradient | ArbitraryGradient
"""A gradient event."""

BlockItem = Event | Label | Scalar | Rotation
"""Anything `mr1.seq.Block.from_events` accepts: an event, a label, a minimum block duration [s] or a rotation."""


def rf_integrals(rfs: list[RF]) -> torch.Tensor:
    """Get the complex integrals ``∫ signal dt`` of RF pulses, batched.

    Each distinct RF object is integrated once. Samples without explicit times weigh one
    dwell; explicit sample times use trapezoidal weights. The integral is differentiable
    with respect to both.

    Parameters
    ----------
    rfs
        The pulses.

    Returns
    -------
        Integrals [rad / 2π], `(len(rfs),)`.
    """
    index: dict[int, int] = {}
    distinct: list[RF] = []
    for rf in rfs:
        if id(rf) not in index:
            index[id(rf)] = len(distinct)
            distinct.append(rf)
    device = distinct[0].signal.device
    lengths = [len(rf.signal) for rf in distinct]
    segment = torch.repeat_interleave(torch.arange(len(distinct), device=device), torch.tensor(lengths, device=device))
    signal = torch.cat([rf.signal.to(device, torch.complex128) for rf in distinct])
    # Quadrature weights: half the gaps to the neighbors within the same pulse (trapezoidal rule).
    times = torch.cat([rf.sample_times.to(device=device, dtype=torch.float64) for rf in distinct])
    same = segment[1:] == segment[:-1]
    gaps = torch.where(same, times.diff(), 0.0)
    trapezoid = (torch.cat((gaps, gaps.new_zeros(1))) + torch.cat((gaps.new_zeros(1), gaps))) / 2
    dwell = torch.stack([rf.dwell.to(device, torch.float64) for rf in distinct])[segment]
    explicit = torch.tensor([rf.explicit for rf in distinct], device=device)[segment]
    weights = torch.where(explicit, trapezoid, dwell)
    integrals = signal.new_zeros(len(distinct)).index_add(0, segment, signal * weights)
    return integrals[torch.tensor([index[id(rf)] for rf in rfs], device=device)]
