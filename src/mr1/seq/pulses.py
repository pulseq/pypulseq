"""RF pulse constructors and calculations with the names and arguments of pypulseq's, returning `RF` events.

Shapes and times are computed in torch from the arguments, so tensor flip angles, durations and delays stay
differentiable; the number of samples is a number, and the sample spacing follows the duration.
"""

from __future__ import annotations

import math
from collections.abc import Sequence as SequenceType
from typing import Literal, overload

import torch

from mr1._warn import warn
from mr1.seq.events import EPS, RF, Scalar, TrapezoidGradient, as_float64, interp, peak_center
from mr1.seq.make import make_trapezoid, raise_delay_to_dead_time
from mr1.seq.system import Opts, round_to_raster


def _dwell(dwell: float | None, system: Opts) -> float:
    """Get the sample spacing of a pulse [s]: `dwell`, or the RF raster."""
    if dwell is None:
        if system.rf_raster_time is None:
            raise ValueError('Without an RF raster, give the dwell (sample spacing) of a pulse')
        dwell = system.rf_raster_time
    if not 0 < dwell < math.inf:
        raise ValueError('The dwell time must be finite and positive')
    return dwell


def _following(duration: torch.Tensor, dwell: float, n: int) -> torch.Tensor:
    """Get `dwell` with the derivative of ``duration / n``: n samples that stretch with the duration."""
    follows = duration / n
    return torch.tensor(dwell, dtype=torch.float64, device=duration.device) + (follows - follows.detach())


def _rf(
    signal: torch.Tensor,
    dwell: Scalar,
    center: Scalar,
    *,
    delay: Scalar,
    system: Opts,
    freq_offset: Scalar,
    phase_offset: Scalar,
    freq_ppm: Scalar,
    phase_ppm: Scalar,
    use: str,
) -> RF:
    """Make an RF event of samples every ``dwell``, each held for one dwell time."""
    delay = as_float64(delay)
    if not float(delay.detach()) >= 0:
        raise ValueError('The delay must be nonnegative')
    return RF(
        signal=signal.to(torch.complex128),
        center=as_float64(center),
        dwell=as_float64(dwell),
        delay=delay,
        dead_time=as_float64(system.rf_dead_time),
        ringdown_time=as_float64(system.rf_ringdown_time),
        freq_offset=as_float64(freq_offset),
        phase_offset=as_float64(phase_offset),
        freq_ppm=as_float64(freq_ppm),
        phase_ppm=as_float64(phase_ppm),
        use=use,
    )


def _slice_select(
    rf: RF,
    bandwidth: Scalar,
    slice_thickness: float | None,
    duration: torch.Tensor,
    center_pos: Scalar,
    system: Opts,
    max_grad: float | None,
    max_slew: float | None,
    channel: str = 'z',
) -> tuple[TrapezoidGradient, TrapezoidGradient]:
    """Make the slice-select gradient of a pulse and its rephaser, on the gradient `channel`.

    The pulse is delayed onto the flat top; call `raise_delay_to_dead_time` first so the gradient
    delay stays on the gradient raster.
    """
    if slice_thickness is None or not slice_thickness > 0:
        raise ValueError('A slice thickness is needed for the slice-select gradient')
    area = bandwidth / slice_thickness * duration
    gz = make_trapezoid(
        channel, flat_time=duration, flat_area=area, max_grad=max_grad, max_slew=max_slew, system=system
    )
    rephaser = make_trapezoid(
        channel,
        area=-area * (1 - center_pos) - 0.5 * (gz.area - area),
        max_grad=max_grad,
        max_slew=max_slew,
        system=system,
    )
    if float(rf.delay.detach()) > float(gz.rise_time.detach()):
        gz.delay = round_to_raster(rf.delay - gz.rise_time, system.grad_raster_time, 'ceil')
    if float(rf.delay.detach()) < float((gz.rise_time + gz.delay).detach()):
        rf.delay = gz.rise_time + gz.delay
    return gz, rephaser


def _windowed_pulse(
    shape: str,
    *,
    flip_angle: Scalar,
    apodization: float,
    bandwidth: Scalar,
    center_pos: float,
    delay: Scalar,
    dwell: float | None,
    duration: torch.Tensor,
    freq_offset: Scalar,
    max_grad: float | None,
    max_slew: float | None,
    phase_offset: Scalar,
    return_gz: bool,
    slice_thickness: float | None,
    system: Opts | None,
    use: str,
    freq_ppm: Scalar,
    phase_ppm: Scalar,
) -> RF | tuple[RF, TrapezoidGradient, TrapezoidGradient]:
    """Make a windowed sinc or Gaussian pulse, normalized to the flip angle."""
    system = system or Opts()
    if not 0 <= center_pos <= 1 or not 0 <= apodization <= 1:
        raise ValueError('center_pos and apodization must lie in [0, 1]')
    dwell = _dwell(dwell, system)
    n = round(float(duration.detach()) / dwell)
    if n < 1:
        raise ValueError('The pulse needs at least one sample: the duration is shorter than the dwell time')
    spacing = _following(duration, dwell, n)
    t = (torch.arange(n, dtype=torch.float64, device=duration.device) + 0.5) * spacing - duration * center_pos
    window = 1 - apodization + apodization * torch.cos(2 * math.pi * t / duration)
    profile = torch.sinc(bandwidth * t) if shape == 'sinc' else torch.exp(-math.pi * (bandwidth * t) ** 2)
    normalized = window * profile / ((window * profile).sum() * spacing * 2 * math.pi)
    rf = _rf(
        normalized * as_float64(flip_angle),
        spacing,
        duration * center_pos,
        delay=delay,
        system=system,
        use=use,
        freq_offset=freq_offset,
        phase_offset=phase_offset,
        freq_ppm=freq_ppm,
        phase_ppm=phase_ppm,
    )
    raise_delay_to_dead_time(rf)
    if not return_gz:
        return rf
    gz, gzr = _slice_select(rf, bandwidth, slice_thickness, duration, center_pos, system, max_grad, max_slew)
    return rf, gz, gzr


def make_block_pulse(
    flip_angle: Scalar,
    *,
    delay: Scalar = 0.0,
    duration: Scalar | None = None,
    bandwidth: float | None = None,
    time_bw_product: float | None = None,
    freq_offset: Scalar = 0.0,
    phase_offset: Scalar = 0.0,
    system: Opts | None = None,
    use: str = 'undefined',
    freq_ppm: Scalar = 0.0,
    phase_ppm: Scalar = 0.0,
) -> RF:
    """Create a rectangular RF pulse, like ``pypulseq.make_block_pulse``.

    Parameters
    ----------
    flip_angle
        Flip angle [rad].
    delay
        Delay after the start of the block [s]; at least the RF dead time.
    duration
        Pulse duration [s]. Or give `bandwidth` (and `time_bw_product`); neither: 4 ms.
    bandwidth, time_bw_product
        Bandwidth [Hz] and time-bandwidth product; the duration is ``time_bw_product / bandwidth``
        or ``1 / (4 bandwidth)``.
    freq_offset, phase_offset, freq_ppm, phase_ppm
        Frequency [Hz] and phase [rad] offsets, and their parts relative to the Larmor frequency [ppm].
    system
        System limits.
    use
        RF use, see `mr1.seq.events.RF_USES`.
    """
    delay = as_float64(delay)
    system = system or Opts()
    if duration is not None and bandwidth is not None:
        raise ValueError('Give either the duration or the bandwidth of a block pulse, not both')
    if duration is None and bandwidth is None:
        warn('Using the default duration of 4 ms for a block pulse')
        duration = 4e-3
    elif duration is None:
        assert bandwidth is not None
        if not bandwidth > 0:
            raise ValueError('The bandwidth of a block pulse must be positive')
        duration = time_bw_product / bandwidth if time_bw_product else 1 / (4 * bandwidth)
    duration = as_float64(duration)
    if not float(duration.detach()) > 0:
        raise ValueError('The duration of a block pulse must be positive')
    if float(delay.detach()) < 0:
        raise ValueError('The delay must be nonnegative')
    shape_dur = round_to_raster(duration, system.rf_raster_time)  # the corners of the rectangle, on the raster
    if not float(shape_dur.detach()) > 0:
        raise ValueError('The duration of a block pulse must be at least half an RF raster step')
    amplitude = as_float64(flip_angle) / (2 * math.pi * shape_dur)
    rf = _rf(
        amplitude * torch.ones(2, dtype=torch.float64),
        system.rf_raster_time or 1e-6,  # the length of the simulated cells
        shape_dur / 2,
        delay=delay,
        system=system,
        freq_offset=freq_offset,
        phase_offset=phase_offset,
        freq_ppm=freq_ppm,
        phase_ppm=phase_ppm,
        use=use,
    )
    rf.time = torch.stack((torch.zeros_like(shape_dur), shape_dur))  # the two corners of the rectangle
    raise_delay_to_dead_time(rf)
    return rf


@overload
def make_sinc_pulse(
    flip_angle: Scalar,
    *,
    apodization: float = 0.0,
    delay: Scalar = 0.0,
    duration: Scalar = 4e-3,
    dwell: Scalar | None = None,
    center_pos: float = 0.5,
    freq_offset: Scalar = 0.0,
    max_grad: float | None = None,
    max_slew: float | None = None,
    phase_offset: Scalar = 0.0,
    return_gz: Literal[False] = False,
    slice_thickness: float | None = None,
    system: Opts | None = None,
    time_bw_product: float = 4.0,
    use: str = 'undefined',
    freq_ppm: Scalar = 0.0,
    phase_ppm: Scalar = 0.0,
) -> RF: ...
@overload
def make_sinc_pulse(
    flip_angle: Scalar,
    *,
    apodization: float = 0.0,
    delay: Scalar = 0.0,
    duration: Scalar = 4e-3,
    dwell: Scalar | None = None,
    center_pos: float = 0.5,
    freq_offset: Scalar = 0.0,
    max_grad: float | None = None,
    max_slew: float | None = None,
    phase_offset: Scalar = 0.0,
    return_gz: Literal[True],
    slice_thickness: float | None = None,
    system: Opts | None = None,
    time_bw_product: float = 4.0,
    use: str = 'undefined',
    freq_ppm: Scalar = 0.0,
    phase_ppm: Scalar = 0.0,
) -> tuple[RF, TrapezoidGradient, TrapezoidGradient]: ...
def make_sinc_pulse(
    flip_angle: Scalar,
    *,
    apodization: float = 0.0,
    delay: Scalar = 0.0,
    duration: Scalar = 4e-3,
    dwell: Scalar | None = None,
    center_pos: float = 0.5,
    freq_offset: Scalar = 0.0,
    max_grad: float | None = None,
    max_slew: float | None = None,
    phase_offset: Scalar = 0.0,
    return_gz: bool = False,
    slice_thickness: float | None = None,
    system: Opts | None = None,
    time_bw_product: float = 4.0,
    use: str = 'undefined',
    freq_ppm: Scalar = 0.0,
    phase_ppm: Scalar = 0.0,
) -> RF | tuple[RF, TrapezoidGradient, TrapezoidGradient]:
    """Create a windowed sinc pulse, optionally with its slice-select gradient, like ``pypulseq.make_sinc_pulse``.

    Parameters
    ----------
    flip_angle
        Flip angle [rad].
    apodization
        Hanning-like window, 0 (none) to 1.
    delay
        Delay after the start of the block [s]; at least the RF dead time.
    duration
        Pulse duration [s].
    dwell
        Sample spacing [s]; None: the RF raster (needed without one).
    center_pos
        Position of the center within the pulse, 0 to 1.
    freq_offset, phase_offset, freq_ppm, phase_ppm
        Frequency [Hz] and phase [rad] offsets, and their parts relative to the Larmor frequency [ppm].
    max_grad, max_slew
        Limits of the slice-select gradient [Hz/m, Hz/m/s]; None: those of `system`.
    return_gz
        Also return the slice-select gradient and its rephaser, on channel z.
    slice_thickness
        Slice thickness [m], needed with `return_gz`.
    system
        System limits.
    time_bw_product
        Time-bandwidth product.
    use
        RF use, see `mr1.seq.events.RF_USES`.
    """
    duration = as_float64(duration)
    dwell = None if dwell is None else float(dwell)
    if not 0 < float(duration.detach()) < math.inf:
        raise ValueError('The duration of a pulse must be finite and positive')
    return _windowed_pulse(
        'sinc', flip_angle=flip_angle, apodization=apodization, bandwidth=time_bw_product / duration,
        center_pos=center_pos, delay=delay, dwell=dwell, duration=duration, freq_offset=freq_offset,
        max_grad=max_grad, max_slew=max_slew, phase_offset=phase_offset, return_gz=return_gz,
        slice_thickness=slice_thickness, system=system, use=use, freq_ppm=freq_ppm, phase_ppm=phase_ppm,
    )  # fmt: skip


@overload
def make_gauss_pulse(
    flip_angle: Scalar,
    *,
    apodization: float = 0.0,
    bandwidth: float | None = None,
    center_pos: float = 0.5,
    delay: Scalar = 0.0,
    dwell: Scalar | None = None,
    duration: Scalar = 4e-3,
    freq_offset: Scalar = 0.0,
    max_grad: float | None = None,
    max_slew: float | None = None,
    phase_offset: Scalar = 0.0,
    return_gz: Literal[False] = False,
    slice_thickness: float | None = None,
    system: Opts | None = None,
    time_bw_product: float = 4.0,
    use: str = 'undefined',
    freq_ppm: Scalar = 0.0,
    phase_ppm: Scalar = 0.0,
) -> RF: ...
@overload
def make_gauss_pulse(
    flip_angle: Scalar,
    *,
    apodization: float = 0.0,
    bandwidth: float | None = None,
    center_pos: float = 0.5,
    delay: Scalar = 0.0,
    dwell: Scalar | None = None,
    duration: Scalar = 4e-3,
    freq_offset: Scalar = 0.0,
    max_grad: float | None = None,
    max_slew: float | None = None,
    phase_offset: Scalar = 0.0,
    return_gz: Literal[True],
    slice_thickness: float | None = None,
    system: Opts | None = None,
    time_bw_product: float = 4.0,
    use: str = 'undefined',
    freq_ppm: Scalar = 0.0,
    phase_ppm: Scalar = 0.0,
) -> tuple[RF, TrapezoidGradient, TrapezoidGradient]: ...
def make_gauss_pulse(
    flip_angle: Scalar,
    *,
    apodization: float = 0.0,
    bandwidth: float | None = None,
    center_pos: float = 0.5,
    delay: Scalar = 0.0,
    dwell: Scalar | None = None,
    duration: Scalar = 4e-3,
    freq_offset: Scalar = 0.0,
    max_grad: float | None = None,
    max_slew: float | None = None,
    phase_offset: Scalar = 0.0,
    return_gz: bool = False,
    slice_thickness: float | None = None,
    system: Opts | None = None,
    time_bw_product: float = 4.0,
    use: str = 'undefined',
    freq_ppm: Scalar = 0.0,
    phase_ppm: Scalar = 0.0,
) -> RF | tuple[RF, TrapezoidGradient, TrapezoidGradient]:
    """Create a Gaussian pulse, optionally with its slice-select gradient, like ``pypulseq.make_gauss_pulse``.

    The arguments are those of `make_sinc_pulse`; `bandwidth` [Hz], if given, replaces
    ``time_bw_product / duration``.
    """
    duration = as_float64(duration)
    dwell = None if dwell is None else float(dwell)
    if not 0 < float(duration.detach()) < math.inf:
        raise ValueError('The duration of a pulse must be finite and positive')
    bandwidth_t = time_bw_product / duration if bandwidth is None else as_float64(bandwidth)
    return _windowed_pulse(
        'gauss', flip_angle=flip_angle, apodization=apodization, bandwidth=bandwidth_t,
        center_pos=center_pos, delay=delay, dwell=dwell, duration=duration, freq_offset=freq_offset,
        max_grad=max_grad, max_slew=max_slew, phase_offset=phase_offset, return_gz=return_gz,
        slice_thickness=slice_thickness, system=system, use=use, freq_ppm=freq_ppm, phase_ppm=phase_ppm,
    )  # fmt: skip


@overload
def make_arbitrary_rf(
    signal: torch.Tensor | SequenceType[complex],
    flip_angle: Scalar,
    *,
    bandwidth: float | None = None,
    delay: Scalar = 0.0,
    dwell: Scalar | None = None,
    freq_offset: Scalar = 0.0,
    max_grad: float | None = None,
    max_slew: float | None = None,
    phase_offset: Scalar = 0.0,
    return_gz: Literal[False] = False,
    slice_thickness: float | None = None,
    system: Opts | None = None,
    time_bw_product: float | None = None,
    use: str = 'undefined',
    freq_ppm: Scalar = 0.0,
    phase_ppm: Scalar = 0.0,
    center: float | None = None,
) -> RF: ...
@overload
def make_arbitrary_rf(
    signal: torch.Tensor | SequenceType[complex],
    flip_angle: Scalar,
    *,
    bandwidth: float | None = None,
    delay: Scalar = 0.0,
    dwell: Scalar | None = None,
    freq_offset: Scalar = 0.0,
    max_grad: float | None = None,
    max_slew: float | None = None,
    phase_offset: Scalar = 0.0,
    return_gz: Literal[True],
    slice_thickness: float | None = None,
    system: Opts | None = None,
    time_bw_product: float | None = None,
    use: str = 'undefined',
    freq_ppm: Scalar = 0.0,
    phase_ppm: Scalar = 0.0,
    center: float | None = None,
) -> tuple[RF, TrapezoidGradient, TrapezoidGradient]: ...
def make_arbitrary_rf(
    signal: torch.Tensor | SequenceType[complex],
    flip_angle: Scalar,
    *,
    bandwidth: float | None = None,
    delay: Scalar = 0.0,
    dwell: Scalar | None = None,
    freq_offset: Scalar = 0.0,
    max_grad: float | None = None,
    max_slew: float | None = None,
    phase_offset: Scalar = 0.0,
    return_gz: bool = False,
    slice_thickness: float | None = None,
    system: Opts | None = None,
    time_bw_product: float | None = None,
    use: str = 'undefined',
    freq_ppm: Scalar = 0.0,
    phase_ppm: Scalar = 0.0,
    center: float | None = None,
) -> RF | tuple[RF, TrapezoidGradient, TrapezoidGradient]:
    """Create a pulse from samples, optionally with its slice-select gradient, like ``pypulseq.make_arbitrary_rf``.

    Parameters
    ----------
    signal
        Complex samples, every `dwell`.
    flip_angle
        Flip angle [rad]; the signal is scaled to it.
    bandwidth, time_bw_product
        Bandwidth [Hz] (or ``time_bw_product / duration``) of the slice-select gradient; give one with `return_gz`.
    delay
        Delay after the start of the block [s]; at least the RF dead time.
    dwell
        Sample spacing [s]; None: the RF raster (needed without one).
    freq_offset, phase_offset, freq_ppm, phase_ppm
        Frequency [Hz] and phase [rad] offsets, and their parts relative to the Larmor frequency [ppm].
    max_grad, max_slew
        Limits of the slice-select gradient [Hz/m, Hz/m/s]; None: those of `system`.
    return_gz
        Also return the slice-select gradient and its rephaser.
    slice_thickness
        Slice thickness [m], needed with `return_gz`.
    system
        System limits.
    use
        RF use, see `mr1.seq.events.RF_USES`.
    center
        Time of the pulse center [s]; None: at the peak.
    """
    system = system or Opts()
    dwell = as_float64(_dwell(None, system) if dwell is None else dwell)
    if not 0 < float(dwell.detach()) < math.inf:
        raise ValueError('The dwell time must be finite and positive')
    samples = torch.as_tensor(signal).flatten().to(torch.complex128)
    if len(samples) == 0:
        raise ValueError('The signal must not be empty')
    if samples.sum() == 0:
        raise ValueError('The signal must not sum to zero: it is scaled to the flip angle')
    samples = samples / (samples.sum() * dwell).abs() * as_float64(flip_angle) / (2 * math.pi)
    duration = len(samples) * dwell
    times = (torch.arange(len(samples), dtype=torch.float64) + 0.5) * dwell
    if center is None:
        middle = peak_center(samples, times)
    else:
        middle = torch.minimum(torch.clamp_min(as_float64(center), 0.0), duration)
    rf = _rf(
        samples,
        dwell,
        middle,
        delay=delay,
        system=system,
        freq_offset=freq_offset,
        phase_offset=phase_offset,
        freq_ppm=freq_ppm,
        phase_ppm=phase_ppm,
        use=use,
    )
    raise_delay_to_dead_time(rf)
    if not return_gz:
        return rf
    sweep: Scalar | None = bandwidth if time_bw_product is None else time_bw_product / duration
    if sweep is None:
        raise ValueError('The slice-select gradient needs bandwidth or time_bw_product')
    gz, gzr = _slice_select(rf, sweep, slice_thickness, duration, middle / duration, system, max_grad, max_slew)
    return rf, gz, gzr


@overload
def make_adiabatic_pulse(
    pulse_type: Literal['hypsec', 'wurst'],
    *,
    adiabaticity: float = 4,
    bandwidth: float = 40000,
    beta: float = 800.0,
    delay: Scalar = 0.0,
    duration: Scalar = 10e-3,
    dwell: Scalar | None = None,
    freq_offset: Scalar = 0.0,
    max_grad: float | None = None,
    max_slew: float | None = None,
    n_fac: int = 40,
    mu: float = 4.9,
    phase_offset: Scalar = 0.0,
    return_gz: Literal[False] = False,
    slice_thickness: float | None = None,
    system: Opts | None = None,
    use: str = 'inversion',
    freq_ppm: Scalar = 0.0,
    phase_ppm: Scalar = 0.0,
) -> RF: ...
@overload
def make_adiabatic_pulse(
    pulse_type: Literal['hypsec', 'wurst'],
    *,
    adiabaticity: float = 4,
    bandwidth: float = 40000,
    beta: float = 800.0,
    delay: Scalar = 0.0,
    duration: Scalar = 10e-3,
    dwell: Scalar | None = None,
    freq_offset: Scalar = 0.0,
    max_grad: float | None = None,
    max_slew: float | None = None,
    n_fac: int = 40,
    mu: float = 4.9,
    phase_offset: Scalar = 0.0,
    return_gz: Literal[True],
    slice_thickness: float | None = None,
    system: Opts | None = None,
    use: str = 'inversion',
    freq_ppm: Scalar = 0.0,
    phase_ppm: Scalar = 0.0,
) -> tuple[RF, TrapezoidGradient, TrapezoidGradient]: ...
def make_adiabatic_pulse(
    pulse_type: Literal['hypsec', 'wurst'],
    *,
    adiabaticity: float = 4,
    bandwidth: float = 40000,
    beta: float = 800.0,
    delay: Scalar = 0.0,
    duration: Scalar = 10e-3,
    dwell: Scalar | None = None,
    freq_offset: Scalar = 0.0,
    max_grad: float | None = None,
    max_slew: float | None = None,
    n_fac: int = 40,
    mu: float = 4.9,
    phase_offset: Scalar = 0.0,
    return_gz: bool = False,
    slice_thickness: float | None = None,
    system: Opts | None = None,
    use: str = 'inversion',
    freq_ppm: Scalar = 0.0,
    phase_ppm: Scalar = 0.0,
) -> RF | tuple[RF, TrapezoidGradient, TrapezoidGradient]:
    """Create a hyperbolic-secant or WURST adiabatic pulse, like ``pypulseq.make_adiabatic_pulse``.

    Parameters
    ----------
    pulse_type
        ``'hypsec'`` or ``'wurst'``.
    adiabaticity
        Adiabaticity factor; sets the amplitude.
    bandwidth
        Sweep bandwidth of WURST [Hz].
    beta, mu
        Hyperbolic secant parameters: modulation [1/s] and sweep factor.
    delay
        Delay after the start of the block [s]; at least the RF dead time.
    duration
        Pulse duration [s].
    dwell
        Sample spacing [s]; None: the RF raster (needed without one).
    freq_offset, phase_offset, freq_ppm, phase_ppm
        Frequency [Hz] and phase [rad] offsets, and their parts relative to the Larmor frequency [ppm].
    max_grad, max_slew
        Limits of the slice-select gradient [Hz/m, Hz/m/s]; None: those of `system`.
    n_fac
        Power of the WURST amplitude modulation.
    return_gz
        Also return the slice-select gradient and its rephaser.
    slice_thickness
        Slice thickness [m], needed with `return_gz`.
    system
        System limits.
    use
        RF use, see `mr1.seq.events.RF_USES`.
    """
    duration = as_float64(duration)
    dwell = None if dwell is None else float(dwell)
    system = system or Opts()
    if pulse_type not in ('hypsec', 'wurst'):
        raise ValueError(f"The adiabatic pulse type is 'hypsec' or 'wurst', got {pulse_type!r}")
    if not float(duration.detach()) > 0 or not adiabaticity > 0:
        raise ValueError('The duration and adiabaticity must be positive')
    dwell = _dwell(dwell, system)
    n_raw = round(float(duration.detach()) / dwell + EPS)
    n = n_raw // 4 * 4
    if n < 4:
        raise ValueError('An adiabatic pulse needs at least 4 samples')
    spacing = _following(duration, dwell, n_raw)
    if pulse_type == 'hypsec':
        t = torch.arange(-(n // 2), n // 2, dtype=torch.float64, device=duration.device) / n * duration
        amplitude_mod, frequency_mod = 1 / torch.cosh(beta * t), -mu * beta * torch.tanh(beta * t)
    else:
        t = torch.arange(n, dtype=torch.float64, device=duration.device) * duration / n
        amplitude_mod = 1 - torch.cos(math.pi * t / duration).abs() ** n_fac
        frequencies = torch.linspace(-bandwidth / 2, bandwidth / 2, n, dtype=torch.float64, device=duration.device)
        frequency_mod = frequencies * 2 * math.pi
    phase_mod = torch.cumsum(frequency_mod, 0) * spacing
    # Amplitude, phase and sweep rate where the frequency crosses zero set the scaling and the phase origin.
    i = int(frequency_mod.detach().abs().argmin())
    if float(frequency_mod[i].detach()) == 0:
        phase_zero, amplitude_zero = phase_mod[i], amplitude_mod[i]
        rate = (frequency_mod[i + 1] - frequency_mod[i - 1]).abs() / (2 * spacing)
    else:
        b = 1 if float((frequency_mod[i] * frequency_mod[i + 1]).detach()) < 0 else -1
        f0, f1 = frequency_mod[i], frequency_mod[i + b]
        phase_zero = (phase_mod[i] * f1 - phase_mod[i + b] * f0) / (f1 - f0)
        amplitude_zero = (amplitude_mod[i] * f1 - amplitude_mod[i + b] * f0) / (f1 - f0)
        rate = (f0 - f1).abs() / spacing
    scale = torch.sqrt(rate * adiabaticity) / (2 * math.pi * amplitude_zero)
    samples = scale * torch.polar(amplitude_mod, phase_mod - phase_zero)
    if n != n_raw:
        left = (n_raw - n) // 2
        samples = torch.nn.functional.pad(samples, (left, n_raw - n - left))
    times = (torch.arange(len(samples), dtype=torch.float64, device=duration.device) + 0.5) * spacing
    rf = _rf(
        samples,
        spacing,
        peak_center(samples, times),
        delay=delay,
        system=system,
        freq_offset=freq_offset,
        phase_offset=phase_offset,
        freq_ppm=freq_ppm,
        phase_ppm=phase_ppm,
        use=use,
    )
    raise_delay_to_dead_time(rf)
    if not return_gz:
        return rf
    sweep = mu * beta / math.pi if pulse_type == 'hypsec' else bandwidth
    gz, gzr = _slice_select(rf, sweep, slice_thickness, duration, rf.center / duration, system, max_grad, max_slew)
    return rf, gz, gzr


def calc_rf_bandwidth(rf: RF, cutoff: float = 0.5, df: float = 10.0, dt: float | None = None) -> float:
    """Get the bandwidth of a pulse [Hz]: the width of its spectrum above ``cutoff`` of the peak.

    Like ``pypulseq.calc_rf_bandwidth``; the frequency offset is included, ppm offsets are not.

    Parameters
    ----------
    rf
        The pulse.
    cutoff
        Fraction of the peak of the spectrum magnitude.
    df
        Frequency resolution of the spectrum [Hz].
    dt
        Sampling of the pulse for the spectrum [s]; None: its raster time.
    """
    dt = float(rf.dwell.detach()) if dt is None else dt
    n = round(1 / df / dt)
    grid = torch.arange(-(n // 2), (n + 1) // 2, dtype=torch.float64) * dt
    times = rf.sample_times.detach().to(torch.float64)
    signal = rf.signal.detach() * torch.exp(1j * (rf.phase_offset + 2 * math.pi * rf.freq_offset * times))
    shifted = times - rf.center.detach()
    samples = torch.complex(
        interp(grid, shifted, signal.real.contiguous()), interp(grid, shifted, signal.imag.contiguous())
    )
    spectrum = torch.fft.fftshift(torch.fft.fft(torch.fft.fftshift(samples))).abs()
    frequency = torch.arange(-(n // 2), (n + 1) // 2, dtype=torch.float64) * df
    above = (spectrum / spectrum.max() > cutoff).nonzero().flatten()
    return float(frequency[above[-1]] - frequency[above[0]])
