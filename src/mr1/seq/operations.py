"""Operations on gradients with the names and arguments of pypulseq's: scaling, adding and rotating.

Every gradient is piecewise linear through its corners (`corners`), so sums of trapezoids and
extended trapezoids are exact; sums with raster-sampled gradients are sampled on that raster.
Rotations are matrices in mr2's (z, y, x) order, applied to the gradient vector.
"""

from __future__ import annotations

from typing import TypeVar, cast

import torch
from mr2.data import Rotation

from mr1.seq.events import (
    ADC,
    EPS,
    GRADIENT_CHANNELS,
    RF,
    ZYX,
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
from mr1.seq.make import check_gradient_limits, make_extended_trapezoid
from mr1.seq.system import Opts, round_to_raster


def scale_grad(grad: Gradient, scale: Scalar, *, system: Opts | None = None) -> Gradient:
    """Get a scaled copy of a gradient, like ``pypulseq.scale_grad``.

    Parameters
    ----------
    grad
        The gradient.
    scale
        Factor.
    system
        System limits to check, or None.
    """
    scaled: Gradient
    if isinstance(grad, TrapezoidGradient):
        scaled = grad.replace(amplitude=grad.amplitude * scale)
    else:
        scaled = grad.replace(waveform=grad.waveform * scale, first=grad.first * scale, last=grad.last * scale)
    if system is not None:
        check_gradient_limits(scaled, system, what='scale_grad')
    return scaled


def add_gradients(
    grads: list[Gradient], *, max_grad: float | None = None, max_slew: float | None = None, system: Opts | None = None
) -> Gradient:
    """Add gradients on the same channel, like ``pypulseq.add_gradients``.

    Trapezoids with the same timing add to a trapezoid; trapezoids and extended trapezoids
    to an extended trapezoid through all their corners; with raster-sampled gradients, the
    sum is sampled on the gradient raster (every half step if one is oversampled).

    Parameters
    ----------
    grads
        The gradients.
    max_grad, max_slew
        Limits of the sum [Hz/m, Hz/m/s]; None: those of `system`.
    system
        System limits.
    """
    system = system or Opts()
    if not grads:
        raise ValueError('No gradients to add')
    if len(grads) == 1:
        check_gradient_limits(grads[0], system, max_grad, max_slew, 'add_gradients')
        return grads[0].replace()
    channel = grads[0].channel
    if any(g.channel != channel for g in grads):
        raise ValueError('Gradients on different channels cannot be added')
    first = grads[0]
    timing = ('delay', 'rise_time', 'flat_time', 'fall_time')
    if isinstance(first, TrapezoidGradient) and all(
        isinstance(g, TrapezoidGradient) and all(bool(getattr(g, n) == getattr(first, n)) for n in timing)
        for g in grads
    ):
        result: Gradient = TrapezoidGradient(
            torch.stack([g.amplitude for g in grads]).sum(0),
            first.rise_time,
            first.flat_time,
            first.fall_time,
            delay=first.delay,
            channel=channel,
        )
    elif all(isinstance(g, TrapezoidGradient) or g.time is not None for g in grads):
        corner_lists = [g.corners() for g in grads]
        all_times = torch.unique(torch.cat([t.detach() for t, _ in corner_lists]))
        times = all_times[torch.cat((torch.ones(1, dtype=torch.bool, device=all_times.device), all_times.diff() > EPS))]
        left = torch.zeros_like(times)
        right = torch.zeros_like(times)
        for grad, (ct, _) in zip(grads, corner_lists, strict=True):
            t_start, t_end = ct[0].detach(), ct[-1].detach()
            sampled = grad.sample(times)
            left = left + torch.where((times > t_start + EPS) & (times <= t_end + EPS), sampled, 0.0)
            right = right + torch.where((times >= t_start - EPS) & (times < t_end - EPS), sampled, 0.0)
        if len(times) > 2 and bool((left[1:-1] - right[1:-1]).detach().abs().max() > EPS):
            raise ValueError('Cannot add gradients with a step discontinuity at an interior point')
        values = torch.cat((right[:1], left[1:-1], left[-1:])) if len(times) >= 2 else right
        delay = times[0]
        result = ArbitraryGradient(
            values,
            values[0],
            values[-1],
            time=times - delay,
            dwell=as_float64(system.grad_raster_time or 0.0),
            delay=delay,
            channel=channel,
        )
    else:
        oversampled = any(isinstance(g, ArbitraryGradient) and g.oversampled for g in grads)
        raster = next(_raster(g) for g in grads if isinstance(g, ArbitraryGradient) and g.time is None)
        device = first.delay.device
        delay = torch.stack([g.delay.to(device) for g in grads]).min()
        end = torch.stack([g.end.to(device) for g in grads]).max()
        span = float((end - delay).detach())
        if oversampled:
            n = round(2 * span / raster) - 1
            sample = (torch.arange(n, dtype=torch.float64, device=device) + 1) * raster / 2
        else:
            n = round(span / raster)
            sample = (torch.arange(n, dtype=torch.float64, device=device) + 0.5) * raster
        # As above, a sample on the boundary of two gradients counts once: from the left inside, from the right at
        # the start.
        times = torch.cat((delay + sample, delay[None], end[None]))
        left = torch.zeros_like(times)
        right = torch.zeros_like(times)
        for grad in grads:
            t_start, t_end = grad.delay.detach(), grad.end.detach()
            sampled = grad.sample(times)
            left = left + torch.where((times > t_start + EPS) & (times <= t_end + EPS), sampled, 0.0)
            right = right + torch.where((times >= t_start - EPS) & (times < t_end - EPS), sampled, 0.0)
        if n and bool((left[:-2] - right[:-2]).detach().abs().max() > EPS):
            raise ValueError('Cannot add gradients with a step discontinuity at an interior point')
        values, first_value, last_value = left[:-2], right[-2], left[-1]
        result = ArbitraryGradient(
            values,
            first_value,
            last_value,
            oversampled=oversampled,
            dwell=as_float64(raster / 2 if oversampled else raster),
            delay=delay,
            channel=channel,
        )
    check_gradient_limits(result, system, max_grad, max_slew, 'add_gradients')
    return result


def _rotation_matrix(angle: Scalar | None, axis: str | None, rotation: Rotation | None) -> torch.Tensor:
    """Get the rotation as a matrix in (z, y, x) order."""
    if rotation is not None:
        if angle is not None or axis is not None:
            raise ValueError('Give either a rotation or an angle and an axis')
        return rotation.as_matrix().to(torch.float64).reshape(3, 3)
    if angle is None or axis is None:
        raise ValueError('Give an angle and an axis, or a rotation')
    if axis not in GRADIENT_CHANNELS:
        raise ValueError(f"The axis is 'x', 'y' or 'z', got {axis!r}")
    # As pypulseq: of the two other axes (u, v) in x, y, z order, u' = c u - s v and v' = s u + c v.
    # For axis='y', (u, v) = ('x', 'z'), which is left-handed (opposite sign to right-handed Ry).
    u, v = (ZYX.index(a) for a in 'xyz' if a != axis)
    angle = as_float64(angle)
    c, s = torch.cos(angle), torch.sin(angle)
    matrix = torch.eye(3, dtype=torch.float64, device=angle.device)
    rows = torch.tensor([u, u, v, v], device=angle.device)
    cols = torch.tensor([u, v, u, v], device=angle.device)
    return matrix.index_put((rows, cols), torch.stack((c, -s, s, c)))


def rotate(
    *events: BlockItem,
    angle: Scalar | None = None,
    axis: str | None = None,
    rotation: Rotation | None = None,
    system: Opts | None = None,
) -> list[BlockItem]:
    """Rotate the gradients among the events, like ``pypulseq.rotate``.

    Each gradient is projected onto the rotated axes; the parts that land on one axis are
    added (`add_gradients`). Other events and gradients that the rotation leaves on their
    axis are returned unchanged, first. For an exact rotation of a whole block, set
    `mr1.seq.Block.rotation` instead.

    Note: ``angle`` with ``axis='y'`` follows ``pypulseq.rotate`` (``x' = c x - s z``,
    ``z' = s x + c z``), which has the opposite sign from a right-handed rotation such as
    ``make_rotation(axis=[0, 1, 0], angle=angle)`` or ``make_rotation(phi=0, theta=angle)``.

    Parameters
    ----------
    events
        Events.
    angle, axis
        Rotation angle [rad] about the axis ``'x'``, ``'y'`` or ``'z'``, as pypulseq.
    rotation
        Or any rotation, as `mr2.data.Rotation`.
    system
        System limits.

    Returns
    -------
        The events that were not rotated, then the rotated gradients in x, y, z order.
    """
    matrix = _rotation_matrix(angle, axis, rotation)
    eye = torch.eye(3, dtype=torch.float64, device=matrix.device)
    bypass: list[BlockItem] = []
    rotated: list[Gradient] = []
    for event in events:
        if not isinstance(event, TrapezoidGradient | ArbitraryGradient):
            bypass.append(event)
            continue
        k = ZYX.index(event.channel)
        if torch.allclose(matrix[:, k].detach(), eye[:, k], atol=1e-12):
            bypass.append(event)
        else:
            rotated.append(event)
    if not rotated:
        return bypass
    threshold = 1e-6 * max(float(g.amplitude.detach().abs()) for g in rotated)
    result: list[Event] = []
    for channel in 'xyz':
        j = ZYX.index(channel)
        parts = []
        for grad in rotated:
            k = ZYX.index(grad.channel)
            if abs(float(matrix[j, k].detach())) < 1e-12:  # no part on this axis
                continue
            part = scale_grad(grad, matrix[j, k])
            part.channel = channel
            if float(part.amplitude.detach().abs()) >= threshold:
                parts.append(part)
        if parts:
            total = add_gradients(parts, system=system)
            if float(total.amplitude.detach().abs()) >= threshold:
                result.append(total)
    return [*bypass, *result]


EventT = TypeVar(
    'EventT', bound=RF | TrapezoidGradient | ArbitraryGradient | ADC | Delay | Label | Trigger | SoftDelay | RFShim
)


def align(**alignments: EventT | list[EventT] | tuple[EventT, ...]) -> list[EventT]:
    """Align events within a block by setting their delays, like ``pypulseq.align``.

    ``align(left=[...], center=[...], right=[...])``: each keyword names an alignment and gives
    one event or a list of them. The block lasts as long as the longest event; left-aligned
    events start at its start, right-aligned ones end at its end and centered ones lie in its
    middle. Returns copies, in the order given.
    """
    if any(name not in ('left', 'center', 'right') for name in alignments):
        raise ValueError(f"Alignments are 'left', 'center' and 'right', got {sorted(alignments)}")
    pairs = [
        (name, event)
        for name, events in alignments.items()
        for event in (events if isinstance(events, list | tuple) else [events])
    ]
    ends = [event.end for _, event in pairs if not isinstance(event, Label | RFShim)]
    duration = torch.stack([e.to(ends[0].device) for e in ends]).max() if ends else as_float64(0.0)
    aligned: list[EventT] = []
    for name, event in pairs:
        if isinstance(event, Delay | Label | SoftDelay | RFShim):
            aligned.append(event)
            continue
        own = event.end.to(duration.device)
        if name == 'left':
            delay = torch.zeros_like(duration)
        elif name == 'center':
            delay = (duration - (own - event.delay.to(duration.device))) / 2
        else:
            delay = duration - own + event.delay.to(duration.device)
            if float(delay.detach()) < 0:
                raise ValueError('align() would set a negative delay')
        aligned.append(cast(EventT, event.replace(delay=delay)))  # narrowing drops EventT
    return aligned


def _raster(grad: ArbitraryGradient) -> float:
    """Get the raster of a sampled gradient [s]: its dwell, or twice that when it is oversampled."""
    return float(grad.dwell.detach()) * (2 if grad.oversampled else 1)


def split_gradient_at(grad: Gradient, time: Scalar, *, system: Opts | None = None) -> tuple[Gradient, Gradient]:
    """Split a gradient into two at a time after the start of the block, like ``pypulseq.split_gradient_at``.

    Both parts keep the timing of the block: played together, they are the original
    gradient. Raster-sampled gradients (including oversampled ones) split at the raster edge;
    trapezoids and extended trapezoids become extended trapezoids through their corners and the split point.

    Parameters
    ----------
    grad
        The gradient.
    time
        Time after the start of the block [s], rounded to the gradient raster.
    system
        System limits.
    """
    system = system or Opts()
    time = as_float64(time)
    if isinstance(grad, ArbitraryGradient) and grad.time is None:
        raster = _raster(grad)
        index = round(float(time.detach()) / raster)
        split = index - round(float(grad.delay.detach()) / raster)
        if grad.oversampled:
            steps = (len(grad.waveform) + 1) // 2
            if not 0 < split < steps:
                raise ValueError('The time point lies outside the gradient')
            mid = 2 * split - 1
            middle = grad.waveform[mid]
            first = grad.replace(waveform=grad.waveform[:mid], last=middle)
            second = grad.replace(waveform=grad.waveform[mid + 1 :], first=middle, delay=grad.delay + split * raster)
            return first, second
        if not 0 < split < len(grad.waveform):
            raise ValueError('The time point lies outside the gradient')
        middle = (grad.waveform[split - 1] + grad.waveform[split]) / 2
        first = grad.replace(waveform=grad.waveform[:split], last=middle)
        second = grad.replace(waveform=grad.waveform[split:], first=middle, delay=grad.delay + split * raster)
        return first, second
    corners, values = grad.corners()
    if isinstance(grad, TrapezoidGradient):  # drop the repeated corners of a zero-length ramp or flat top
        keep = torch.ones(len(corners), dtype=torch.bool, device=corners.device)
        keep[1:] = corners[1:].detach() > corners[:-1].detach()
        corners, values = corners[keep], values[keep]
    raster = system.grad_raster_time
    split_time = round_to_raster(time, raster)
    delay = round_to_raster(grad.delay, raster)
    times = corners - grad.delay
    local = (split_time - delay).to(times.device)
    fixed, at = times.detach(), float(local.detach())
    if not 0 < at < float(fixed[-1]) - EPS:
        raise ValueError('The time point lies outside the gradient')
    value = grad.sample(split_time.reshape(1).to(values.device))[0]
    before, after = fixed < at - 1e-10, fixed > at + 1e-10
    point = local.reshape(1)
    first = make_extended_trapezoid(
        grad.channel, torch.cat((values[before], value[None])), torch.cat((times[before], point)) + delay, system=system
    )
    second = make_extended_trapezoid(
        grad.channel, torch.cat((value[None], values[after])), torch.cat((point, times[after])) + delay, system=system
    )
    return first, second


def split_gradient(
    grad: TrapezoidGradient, *, system: Opts | None = None
) -> tuple[ArbitraryGradient, ArbitraryGradient, ArbitraryGradient]:
    """Split a trapezoid into its ramp up, flat top and ramp down, like ``pypulseq.split_gradient``.

    The parts are extended trapezoids that keep the timing of the block.
    """
    if not isinstance(grad, TrapezoidGradient):
        raise ValueError('Only trapezoids can be split into their parts')
    if float(grad.flat_time.detach()) == 0:
        raise ValueError('A triangle has no flat top to split off; use split_gradient_at')
    ramp_up, rest = split_gradient_at(grad, grad.delay + grad.rise_time, system=system)
    flat, ramp_down = split_gradient_at(rest, grad.delay + grad.rise_time + grad.flat_time, system=system)
    assert isinstance(ramp_up, ArbitraryGradient) and isinstance(flat, ArbitraryGradient)
    assert isinstance(ramp_down, ArbitraryGradient)
    return ramp_up, flat, ramp_down
