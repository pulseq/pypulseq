"""Slice selection: the gradient that plays with a pulse, and its rephaser."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass

import torch

from mr1.seq.events import RF, TrapezoidGradient, as_float64
from mr1.seq.make import raise_delay_to_dead_time
from mr1.seq.pulses import _slice_select
from mr1.seq.system import Opts


@dataclass
class SlicePulse:
    """A slice-selective pulse: the RF, the gradient it plays on, and the rephaser after it.

    Unpacks as ``rf, gradient, rephaser``, like pypulseq's ``return_gz=True``.
    """

    rf: RF
    """The pulse, delayed onto the flat top of the gradient."""

    gradient: TrapezoidGradient
    """The slice-select gradient."""

    rephaser: TrapezoidGradient
    """The gradient after the pulse that refocuses the slice to the pulse center."""

    def __iter__(self) -> Iterator[RF | TrapezoidGradient]:
        """Iterate over the RF, the gradient and the rephaser."""
        return iter((self.rf, self.gradient, self.rephaser))


def slice_select(
    rf: RF,
    slice_thickness: float,
    *,
    time_bw_product: float | None = None,
    bandwidth: float | None = None,
    channel: str = 'z',
    max_grad: float | None = None,
    max_slew: float | None = None,
    system: Opts | None = None,
) -> SlicePulse:
    """Make the slice-select gradient of a pulse and its rephaser, as pypulseq's ``return_gz=True``.

    The gradient amplitude maps the pulse bandwidth onto the slice thickness; the pulse is
    delayed onto the flat top, and at least by the RF dead time of `system`. The rephaser
    refocuses to the pulse center (`RF.center`), so asymmetric pulses get their shorter or
    longer rephaser. The input pulse is not changed.

    Parameters
    ----------
    rf
        The pulse.
    slice_thickness
        Slice thickness [m].
    time_bw_product, bandwidth
        Time-bandwidth product of the pulse, or its bandwidth [Hz]; give one.
    channel
        Gradient channel, ``'x'``, ``'y'`` or ``'z'``.
    max_grad, max_slew
        Limits of the gradients [Hz/m, Hz/m/s]; None: those of `system`.
    system
        System limits; None: the defaults.

    Returns
    -------
        The delayed pulse, the gradient and the rephaser.
    """
    duration = rf.duration
    if time_bw_product is not None and bandwidth is None:
        width = time_bw_product / duration
    elif bandwidth is not None and time_bw_product is None:
        width = as_float64(bandwidth)
    else:
        raise ValueError('Give either the time-bandwidth product or the bandwidth of the pulse')
    system = system or Opts()
    rf = rf.replace()
    rf.dead_time = torch.maximum(rf.dead_time, torch.as_tensor(system.rf_dead_time, dtype=torch.float64))
    raise_delay_to_dead_time(rf)
    gradient, rephaser = _slice_select(
        rf, width, slice_thickness, duration, rf.center / duration, system, max_grad, max_slew, channel
    )
    return SlicePulse(rf, gradient, rephaser)
