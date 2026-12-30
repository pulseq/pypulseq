from copy import copy
from types import SimpleNamespace

import numpy as np


class RfSpoiling:
    """
    Quadratic phase cycling of the RF pulses and ADC events, for RF spoiling.

    The phase of the n-th repetition (starting from 0) is `increment * n * (n + 1) / 2`. The same phase is given to the RF
    pulse and to the ADC events of a repetition, such that the signal is demodulated consistently.

    Parameters
    ----------
    increment : float, default=117.0
        Increase of the phase increment between repetitions, in degrees (deg). 0 disables RF spoiling.

    Attributes
    ----------
    increment : float
        Increase of the phase increment between repetitions, in degrees (deg).
    phase : float
        Phase of the current repetition, in degrees (deg), between 0 and 360.

    Notes
    -----
    Angles are in degrees rather than radians because the phase is accumulated: the usual increments are then represented
    exactly. The phases of long sequences do not drift, and they repeat exactly, which keeps the number of distinct RF
    and ADC events low.

    Examples
    --------
    >>> spoiling = pp.RfSpoiling(increment=117)
    >>> for _ in range(n_tr):
    ...     rf_tr, adc_tr = spoiling.apply(rf, adc)
    ...     seq.add_block(rf_tr, gz)
    ...     seq.add_block(gx, adc_tr)

    See Also
    --------
    pypulseq.make_adc.make_adc : Create ADC events
    pypulseq.make_sinc_pulse.make_sinc_pulse : Create slice-selective RF pulses
    """

    def __init__(self, increment: float = 117.0):
        if not np.isfinite(increment):
            raise ValueError(f'The increment must be finite, but got {increment}.')
        self.increment = increment
        self.reset()

    def __repr__(self) -> str:
        return f'RfSpoiling(increment={self.increment}, phase={self.phase})'

    def reset(self) -> None:
        """Restart the phase cycling from 0, e.g. after a magnetization preparation."""
        self.phase = 0.0
        self._phase_increment = 0.0

    def apply(self, *events: SimpleNamespace) -> SimpleNamespace | tuple[SimpleNamespace, ...]:
        """
        Apply the phase of the current repetition to its RF and ADC events, and move to the next repetition.

        This method has to be called once per repetition, with all its events: several ADC events can be provided, e.g. for
        multiple echoes.

        Parameters
        ----------
        *events : SimpleNamespace
            RF and ADC events of the repetition. They are not modified.

        Returns
        -------
        SimpleNamespace or tuple of SimpleNamespace
            Copies of the events, in the same order, where the phase of the repetition is added to `phase_offset`. A single
            event is returned directly rather than in a tuple.
        """
        if not events:
            raise ValueError('At least one RF or ADC event is required.')
        for event in events:
            if getattr(event, 'type', None) not in ('rf', 'adc'):
                raise ValueError(
                    f'Only RF and ADC events are supported, but got {getattr(event, "type", type(event))!r}.'
                )

        phase = np.deg2rad(self.phase)
        spoiled_events = tuple(self._add_phase(event, phase) for event in events)

        self._phase_increment = (self._phase_increment + self.increment) % 360.0
        self.phase = (self.phase + self._phase_increment) % 360.0

        return spoiled_events[0] if len(spoiled_events) == 1 else spoiled_events

    @staticmethod
    def _add_phase(event: SimpleNamespace, phase: float) -> SimpleNamespace:
        # copy() to emulate pass-by-value; otherwise passed event is modified
        event = copy(event)
        event.phase_offset = (event.phase_offset + phase) % (2 * np.pi)
        # The ID of a registered event refers to its previous phase. The shape IDs are still valid.
        if hasattr(event, 'id'):
            delattr(event, 'id')
        return event
