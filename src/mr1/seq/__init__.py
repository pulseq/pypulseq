"""Sequences: blocks of RF, gradient and ADC events, and Pulseq files.

The constructors have pypulseq's names, so pypulseq scripts run with ``import mr1.seq as pp``
after the small changes in ``docs/migrating_from_pypulseq.md``.
"""

from mr1.seq import rf
from mr1.seq.analysis import Issue
from mr1.seq.definitions import Definitions
from mr1.seq.events import (
    ADC,
    RF,
    ArbitraryGradient,
    Delay,
    Event,
    Label,
    RFShim,
    SoftDelay,
    TrapezoidGradient,
    Trigger,
)
from mr1.seq.make import (
    make_adc,
    make_arbitrary_grad,
    make_delay,
    make_extended_trapezoid,
    make_extended_trapezoid_area,
    make_label,
    make_rf_shim,
    make_soft_delay,
    make_trapezoid,
    make_trigger,
)
from mr1.seq.operations import add_gradients, align, rotate, scale_grad, split_gradient, split_gradient_at
from mr1.seq.pulses import (
    calc_rf_bandwidth,
    make_adiabatic_pulse,
    make_arbitrary_rf,
    make_block_pulse,
    make_gauss_pulse,
    make_sinc_pulse,
)
from mr1.seq.rotation import make_rotation
from mr1.seq.sequence import Block, Sequence
from mr1.seq.system import Opts, Rasters, round_to_raster
from mr1.seq.trajectory import traj_to_grad

__all__ = [
    'ADC',
    'RF',
    'ArbitraryGradient',
    'Block',
    'Definitions',
    'Delay',
    'Event',
    'Issue',
    'Label',
    'Opts',
    'RFShim',
    'Rasters',
    'Sequence',
    'SoftDelay',
    'TrapezoidGradient',
    'Trigger',
    'add_gradients',
    'align',
    'calc_rf_bandwidth',
    'make_adc',
    'make_adiabatic_pulse',
    'make_arbitrary_grad',
    'make_arbitrary_rf',
    'make_block_pulse',
    'make_delay',
    'make_extended_trapezoid',
    'make_extended_trapezoid_area',
    'make_gauss_pulse',
    'make_label',
    'make_rf_shim',
    'make_rotation',
    'make_sinc_pulse',
    'make_soft_delay',
    'make_trapezoid',
    'make_trigger',
    'rf',
    'rotate',
    'round_to_raster',
    'scale_grad',
    'split_gradient',
    'split_gradient_at',
    'traj_to_grad',
]
