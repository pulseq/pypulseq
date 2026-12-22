API reference
=============

This documentation is generated from the PyPulseq docstrings. Everything listed as ``pypulseq.<name>`` is available as ``pp.<name>`` after ``import pypulseq as pp``.

Sequence
--------

.. autosummary::
   :toctree: _autosummary
   :nosignatures:

   pypulseq.Sequence
   pypulseq.Opts

RF pulses
---------

.. autosummary::
   :toctree: _autosummary
   :nosignatures:

   pypulseq.make_sinc_pulse
   pypulseq.make_gauss_pulse
   pypulseq.make_block_pulse
   pypulseq.make_adiabatic_pulse
   pypulseq.make_arbitrary_rf
   pypulseq.make_rf_shim
   pypulseq.SigpyPulseOpts
   pypulseq.make_sigpy_pulse.sigpy_n_seq
   pypulseq.make_sigpy_pulse.make_slr
   pypulseq.make_sigpy_pulse.make_sms

Gradients
---------

.. autosummary::
   :toctree: _autosummary
   :nosignatures:

   pypulseq.make_trapezoid
   pypulseq.make_extended_trapezoid
   pypulseq.make_extended_trapezoid_area
   pypulseq.make_arbitrary_grad
   pypulseq.traj_to_grad
   pypulseq.points_to_waveform
   pypulseq.add_ramps.add_ramps
   pypulseq.calc_ramp

Gradient operations
-------------------

.. autosummary::
   :toctree: _autosummary
   :nosignatures:

   pypulseq.add_gradients
   pypulseq.scale_grad
   pypulseq.split_gradient
   pypulseq.split_gradient_at
   pypulseq.rotate
   pypulseq.rotate_3d
   pypulseq.align

ADC and other events
--------------------

.. autosummary::
   :toctree: _autosummary
   :nosignatures:

   pypulseq.make_adc
   pypulseq.calc_adc_segments
   pypulseq.make_delay
   pypulseq.make_soft_delay
   pypulseq.make_label
   pypulseq.make_trigger
   pypulseq.make_digital_output_pulse
   pypulseq.make_rotation
   pypulseq.add_supported_label
   pypulseq.get_supported_labels

Calculations
------------

.. autosummary::
   :toctree: _autosummary
   :nosignatures:

   pypulseq.calc_duration
   pypulseq.calc_rf_center
   pypulseq.calc_rf_bandwidth
   pypulseq.calc_rf_power
   pypulseq.calc_SAR

.. autosummary::
   :toctree: _autosummary
   :recursive:

   pypulseq.utils.safe_pns_prediction

Utilities
---------

.. autosummary::
   :toctree: _autosummary
   :nosignatures:

   pypulseq.convert.convert
   pypulseq.compress_shape.compress_shape
   pypulseq.decompress_shape.decompress_shape
   pypulseq.check_timing.check_timing
   pypulseq.block_to_events.block_to_events
   pypulseq.event_lib.EventLibrary
   pypulseq.enable_trace
   pypulseq.disable_trace
   pypulseq.round_half_up

.. autosummary::
   :toctree: _autosummary
   :recursive:

   pypulseq.utils.siemens
