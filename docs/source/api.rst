API reference
=============

This documentation is generated from the PyPulseq docstrings. The top-level ``pypulseq`` namespace is the canonical public interface.

Top-level namespace
-------------------

.. autosummary::
   :toctree: _autosummary
   :template: package_template.rst

   pypulseq

Additional modules
------------------

These modules contain public API that is not re-exported at the top level.

.. autosummary::
   :toctree: _autosummary
   :template: module_template.rst
   :recursive:

   pypulseq.utils
   pypulseq.convert
   pypulseq.event_lib
   pypulseq.check_timing
   pypulseq.add_ramps
   pypulseq.block_to_events
   pypulseq.compress_shape
   pypulseq.decompress_shape
   pypulseq.make_sigpy_pulse
