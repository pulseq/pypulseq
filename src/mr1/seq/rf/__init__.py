"""RF pulse design and verification in PyTorch.

Design pulses with `slr`, `small_tip` or `spsp`, add a gradient with `slice_select`
and check the exact rotation with `profile`. Spectral-spatial targets use one
`Band` per frequency interval. Lower-level filters live in `shinnar_le_roux`
and `spectral`.

Conventions: profiles are complex flip angles ``θ exp(iφ)`` [rad], a rotation by θ about the
axis at the RF phase φ, as ``make_*_pulse(θ, phase_offset=φ)`` gives on resonance. They are in
Pulseq's sense of rotation, in which the RF phase is defined: spins at the off-resonance ``f`` [Hz]
precess as ``exp(+2πi f t)``, as in scanner data, and from equilibrium the transverse magnetization
is ``Mxy = i sin(θ) exp(iφ)``; the simulation returns the conjugate (see `mr1.pdg.lowering`).
Profiles are referenced to the pulse center (`RF.center`): the free precession before and after it
is removed, as in the simulation. Under a gradient ``G`` [Hz/m] at position ``r`` [m],
``f = G · r + B0``.
"""

from mr1.seq.rf.profiles import profile
from mr1.seq.rf.shinnar_le_roux import slr
from mr1.seq.rf.slice import slice_select
from mr1.seq.rf.small_tip_design import small_tip
from mr1.seq.rf.spectral import Band
from mr1.seq.rf.spectral_spatial import spsp

__all__ = ['Band', 'profile', 'slice_select', 'slr', 'small_tip', 'spsp']
