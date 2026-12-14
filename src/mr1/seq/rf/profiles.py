"""The exact rotation of a shaped pulse at each spin, to verify a design, and the reference of designed pulses to it."""

from __future__ import annotations

import math
from dataclasses import dataclass

import torch

from mr1.seq.events import RF, BlockItem, Scalar, as_float64
from mr1.seq.make import raise_delay_to_dead_time
from mr1.seq.pulses import _rf
from mr1.seq.sequence import Block, Sequence
from mr1.seq.system import Opts


@dataclass
class PulseProfile:
    """The rotation of a pulse at each spin, as Cayley-Klein parameters, referenced to the pulse center.

    The free precession from the pulse start to its center and from its center to its end is
    removed, as in the simulation, where the events around the pulse apply it. The rotation is
    ``[[a, -b*], [b, a*]]`` acting on the magnetization as a spinor, in Pulseq's sense of rotation,
    in which the RF phase is defined (spins precess as ``exp(+2πi f t)``, as in scanner data; see
    `mr1.pdg.lowering`): a pulse with RF phase φ has the profile phase φ. The simulation returns the
    conjugate magnetization, as `mr2.data.KData` holds it.
    """

    a: torch.Tensor
    """Cayley-Klein parameter a of the rotation, `(*shape)`."""

    b: torch.Tensor
    """Cayley-Klein parameter b of the rotation, `(*shape)`."""

    @property
    def mxy(self) -> torch.Tensor:
        """Transverse magnetization ``Mx + i My`` after the pulse, from equilibrium ``M0 = 1``."""
        return 2 * self.a.conj() * self.b

    @property
    def mz(self) -> torch.Tensor:
        """Longitudinal magnetization after the pulse, from equilibrium ``M0 = 1``."""
        return self.a.abs() ** 2 - self.b.abs() ** 2

    @property
    def flip_angle(self) -> torch.Tensor:
        """Flip angle θ [rad] of the magnetization from equilibrium."""
        return torch.atan2(self.mxy.abs(), self.mz)

    @property
    def phase(self) -> torch.Tensor:
        """Phase φ [rad] of the effective RF axis, with ``Mxy = i sin(θ) exp(iφ)``."""
        return torch.angle(-1j * self.mxy)

    @property
    def rotation(self) -> torch.Tensor:
        """Complex flip angle ``θ exp(iφ)`` [rad], the target of `mr1.seq.rf.small_tip`.

        Differentiable also where the pulse does not excite (``Mxy = 0``).
        """
        mxy = self.mxy
        norm = mxy.abs()
        safe = torch.where(norm > 0, norm, 1)
        return -1j * mxy * torch.where(norm > 0, torch.atan2(norm, self.mz) / safe, 1)

    @property
    def refocusing(self) -> torch.Tensor:
        """Spin-echo coefficient ``b²``: a refocused transverse magnetization ``Mxy*`` becomes ``-b² Mxy*``."""
        return self.b**2

    def apply(self, mxy: torch.Tensor, mz: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        """Rotate the magnetization ``(Mx + i My, Mz)`` by the pulse.

        Parameters
        ----------
        mxy
            Transverse magnetization before the pulse.
        mz
            Longitudinal magnetization before the pulse.

        Returns
        -------
            Transverse and longitudinal magnetization after the pulse.
        """
        a, b = self.a, self.b
        mxy_after = a.conj() ** 2 * mxy - b**2 * mxy.conj() + 2 * a.conj() * b * mz
        mz_after = -(a.conj() * b.conj() * mxy).real * 2 + (a.abs() ** 2 - b.abs() ** 2) * mz
        return mxy_after, mz_after


def profile(
    *events: BlockItem | Block | None,
    offset: torch.Tensor | float = 0.0,
    position: torch.Tensor | None = None,
    b1: torch.Tensor | complex = 1.0,
    larmor_frequency: float | None = None,
    dtype: torch.dtype = torch.float64,
) -> PulseProfile:
    """Simulate the exact rotation of a shaped pulse, with its gradients, at each spin.

    The rotation the PDG model applies (``pulses='shaped'``), in Pulseq's sense (see `PulseProfile`):
    each RF cell rotates about the effective field of RF (times B1), gradients and off-resonance;
    relaxation during the pulse is neglected. Differentiable with respect to the events, offsets, positions and B1.

    Parameters
    ----------
    events
        One block, or its events as for `Block.from_events`: an RF pulse and the gradients that
        play with it, each on the channel it is set to.
    offset
        Off-resonance [Hz], broadcast with `position` and `b1` to the profile shape.
    position
        Position [m], `(..., 3)` in mr1's (z, y, x) order; None: the isocenter.
    b1
        Relative (complex) transmit field, as ``relative_b1`` of `mr1.SimPhantom`.
    larmor_frequency
        Larmor frequency [Hz] for ppm offsets of the RF; None ignores them.
    dtype
        Real dtype of the simulation, float32 or float64.

    Returns
    -------
        The profile, with the broadcast shape of `offset`, ``position[..., 0]`` and `b1`.
    """
    from mr1.pdg.data import Voxels  # mr1.pdg imports mr1.seq
    from mr1.pdg.lowering import lower
    from mr1.pdg.pulses import pulse_rotations

    block = Block.from_events(*events)
    if block.rf is None:
        raise ValueError('The block has no RF pulse')
    device = block.rf.signal.device
    offset = torch.as_tensor(offset, dtype=dtype, device=device)
    position = (
        torch.zeros(3, dtype=dtype, device=device)
        if position is None
        else torch.as_tensor(position, dtype=dtype, device=device)
    )
    b1 = torch.as_tensor(b1, dtype=dtype.to_complex(), device=device)
    shape = torch.broadcast_shapes(offset.shape, position.shape[:-1], b1.shape)
    offset = offset.broadcast_to(shape).flatten()
    position = position.broadcast_to((*shape, 3)).reshape(-1, 3)
    b1 = b1.broadcast_to(shape).flatten()
    lowered = lower(Sequence([block], larmor_frequency=larmor_frequency)).to(device)
    ones = torch.ones_like(offset)
    voxels = Voxels(
        m0=ones,
        r1=0 * ones,
        r2=0 * ones,
        r2dash=0 * ones,
        d=0 * ones,
        b0=offset,
        b1=b1.conj(),  # the engine's sense of rotation
        pos=position,
        coil=ones[None].to(dtype.to_complex()),
        nyquist=torch.full((3,), math.inf, dtype=dtype, device=device),
        voxel_shape='point',
    )
    a, b = pulse_rotations(lowered, voxels)
    return PulseProfile(a[0].reshape(shape).conj(), b[0].reshape(shape).conj())  # back to Pulseq's sense


def designed_rf(
    rotation: torch.Tensor,
    dwell: float,
    center: Scalar,
    *,
    delay: float | None,
    freq_offset: Scalar,
    phase_offset: Scalar,
    freq_ppm: Scalar,
    phase_ppm: Scalar,
    system: Opts,
    use: str,
) -> RF:
    """Make an RF event from the rotation of each sample [rad], with its profile phase at the center.

    The RF phase at the center is ``phase_offset + 2π freq_offset center`` (and so for ppm), see
    `RF.carrier`; the frequency term is undone, so that the profile at the RF frequency is the
    designed one rotated by the phase offset. The delay defaults to the RF dead time.
    """
    rf = _rf(
        rotation / (2 * math.pi * dwell),
        dwell,
        0.0,
        delay=system.rf_dead_time if delay is None else delay,
        system=system,
        freq_offset=freq_offset,
        phase_offset=phase_offset,
        freq_ppm=freq_ppm,
        phase_ppm=phase_ppm,
        use=use,
    )
    recenter(rf, as_float64(center))
    raise_delay_to_dead_time(rf)
    return rf


def recenter(rf: RF, center: torch.Tensor) -> None:
    """Move the center of a designed pulse, keeping the profile phase at the RF frequency (see `designed_rf`)."""
    shift = center - rf.center
    carrier = (-2 * math.pi * shift * rf.freq_offset).to(rf.signal.device)
    rf.signal = rf.signal * torch.exp(1j * carrier)
    rf.phase_ppm = rf.phase_ppm - 2 * math.pi * shift * rf.freq_ppm
    rf.center = center


def at_end(rf: RF) -> RF:
    """Get a copy of the pulse referenced to its end, without delay and offsets, to fit its refocusing."""
    zero = torch.zeros((), dtype=torch.float64)
    return rf.replace(
        center=rf.duration, delay=zero, freq_offset=zero, phase_offset=zero, freq_ppm=zero, phase_ppm=zero
    )


def phase_slope(phase: torch.Tensor, position: torch.Tensor, weight: torch.Tensor) -> torch.Tensor:
    """Fit the slope of a phase [rad] along positions, unwrapped, weighted: [rad per unit of position]."""
    step = phase.diff()
    unwrapped = torch.cat(
        (phase[:1], phase[0] + torch.cumsum(step - 2 * math.pi * torch.round(step / (2 * math.pi)), 0))
    )
    centered = position - (weight * position).sum() / weight.sum()
    return (weight * centered * unwrapped).sum() / (weight * centered**2).sum()
