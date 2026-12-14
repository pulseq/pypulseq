"""RF pulses as per-voxel rotations and the coefficients with which they mix states.

A rotation is ``U = [[a, -b*], [b, a*]]`` with ``|a|² + |b|² = 1`` (Cayley-Klein parameters):
``Mxy' = a*² Mxy - b² Mxy* + 2 a* b Mz`` and ``Mz' = -a* b* Mxy - a b Mxy* + (|a|² - |b|²) Mz``.
"""

from __future__ import annotations

import dataclasses
import math
from typing import Any, Literal

import numpy as np
import torch

from mr1.pdg._func import Checkpoint, differentiated
from mr1.pdg.data import Voxels
from mr1.pdg.lowering import EventSequence, PulseShapes

PulseModel = Literal['shaped', 'instantaneous']
"""``'shaped'``: the rotation of the pulse shape; ``'instantaneous'``: a rotation by the flip angle."""

CHUNK_ELEMENTS = 2**24
"""Largest number of (RF cell, voxel) rotations composed at once."""
MATCH_TOLERANCE = 1e-9
"""Pulses have the same shape if no RF cell differs by more than this rotation or precession angle [rad]."""
PREPASS_VOXELS = 256
"""Voxels per chemical shift whose pulse rotations estimate the flip angles of a pool for the prepass."""
MIN_SQUARED_ANGLE = 1e-30
"""Squared rotation angles below this [rad²] are treated as this value, to keep gradients finite."""


def compose(
    rotation: torch.Tensor, steps: torch.Tensor, b1: torch.Tensor, pos: torch.Tensor, b0: torch.Tensor
) -> tuple[torch.Tensor, torch.Tensor]:
    """Compose the rotations of the RF cells of one pulse in time order, for some voxels.

    Parameters
    ----------
    rotation
        Complex rotation of each RF cell [rad], `(cells,)`.
    steps
        Gradient moment [cycles/m] and duration [s] of each RF cell, `(cells, 4)`.
    b1, pos, b0
        Relative transmit field `(voxels,)`, position [m] `(voxels, 3)` and off-resonance [Hz] `(voxels,)`.

    Returns
    -------
        ``(a, b)`` of the pulse, `(voxels,)` each.
    """
    w = rotation[:, None] * b1
    z = (-2 * math.pi) * (steps[:, :3] @ pos.T + steps[:, 3:] * b0)
    theta = (w.real.square() + w.imag.square() + z.square()).clamp_min(MIN_SQUARED_ANGLE).sqrt()
    half = torch.sinc(theta / (2 * math.pi)) / 2  # sin(θ/2) / θ
    a, b = torch.complex(torch.cos(theta / 2), -z * half), -1j * w * half
    while len(a) > 1:  # pairwise: the later cell multiplies from the left
        even = len(a) - len(a) % 2
        a1, b1_, a2, b2 = a[0:even:2], b[0:even:2], a[1:even:2], b[1:even:2]
        a, b = (
            torch.cat((a2 * a1 - b2.conj() * b1_, a[even:])),
            torch.cat((b2 * a1 + a2.conj() * b1_, b[even:])),
        )
    return a[0], b[0]


def distinct_shapes(shapes: PulseShapes, voxels: Voxels) -> tuple[list[int], torch.Tensor, torch.Tensor]:
    """Find the pulses that rotate every voxel in the same way up to a constant RF phase.

    A constant phase φ maps the rotation ``(a, b)`` of a pulse to ``(a, e^{iφ} b)``, so each distinct
    shape needs to be evaluated only once. Two pulses match if every RF cell agrees within
    `MATCH_TOLERANCE` in its RF rotation and in the largest precession angle that its gradient moment
    and duration cause in any voxel. If autograd differentiates with respect to the shapes, the voxel positions
    or the off-resonance, all pulses are distinct, so that every pulse gets its own derivative.

    Parameters
    ----------
    shapes
        The pulse shapes of a sequence.
    voxels
        The voxels.

    Returns
    -------
        The first pulse of every distinct shape, the shape of every pulse `(pulses,)` and the phase [rad]
        of every pulse relative to the first pulse of its shape `(pulses,)`.
    """
    rotation, steps, device = shapes.rotation, shapes.steps, shapes.rotation.device
    counts = np.asarray(shapes.counts)
    starts = np.cumsum(counts) - counts
    pulse = torch.arange(len(counts), device=device)
    off_resonance = voxels.off_resonance
    if differentiated(rotation, steps, voxels.pos, off_resonance) or not len(voxels):
        return list(range(len(counts))), pulse, torch.zeros(len(counts), dtype=torch.float64, device=device)
    phase = rotation[torch.as_tensor(starts + counts // 2, device=device)].angle().double()
    reach = torch.cat((voxels.pos.detach().abs().amax(0), off_resonance.detach().abs().max()[None])).double()
    shape_of = torch.zeros_like(pulse)
    known = torch.zeros((), dtype=torch.int64, device=device)
    for count in np.unique(counts):  # only pulses with the same number of RF cells can match
        members = torch.as_tensor(np.flatnonzero(counts == count), device=device)
        cells = torch.as_tensor(starts[counts == count], device=device)[:, None] + torch.arange(count, device=device)
        aligned = rotation[cells] * torch.polar(torch.ones_like(phase[members]), -phase[members])[:, None]
        angles = torch.cat((torch.view_as_real(aligned), 2 * math.pi * reach * steps[cells]), dim=2).flatten(1)
        # Matching pulses are neighbours when sorted along any direction: compare each with its predecessor.
        direction = torch.linspace(1, 2, angles.shape[1], dtype=angles.dtype, device=device).cos()
        order = torch.argsort(angles @ direction)
        new = torch.ones(len(members), dtype=torch.bool, device=device)
        new[1:] = (angles[order[1:]] - angles[order[:-1]]).abs().amax(1) > MATCH_TOLERANCE
        shape_of[members[order]] = new.cumsum(0) - 1 + known
        known = known + new.sum()
    # The number of distinct shapes is only known on the device: this is the one host round trip.
    earliest = torch.full_like(pulse, len(counts)).scatter_reduce(0, shape_of, pulse, reduce='amin')
    first = [r for r in earliest.tolist() if r < len(counts)]
    return first, shape_of, phase - phase[first][shape_of]


def pulse_rotations(
    seq: EventSequence, voxels: Voxels, pulses: PulseModel = 'shaped'
) -> tuple[torch.Tensor, torch.Tensor]:
    """Get the rotation ``(a, b)`` of every pulse in every voxel, complex `(repetitions, voxels)` each.

    Parameters
    ----------
    seq
        The sequence.
    voxels
        The voxels.
    pulses
        ``'instantaneous'``: right-handed rotations by ``angle`` about the axis at ``phase``, scaled and
        shifted by the complex B1. ``'shaped'``: the product of the rotations of the RF cells of
        ``seq.pulses`` with the gradients and off-resonance (B0 and chemical shift) during them, relative to
        the precession that the events already contain.
    """
    dtype, complex_dtype = voxels.dtype, voxels.complex_dtype
    off_resonance = voxels.off_resonance
    if pulses == 'instantaneous':
        w = torch.polar(seq.angle.double(), seq.phase.double()).to(complex_dtype)[:, None] * voxels.b1
        theta = seq.angle.abs().to(dtype)[:, None] * voxels.b1.abs()
        return torch.cos(theta / 2).to(complex_dtype), -1j * w * torch.sinc(theta / (2 * math.pi)) / 2
    if pulses != 'shaped':
        raise ValueError(f'Unknown pulse model {pulses!r}')
    shapes = seq.pulses
    if shapes is None:
        raise ValueError("The sequence has no pulse shapes: use pulses='instantaneous'")
    rotation, steps = shapes.rotation, shapes.steps
    first, shape_of, offset = distinct_shapes(shapes, voxels)
    starts = np.concatenate(([0], np.cumsum(shapes.counts)))
    chunk = max(1, CHUNK_ELEMENTS // max(shapes.counts))
    recompute = torch.is_grad_enabled() and any(
        x.requires_grad for x in (rotation, steps, voxels.b1, voxels.pos, off_resonance)
    )
    a_shapes, b_shapes = [], []
    for r in first:
        cell_rotation = rotation[starts[r] : starts[r + 1]].to(complex_dtype)
        cell_steps = steps[starts[r] : starts[r + 1]].to(dtype)
        parts = []
        for lo in range(0, len(voxels), chunk):
            inputs = (cell_rotation, cell_steps, *(x[lo : lo + chunk] for x in (voxels.b1, voxels.pos, off_resonance)))
            # Checkpointing recomputes the products in the backward pass instead of storing them.
            parts.append(Checkpoint.apply(compose, *inputs) if recompute else compose(*inputs))
        empty = voxels.b1.new_zeros(0)
        a_shapes.append(torch.cat([part[0] for part in parts]) if parts else empty)
        b_shapes.append(torch.cat([part[1] for part in parts]) if parts else empty)
    a = torch.stack(a_shapes)[shape_of]
    b = torch.stack(b_shapes)[shape_of] * torch.polar(torch.ones_like(offset), offset).to(complex_dtype)[:, None]

    # The events contain the precession from the pulse start to its center and on to its end: undo it.
    halves = shapes.halves.to(dtype)
    before, after = (
        (-2 * math.pi) * (halves[:, half, :3] @ voxels.pos.T + halves[:, half, 3:] * off_resonance) for half in (0, 1)
    )
    a = a * torch.polar(torch.ones_like(before), (before + after) / 2)
    b = b * torch.polar(torch.ones_like(before), (before - after) / 2)
    norm = (a.real.square() + a.imag.square() + b.real.square() + b.imag.square()).sqrt()
    return a / norm, b / norm


def pool_pulses(seq: EventSequence, voxels: Voxels) -> tuple[torch.Tensor, torch.Tensor] | None:
    """Get the pulses as each pool sees them, for the prepass: one set per chemical shift of the voxels.

    A pulse that selects one pool by its spectrum barely rotates the others, so a prepass with the nominal
    flip angles would keep the wrong states. For each chemical shift, the flip angle and phase of every pulse
    are those of the shaped rotation at the voxel that the pulse rotates most, among a subset of the voxels
    of that shift: the spins in its slice. The rotation is that of the nominal transmit field: the prepass
    scales the flip angles by B1.

    Parameters
    ----------
    seq
        The sequence.
    voxels
        The voxels.

    Returns
    -------
        Flip angle [rad] and phase [rad] of every pulse for every chemical shift, `(shifts, repetitions)`
        each. None without chemical shifts, pulse shapes or voxels: the pulses are those of ``seq``.
    """
    if voxels.shift is None or seq.pulses is None or not len(voxels):
        return None
    shifts, pool = torch.unique(voxels.shift.detach(), return_inverse=True)
    angles, phases = [], []
    for p in range(len(shifts)):
        members = (pool == p).nonzero().flatten()
        members = members[:: max(1, len(members) // PREPASS_VOXELS)]
        fields: dict[str, Any] = {
            name: getattr(voxels, name).detach().index_select(0, members) for name in ('pos', 'b0', 'shift')
        }
        fields['b1'] = torch.ones_like(voxels.b1[members])
        subset = dataclasses.replace(voxels, **fields, exchange=None)
        a, b = pulse_rotations(seq, subset)
        most = b.abs().argmax(1, keepdim=True)
        a, b = a.gather(1, most)[:, 0], b.gather(1, most)[:, 0]
        # b = -i exp(i phase) sin(angle / 2)
        angles.append(2 * torch.atan2(b.abs(), a.abs()))
        phases.append(torch.angle(b) + math.pi / 2)
    return torch.stack(angles), torch.stack(phases)


def rf_coefficients(seq: EventSequence, voxels: Voxels, pulses: PulseModel = 'shaped') -> torch.Tensor:
    """Get the coefficients of the six RF relations for every pulse and voxel, `(repetitions, 6, voxels)`.

    The relations are ``++, +z, z+, zz, -+, -z`` (target, source): transverse states are Fourier
    components of ``Mxy``, a longitudinal state ``Z`` stands for ``Mz = 2 Re(Z e^{-iφ})``, and ``-``
    targets read the complex conjugate of their source.

    Parameters
    ----------
    seq
        The sequence.
    voxels
        The voxels.
    pulses
        The pulse model, see `pulse_rotations`.
    """
    a, b = pulse_rotations(seq, voxels, pulses)
    excite = 2 * a.conj() * b
    population = a.real.square() + a.imag.square() - b.real.square() - b.imag.square()
    return torch.stack(
        (a.conj().square(), excite, -a.conj() * b.conj(), population.to(a.dtype), -b.square(), excite), 1
    )
