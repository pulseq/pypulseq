"""Small-tip pulse design by regularized least squares."""

from __future__ import annotations

import math

import torch

from mr1.seq.events import RF, Scalar, as_float64
from mr1.seq.pulses import _dwell
from mr1.seq.rf.profiles import designed_rf
from mr1.seq.system import Opts


def small_tip_matrix(offset: torch.Tensor, samples: int, dwell: float, center: float | None = None) -> torch.Tensor:
    """Get the small-tip model from the rotation per sample [rad] to the complex flip angle [rad].

    ``θ exp(iφ)(f) = Σ_j x_j exp(-2πi f (t_j - center))`` for samples ``x_j = 2π dwell s_j``
    held for one `dwell` each, centered on ``t_j = (j + 0.5) dwell``.

    Parameters
    ----------
    offset
        Off-resonance of each spin [Hz], `(n,)`; under a constant gradient ``G`` [Hz/m] at position
        ``r`` [m] it is ``G · r + B0``.
    samples
        Number of RF samples.
    dwell
        Sample spacing [s].
    center
        Time of the pulse center after the pulse start [s]; None: the middle.

    Returns
    -------
        Complex matrix `(n, samples)`.
    """
    offset = torch.as_tensor(offset, dtype=torch.float64)
    center = samples * dwell / 2 if center is None else center
    time = (torch.arange(samples, dtype=torch.float64, device=offset.device) + 0.5) * dwell - center
    phase = -2 * math.pi * offset[:, None] * time
    return torch.exp(1j * phase)


def small_tip(
    target: torch.Tensor,
    offset: torch.Tensor,
    duration: float,
    *,
    weight: torch.Tensor | None = None,
    regularization: Scalar = 1e-6,
    dwell: float | None = None,
    center: float | None = None,
    delay: float | None = None,
    freq_offset: Scalar = 0.0,
    phase_offset: Scalar = 0.0,
    freq_ppm: Scalar = 0.0,
    phase_ppm: Scalar = 0.0,
    system: Opts | None = None,
    use: str = 'excitation',
) -> RF:
    """Design a pulse whose small-tip profile fits a target, by regularized least squares.

    Minimizes, over the rotations per sample ``x_j = 2π dwell s_j`` [rad] (`small_tip_matrix` A)::

        Σ_f w_f |(A x)_f - target_f|² / Σ_f w_f  +  regularization · T ∫ |2π s(t)|² dt

    The first term is the weighted mean squared error [rad²], independent of how densely the
    offsets sample the profile; the second the RF energy, scaled to the squared flip angle of a
    hard pulse of the same energy and duration T, independent of `dwell`. Differentiable with
    respect to `target`, `offset`, `weight` and `regularization`.

    The approximation holds for small flip angles; check the result with
    `mr1.seq.rf.profile`. For a slice, give the offsets as ``G · z`` of the slice-select
    gradient ``G`` [Hz/m] that will play during the pulse.

    Parameters
    ----------
    target
        Complex flip angle ``θ exp(iφ)`` [rad] at each offset, `(n,)`; a real target puts the RF
        along the x axis.
    offset
        Off-resonance of each target point [Hz], `(n,)`, relative to the RF frequency.
    duration
        Duration of the pulse [s], a multiple of `dwell`.
    weight
        Non-negative weight of each target point, `(n,)`; zero for don't-care regions. None: all one.
    regularization
        Weight of the RF energy, see above; trades fidelity for RF amplitude. Zero solves the
        plain least-squares problem.
    dwell
        Sample spacing [s]; None: the RF raster of `system`.
    center
        Time of the pulse center (the reference of the profile phase) after the pulse start [s];
        None: the middle.
    delay
        Delay after the start of the block [s]; None: the RF dead time.
    freq_offset, phase_offset, freq_ppm, phase_ppm
        Frequency [Hz] and phase [rad] offsets of the RF event, and their parts relative to the
        Larmor frequency [ppm]: the profile at ``offset`` plus the RF frequency is the target
        rotated by the phase offset, see `designed_rf`.
    system
        System limits; None: the defaults.
    use
        RF use, see `mr1.seq.events.RF_USES`.

    Returns
    -------
        The pulse.
    """
    system = system or Opts()
    dwell = _dwell(dwell, system)
    samples = round(duration / dwell)
    offset = torch.as_tensor(offset, dtype=torch.float64)
    target = torch.as_tensor(target, dtype=torch.complex128)
    weight = torch.ones_like(offset) if weight is None else torch.as_tensor(weight, dtype=torch.float64)
    regularization = as_float64(regularization).to(offset.device)
    center = samples * dwell / 2 if center is None else center
    matrix = small_tip_matrix(offset, samples, dwell, center)
    weight = weight.to(offset.device)
    weight = weight / weight.sum()
    weighted = matrix.conj().T * weight
    if bool(regularization > 0):  # normal equations: (Aᴴ W A + λ N I) x = Aᴴ W target
        normal = weighted @ matrix + regularization * samples * torch.eye(
            samples, dtype=torch.float64, device=offset.device
        )
        rotation = torch.cholesky_solve((weighted @ target)[:, None], torch.linalg.cholesky(normal))[:, 0]
    else:
        root = weight.sqrt()
        solution = torch.linalg.lstsq(
            matrix * root[:, None], (target * root)[:, None], driver='gelsd' if matrix.is_cpu else None
        )
        rotation = solution.solution[:, 0]
    return designed_rf(
        rotation,
        dwell,
        center,
        delay=delay,
        freq_offset=freq_offset,
        phase_offset=phase_offset,
        freq_ppm=freq_ppm,
        phase_ppm=phase_ppm,
        system=system,
        use=use,
    )
