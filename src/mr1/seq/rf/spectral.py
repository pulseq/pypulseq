"""Spectral filters for spectral-spatial pulses: frequency bands, multiband FIR design and spectral correction.

After the Spectral-Spatial RF Pulse Design toolbox of Kerr and Larson (BSD-3-Clause), in torch.
"""

from __future__ import annotations

import itertools
import math
from collections.abc import Sequence
from dataclasses import dataclass, replace
from typing import Literal

import torch

SpectralFilter = Literal['min', 'max', 'linear']
"""Phase of a spectral filter: minimum, maximum or linear."""

_POINTS_PER_TAP = 32
"""Frequency grid of the filter design: points per tap and unit of normalized frequency."""


@dataclass(frozen=True)
class Band:
    """A frequency band of a spectral filter or pulse: the response stays within ``amplitude ± ripple``.

    For `mr1.seq.rf.spsp`, frequencies are in Hz relative to the RF frequency, and the amplitude and
    ripple are flip angles [rad]; for `spectral_filter`, frequencies are in cycles per sample.
    """

    low: float
    """Lower edge."""

    high: float
    """Upper edge."""

    amplitude: float
    """Response in the band: 0 for a stop band."""

    ripple: float
    """Largest allowed deviation from the amplitude."""


def alias_bands(bands: Sequence[Band], sampling_frequency: float) -> list[Band] | None:
    """Fold bands into one period of a sampled spectrum (``ss_alias`` of the toolbox).

    A filter of samples every ``1 / sampling_frequency`` has a response that repeats with the sampling
    frequency, so each band acts in ``[-1/2, 1/2)`` cycles per sample; a band across the edge is split.
    Overlapping bands merge if their amplitudes agree, with the smaller ripple.

    Parameters
    ----------
    bands
        Bands, frequencies in Hz.
    sampling_frequency
        Samples per second [Hz].

    Returns
    -------
        The bands in cycles per sample, sorted, or None if bands of different amplitudes overlap, or a
        band is wider than the sampling frequency.
    """
    folded = []
    for band in bands:
        if band.high - band.low >= sampling_frequency:
            return None
        low = (band.low / sampling_frequency + 0.5) % 1 - 0.5
        high = low + (band.high - band.low) / sampling_frequency
        if high > 0.5 + 1e-12:  # not for a band that ends at 1/2 up to rounding
            folded += [replace(band, low=low, high=0.5), replace(band, low=-0.5, high=high - 1)]
        else:
            folded.append(replace(band, low=low, high=min(high, 0.5)))
    folded.sort(key=lambda band: band.low)
    merged: list[Band] = []
    for band in folded:
        if merged and band.low <= merged[-1].high:
            last = merged[-1]
            if not math.isclose(band.amplitude, last.amplitude, rel_tol=1e-9, abs_tol=1e-12):
                return None
            merged[-1] = replace(last, high=max(last.high, band.high), ripple=min(last.ripple, band.ripple))
        else:
            merged.append(band)
    # The spectrum is periodic: a band at +1/2 meets one at -1/2.
    first, last = merged[0], merged[-1]
    if (
        len(merged) > 1
        and math.isclose(first.low, -0.5, abs_tol=1e-9)
        and math.isclose(last.high, 0.5, abs_tol=1e-9)
        and not math.isclose(first.amplitude, last.amplitude, rel_tol=1e-9, abs_tol=1e-12)
    ):
        return None
    return merged


def _grid(bands: Sequence[Band], points: float) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Sample the bands: frequencies, amplitudes and ripples at `points` points per unit, at least 4 per band."""
    frequency, amplitude, ripple = [], [], []
    for band in bands:
        count = max(4, math.ceil((band.high - band.low) * points) + 1)
        frequency.append(torch.linspace(band.low, band.high, count, dtype=torch.float64))
        amplitude.append(torch.full((count,), band.amplitude, dtype=torch.float64))
        ripple.append(torch.full((count,), band.ripple, dtype=torch.float64))
    return torch.cat(frequency), torch.cat(amplitude), torch.cat(ripple)


def _between(bands: Sequence[Band], points: float) -> torch.Tensor:
    """Get frequencies of one period, at `points` points per unit, that lie in no band."""
    frequency = torch.arange(-0.5, 0.5, 1 / points, dtype=torch.float64)
    inside = torch.zeros_like(frequency, dtype=torch.bool)
    for band in bands:
        inside |= (frequency >= band.low) & (frequency <= band.high)
    return frequency[~inside]


def _linear_program(cost: torch.Tensor, matrix: torch.Tensor, bound: torch.Tensor) -> torch.Tensor | None:
    """Minimize ``cost @ x`` subject to ``matrix @ x <= bound`` (HiGHS), or None if infeasible."""
    from scipy.optimize import linprog  # imported here: scipy loads slowly

    # Tight tolerances: they are absolute, and the squared magnitude of a stopband is tiny.
    options = {'primal_feasibility_tolerance': 1e-10, 'dual_feasibility_tolerance': 1e-10}
    result = linprog(
        cost.numpy(), A_ub=matrix.numpy(), b_ub=bound.numpy(), bounds=(None, None), method='highs', options=options
    )
    return torch.as_tensor(result.x, dtype=torch.float64) if result.success else None


def _response(taps: torch.Tensor, frequency: torch.Tensor) -> torch.Tensor:
    """Get ``Σ_k taps_k exp(-2πi f k)`` at frequencies in cycles per sample."""
    phase = -2 * math.pi * frequency[:, None] * torch.arange(len(taps), dtype=torch.float64)
    return torch.exp(1j * phase) @ taps.to(torch.complex128)


def _linear_phase(n: int, bands: Sequence[Band]) -> torch.Tensor | None:
    """Design a minimax linear-phase filter of `n` taps (conjugate symmetric, so complex for asymmetric bands).

    A linear program minimizes the largest deviation relative to the ripple of its band; between the bands,
    the response stays below the largest band limit. The amplitude of an even number of taps changes sign
    from -1/2 to 1/2, so the bands are shifted to put the edge of the period into the widest gap between
    them, and the taps shifted back. None if the bands do not fold.
    """
    ordered = sorted(bands, key=lambda band: band.low)
    gaps = [(b.low - a.high, (a.high + b.low) / 2) for a, b in itertools.pairwise(ordered)]
    gaps.append((ordered[0].low + 1 - ordered[-1].high, (ordered[-1].high + ordered[0].low + 1) / 2))
    shift = 0.5 - max(gaps)[1]
    moved = alias_bands([replace(b, low=b.low + shift, high=b.high + shift) for b in bands], 1.0)
    if moved is None:
        return None
    frequency, amplitude, ripple = _grid(moved, _POINTS_PER_TAP * n)
    between = _between(moved, _POINTS_PER_TAP * n)
    lags = (n - 1) / 2 - torch.arange(n // 2, dtype=torch.float64)  # taps k < center, at distance center - k
    angle = 2 * math.pi * torch.cat((frequency, between))[:, None] * lags
    basis = torch.cat(
        [2 * torch.cos(angle), -2 * torch.sin(angle)] + ([torch.ones_like(angle[:, :1])] if n % 2 else []), 1
    )
    # Variables: the coefficients and the relative deviation δ, with |A - a| <= δ ripple in the bands.
    deviation = torch.cat((ripple, torch.zeros_like(between)))[:, None]
    limit = torch.full_like(between, max(b.amplitude + b.ripple for b in moved))
    matrix = torch.cat((torch.cat((basis, -deviation), 1), torch.cat((-basis, -deviation), 1)))
    bound = torch.cat((amplitude, limit, -amplitude, limit))
    cost = torch.zeros(matrix.shape[1], dtype=torch.float64)
    cost[-1] = 1
    x = _linear_program(cost, matrix, bound)
    if x is None or x[-1] > 1:
        return None
    half = torch.complex(x[: n // 2], x[n // 2 : 2 * (n // 2)])
    middle = x[2 * (n // 2) : 2 * (n // 2) + 1].to(torch.complex128) if n % 2 else half[:0]
    phase = -2 * math.pi * shift * (torch.arange(n, dtype=torch.float64) - (n - 1) / 2)  # keeps the symmetry
    return torch.cat((half, middle, half.conj().flip(0))) * torch.exp(1j * phase)


def _minimum_phase_filter(n: int, bands: Sequence[Band]) -> torch.Tensor | None:
    """Design a minimum-phase filter of `n` taps from its squared magnitude, or None if no squared magnitude fits.

    As ``fir_minphase_power`` of the toolbox: the squared magnitude, a Hermitian autocorrelation of
    ``2n - 1`` lags, is fitted to the squared band limits, kept above 2 % of the narrowest of them so
    that it can be factored, and its minimum-phase root found with the cepstrum. Of the squared
    magnitudes within the limits, a linear program finds the one of the lowest power, as the toolbox
    intends; between the bands, and on the FFT grid of the factorization, it stays within the lowest
    and the highest band limit.
    """
    points = 16 * _POINTS_PER_TAP * n  # the fine grid that the result must meet
    frequency, amplitude, ripple = _grid(bands, points)
    upper = (amplitude + 0.98 * ripple) ** 2  # margin for the factor
    lower = (amplitude - 0.98 * ripple).clamp_min(0) ** 2
    lower = lower.clamp_min(0.02 * float((upper - lower).min()))
    size = max(4096, 1 << (64 * n - 1).bit_length())
    elsewhere = torch.cat((_between(bands, points), torch.fft.fftfreq(size, dtype=torch.float64)))
    frequency = torch.cat((frequency, elsewhere))
    upper = torch.cat((upper, torch.full_like(elsewhere, float(upper.max()))))
    lower = torch.cat((lower, torch.full_like(elsewhere, float(lower.min()))))
    # P(f) = r_0 + 2 Re Σ r_k exp(-2πi f k), with the variables r_0, Re r_k and Im r_k.
    angle = 2 * math.pi * frequency[:, None] * torch.arange(1, n, dtype=torch.float64)
    basis = torch.cat((torch.ones_like(frequency)[:, None], 2 * torch.cos(angle), 2 * torch.sin(angle)), 1)
    cost = torch.zeros(basis.shape[1], dtype=torch.float64)
    cost[0] = 1  # the power of the filter, Σ |taps|²
    # Cutting planes: solve on every 16th point, add the points of the fine grid that the solution violates.
    active = torch.zeros(len(frequency), dtype=torch.bool)
    active[::16] = True
    slack = 1e-3 * (upper - lower).min()
    for _ in range(20):
        x = _linear_program(
            cost, torch.cat((basis[active], -basis[active])), torch.cat((upper[active], -lower[active]))
        )
        if x is None:
            return None
        power = basis @ x
        violated = (power > upper + slack) | (power < lower - slack)
        if not bool(violated[~active].any()):
            break
        active |= violated
    power = power[-size:]  # on the FFT grid
    power = power - power.min().clamp_max(0) * (1 + 1e-6)  # non-negative also between the grid points
    return minimum_phase(power.clamp_min(1e-300).sqrt(), n)


def _design(n: int, bands: Sequence[Band], filter_type: SpectralFilter) -> torch.Tensor | None:
    """Design a filter of `n` taps, or None if it does not meet the bands."""
    taps = _linear_phase(n, bands) if filter_type == 'linear' else _minimum_phase_filter(n, bands)
    if taps is None:
        return None
    frequency, amplitude, ripple = _grid(bands, _POINTS_PER_TAP * max(n, 8))
    if not bool(((_response(taps, frequency).abs() - amplitude).abs() <= ripple * (1 + 1e-6)).all()):
        return None
    return taps.conj().flip(0) if filter_type == 'max' else taps  # maximum phase: the same magnitude


def spectral_filter(
    bands: Sequence[Band],
    num_taps: int | None = None,
    *,
    filter_type: SpectralFilter = 'min',
    max_taps: int = 32,
) -> torch.Tensor:
    """Design a multiband FIR filter whose magnitude response stays within bands.

    The response is ``H(f) = Σ_k taps_k exp(-2πi f k)`` at ``f`` in cycles per sample. Bands that are
    not symmetric about 0 give complex taps. Linear programs (scipy's HiGHS) find minimum- and
    maximum-phase filters of the lowest power and minimax linear-phase filters; the toolbox of Kerr and
    Larson reaches similar filters with complex Parks-McClellan designs, so the taps differ slightly.

    Parameters
    ----------
    bands
        Bands in cycles per sample, within ``[-1/2, 1/2]`` (see `alias_bands`).
    num_taps
        Number of taps; None: the fewest that meet the bands, up to `max_taps`.
    filter_type
        ``'min'``: minimum phase, the largest taps first; ``'max'``: maximum phase, its reverse;
        ``'linear'``: linear phase, conjugate symmetric.
    max_taps
        Most taps to try without `num_taps`.

    Returns
    -------
        The taps, complex128.
    """
    if num_taps is not None:
        taps = _design(num_taps, bands, filter_type)
        if taps is None:
            raise ValueError(f'No filter of {num_taps} taps meets the bands: use more taps or larger ripples')
        return taps
    # More taps meet the bands if fewer do (one more for minimum phase, two more, one per side, for linear
    # phase): double the number of taps until the bands are met, then bisect; for linear phase separately
    # for odd and even numbers.
    found: list[tuple[int, torch.Tensor]] = []
    step = 2 if filter_type == 'linear' else 1
    for first in range(1, step + 1):
        numbers = range(first, max_taps + 1, step)
        if not numbers:
            continue
        failed, index = -1, 0
        best = _design(numbers[0], bands, filter_type)
        while best is None and index < len(numbers) - 1:
            failed, index = index, min(2 * index + 1, len(numbers) - 1)
            best = _design(numbers[index], bands, filter_type)
        if best is None:
            continue
        while index - failed > 1:  # numbers[index] meets the bands, numbers[failed] does not
            middle = (failed + index) // 2
            taps = _design(numbers[middle], bands, filter_type)
            if taps is None:
                failed = middle
            else:
                index, best = middle, taps
        found.append((numbers[index], best))
    if not found:
        raise ValueError(f'No filter of up to {max_taps} taps meets the bands: allow more taps or larger ripples')
    return min(found, key=lambda item: item[0])[1]


def spectral_correction(
    taps: torch.Tensor,
    offsets: torch.Tensor,
    bands: Sequence[Band],
    *,
    alternate: bool = False,
    regularization: float = 1e-6,
) -> torch.Tensor:
    """Get taps for samples that play off the sub-pulse centers, with the response of `taps` in the bands.

    The spectral response of a spectral-spatial pulse is that of its taps if each sub-pulse plays at one
    instant. A sample that plays ``offset`` periods after its sub-pulse center sees taps at the times
    ``k + offset``; the least-squares taps for these times keep the response within the bands
    (``ss_spect_correct`` of the toolbox).

    Parameters
    ----------
    taps
        Taps of the filter, one per sub-pulse `(n,)`.
    offsets
        Time of each sample after the center of its sub-pulse, in periods `(m,)`.
    bands
        Bands in cycles per period, not folded: the response is not periodic once the samples are offset.
    alternate
        Offsets alternate in sign from sub-pulse to sub-pulse, as on an echo-planar gradient.
    regularization
        Tikhonov weight relative to the largest squared singular value of each fit; 0: the pseudo-inverse.
        Narrow bands make the fit ill-conditioned, and the unregularized taps can then grow by orders of
        magnitude; the default keeps them bounded and changes well-conditioned fits negligibly.

    Returns
    -------
        The taps of each sample `(m, n)`.
    """
    n = len(taps)
    frequency = _grid(bands, 15 * n / sum(band.high - band.low for band in bands))[0]
    index = torch.arange(n, dtype=torch.float64)
    sign = (-1.0) ** index if alternate else torch.ones_like(index)
    times = index + offsets.to(torch.float64)[:, None] * sign  # (m, n)
    reference = _response(taps, frequency)
    phase = -2 * math.pi * frequency[None, :, None] * times[:, None, :]
    actual = torch.exp(1j * phase)  # (m, frequencies, n)
    left, singular, right = torch.linalg.svd(actual, full_matrices=False)
    largest = singular[:, :1]
    gain = singular / (singular**2 + regularization * largest**2)
    gain = torch.where(singular > 1e-15 * largest, gain, 0)  # the cutoff of pinv
    return torch.einsum('mkn,mk->mn', right.conj(), torch.einsum('mfk,f->mk', left.conj(), reference) * gain)


def minimum_phase(magnitude: torch.Tensor, n: int) -> torch.Tensor:
    """Get the first `n` taps of the minimum-phase filter with the `magnitude` response on the FFT grid (cepstrum).

    The magnitude need not be symmetric: an asymmetric one gives complex taps.
    """
    size = len(magnitude)
    cepstrum = torch.fft.ifft(torch.log(magnitude))
    fold = torch.zeros(size, dtype=torch.float64, device=magnitude.device)
    fold[0], fold[size // 2] = 1, 1
    fold[1 : size // 2] = 2
    return torch.fft.ifft(torch.exp(torch.fft.fft(cepstrum * fold)))[:n]
