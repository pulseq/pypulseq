from __future__ import annotations

import typing
from math import comb

import numpy as np
from scipy.interpolate import PPoly

if typing.TYPE_CHECKING:
    from pypulseq.Sequence.sequence import Sequence


def calc_moments_btensor(
    seq: Sequence,
    calc_b: bool = True,
    calc_m1: bool = False,
    calc_m2: bool = False,
    calc_m3: bool = False,
    n_dummy: int = 0,
) -> tuple[np.ndarray, ...]:
    """
    B-tensor calculator for Sequence object.

    Parameters
    ----------
    seq : Sequence
        The Pulseq sequence object.
    calc_b : bool, default=True
        Toggle B-Tensor calculation.
    calc_m1 : bool, default=False
        Toggle first-order gradient moment calculation.
    calc_m2 : bool, default=False
        Toggle second-order gradient moment calculation.
    calc_m3 : bool, default=False
        Toggle third-order gradient moment calculation.
    n_dummy : int, default=0
        Number of dummy scans to be skipped for the calculation.

    Returns
    -------
    b : np.ndarray
        The B-tensor for each of the R sequence repetitions.
        It is shaped (R, 3, 3).
    m1 : np.ndarray
        First-order gradient moment along (x, y, z) for each of
        the R sequence repetitions. It is shaped (R, 3).
    m2 : np.ndarray
        Second-order gradient moment along (x, y, z) for each of
        the R sequence repetitions. It is shaped (R, 3).
    m3 : np.ndarray
        Third-order gradient moment along (x, y, z) for each of
        the R sequence repetitions. It is shaped (R, 3).

    Notes
    -----
    - Uses 2*pi scaling like MATLAB (phase/radians convention).
    - Assumes one excitation defines each repetition/TR segment.
    - TE per repetition is computed as t_echo = 2*t_refocusing - t_excitation
      (same limitation as MATLAB: not correct for more complex refocusing schemes).
    """
    if calc_b is False and calc_m1 is False and calc_m2 is False and calc_m3 is False:
        raise ValueError('At least one output among B, m1, m2, m3 must be requested')
    if n_dummy < 0:
        raise ValueError('n_dummy must be >= 0')

    # Get RF timing
    t_excitation, _, t_refocusing, _ = seq.rf_times()
    n_exc = len(t_excitation)
    if n_exc == 0:
        raise ValueError('No excitations found in sequence (t_excitation is empty).')

    if len(t_refocusing) < n_exc:
        raise ValueError(
            'Not enough refocusing pulses found for calc_moments_btensor. '
            f'Need at least {n_exc}, found {len(t_refocusing)}.'
        )

    if n_dummy >= n_exc:
        raise ValueError(f'n_dummy={n_dummy} must be < number of excitations ({n_exc}).')

    # Gradients as PPoly (x,y,z)
    gw_pp = seq.get_gradients()
    if len(gw_pp) < 3:
        raise ValueError('Expected 3 gradient channels from seq.get_gradients().')

    # Build global knot grid like MATLAB unique([breaks, t_exc, t_ref, t_echo])
    grad_knots_list = []
    for g in gw_pp[:3]:
        if g is not None:
            grad_knots_list.append(np.asarray(g.x, dtype=float))
    grad_knots = np.concatenate(grad_knots_list) if grad_knots_list else np.array([], dtype=float)

    t_exc = np.asarray(t_excitation, dtype=float)
    t_ref = np.asarray(t_refocusing[:n_exc], dtype=float)
    t_echo = 2.0 * t_ref - t_exc  # MATLAB TODO caveat
    tn = _unique_sorted(np.concatenate([grad_knots, t_exc, t_ref, t_echo]))

    # If gradients are empty and tn degenerate, still need a minimal grid.
    if tn.size < 2:
        raise ValueError('Unable to build a valid time grid for gradients (tn has <2 points).')

    g_lin = [_fill_pp_coefs(gw_pp[i], tn) for i in range(3)]

    # repetitions after dummy
    n_rep = n_exc - n_dummy

    b = np.zeros((n_rep, 3, 3), dtype=float)
    m1 = np.zeros((n_rep, 3), dtype=float)
    m2 = np.zeros((n_rep, 3), dtype=float)
    m3 = np.zeros((n_rep, 3), dtype=float)

    seq_end = float(tn[-1])

    for r in range(n_rep):
        k = r + n_dummy  # absolute repetition index in t_exc/t_ref arrays

        t0 = float(t_exc[k])
        t1 = float(t_exc[k + 1]) if (k < n_exc - 1) else seq_end
        te = float(t_echo[k])
        tref = float(t_ref[k])

        if te < t0 or te > t1:
            raise ValueError(f'Computed TE={te} is outside repetition segment [{t0},{t1}] for repetition {r} (k={k}).')

        # restrict gradients to repetition segment and apply refocusing sign flip
        g_tr = [_restrict_piecewise_linear(g_lin[i], t0, t1) for i in range(3)]
        g_tr = [_flip_after(g_tr[i], tref) for i in range(3)]

        if calc_b:
            # q(t) = 2*pi * integral g dt (piecewise quadratic)
            q_pp: list[PPoly | None] = []
            for i in range(3):
                g = g_tr[i]
                if g is None:
                    q_pp.append(None)
                else:
                    q = g.antiderivative()
                    q_pp.append(PPoly(2.0 * np.pi * q.c, q.x, extrapolate=False))

            # B = integral q_i * q_j dt, evaluated at TE (as in MATLAB)
            for i in range(3):
                for j in range(3):
                    q_i = q_pp[i]
                    q_j = q_pp[j]
                    if q_i is None or q_j is None:
                        continue
                    c = np.stack([np.convolve(q_i.c[:, k], q_j.c[:, k]) for k in range(q_i.c.shape[1])], axis=-1)
                    b[r, i, j] = float(PPoly(c, q_i.x, extrapolate=False).antiderivative()(te))

        # m_n = 2*pi * integral g(t) * (t - t0)^n dt, evaluated at TE (as in MATLAB)
        for n, m, calc_m in ((1, m1, calc_m1), (2, m2, calc_m2), (3, m3, calc_m3)):
            if not calc_m:
                continue
            for i in range(3):
                g = g_tr[i]
                if g is None:
                    continue
                t_pow = _local_power_coefs(g.x[:-1] - t0, n)
                c = np.stack([np.convolve(g.c[:, k], t_pow[:, k]) for k in range(g.c.shape[1])], axis=-1)
                m[r, i] = 2.0 * np.pi * float(PPoly(c, g.x, extrapolate=False).antiderivative()(te))

    return b, m1, m2, m3


def _unique_sorted(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return x
    return np.unique(x)


def _fill_pp_coefs(pp: PPoly | None, xn: np.ndarray) -> PPoly | None:
    """
    Direct translation of MATLAB's fillPpCoefs function.
    """
    if pp is None:
        return None

    if xn.size < 2:
        return None

    x_old = pp.x
    c_old = pp.c
    order = c_old.shape[0]
    n_intervals = len(xn) - 1

    # Find indices (both knot vectors are sorted, so use a binary search)
    x_start = x_old[:-1]
    pos = np.searchsorted(x_start, xn[:-1])
    lo = np.clip(pos - 1, 0, x_start.size - 1)
    hi = np.clip(pos, 0, x_start.size - 1)
    idx = np.where(np.abs(x_start[hi] - xn[:-1]) < 1e-14, hi + 1, 0)
    idx = np.where(np.abs(x_start[lo] - xn[:-1]) < 1e-14, lo + 1, idx)

    new_coefs = np.zeros((order, n_intervals))

    for i in range(n_intervals):
        if idx[i] > 0:
            # Simple copy
            new_coefs[:, i] = c_old[:, idx[i] - 1]
        elif i > 0:
            # Taylor expansion with proper binomial coefficient
            dx = xn[i] - xn[i - 1]
            for k in range(order):
                for l in range(k + 1):
                    new_coefs[order - 1 - l, i] += new_coefs[order - 1 - k, i - 1] * comb(k, l) * (dx ** (k - l))

    return PPoly(new_coefs, xn, extrapolate=False)


def _restrict_piecewise_linear(pp_lin: PPoly | None, a: float, b: float) -> PPoly | None:
    if pp_lin is None:
        return None
    if b <= a:
        return None
    knots = pp_lin.x
    grid = _unique_sorted(np.concatenate(([a], knots[(knots > a) & (knots < b)], [b])))
    return _fill_pp_coefs(pp_lin, grid)


def _flip_after(pp_lin: PPoly | None, t_flip: float) -> PPoly | None:
    if pp_lin is None:
        return None

    x = pp_lin.x
    if t_flip <= x[0]:
        return PPoly(-pp_lin.c, x, extrapolate=False)
    if t_flip >= x[-1]:
        return pp_lin

    grid = _unique_sorted(np.concatenate((x, [t_flip])))
    pp2 = _fill_pp_coefs(pp_lin, grid)
    if pp2 is None:
        return None

    x2 = pp2.x
    mask = x2[:-1] >= t_flip
    c2 = pp2.c.copy()
    c2[:, mask] *= -1
    return PPoly(c2, x2, extrapolate=False)


def _local_power_coefs(d: np.ndarray, n: int) -> np.ndarray:
    """
    PPoly coefficients of (t - t0)^n on intervals starting at t0 + d.
    (s + d)^n = sum_j comb(n, j) * d^(n - j) * s^j, highest power first.
    """
    return np.stack([comb(n, j) * d ** (n - j) for j in range(n, -1, -1)])
