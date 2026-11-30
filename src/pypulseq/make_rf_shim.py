from types import SimpleNamespace

import numpy as np

from pypulseq.utils.tracing import trace, trace_enabled


def make_rf_shim(shim_vec: np.ndarray | list[complex] | tuple[complex, ...]) -> SimpleNamespace:
    """
    Create an event describing RF shimming in the current block.

    It is only valid if the block contains an RF pulse.

    See also `pypulseq.Sequence.sequence.Sequence.add_block()`.

    Parameters
    ----------
    shim_vec : np.ndarray or list[complex] or tuple[complex, ...]
        A 1D array of complex numbers describing the relative amplitude
        and phase of each transmit channel. Row or column vectors (e.g. shape
        (1, N) or (N, 1)) are accepted and flattened.

    Returns
    -------
    rf_shim : SimpleNamespace
        RF shim event with a complex shim vector of shape (N,).

    Raises
    ------
    ValueError
        If `shim_vec` is empty or not a vector.
    """
    shim_vec = np.atleast_1d(np.squeeze(np.asarray(shim_vec, dtype=complex)))
    if shim_vec.ndim != 1:
        raise ValueError(f'shim_vec should have ndim=1. Passed ndim={shim_vec.ndim}')
    if shim_vec.size == 0:
        raise ValueError('shim_vec must not be empty.')

    rf_shim = SimpleNamespace(type='rf_shim', shim_vector=shim_vec)

    if trace_enabled():
        rf_shim.trace = trace()

    return rf_shim
