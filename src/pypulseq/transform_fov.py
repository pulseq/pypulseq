import numbers
from copy import copy
from types import SimpleNamespace
from typing import TYPE_CHECKING
from warnings import warn

import numpy as np
from scipy.interpolate import PPoly

from pypulseq import eps
from pypulseq.block_to_events import block_to_events
from pypulseq.make_delay import make_delay
from pypulseq.make_rotation import make_rotation
from pypulseq.opts import Opts
from pypulseq.rotate_3d import rotate_3d
from pypulseq.scale_grad import scale_grad

if TYPE_CHECKING:
    from pypulseq.Sequence.sequence import Sequence


class TransformFOV:
    """
    Shift, rotate or scale the imaging volume of a single block, a range of blocks or an entire sequence.

    The transformations are applied in the following order: scale, translation, rotation. Translation and rotation
    can be combined into the homogeneous transform matrix `transform`, which must not contain scaling; `scale` can
    still be provided separately.

    The translation is applied by adjusting the frequency and phase offsets of the RF and ADC events according to the
    gradients played out in the same block. If the gradient is not constant during an RF pulse, the residual phase is
    applied to the RF signal; if it is not constant during an ADC event, the residual phase is stored in the
    `phase_modulation` attribute of the ADC event. The phase accumulated by the gradients of each block is carried over
    to the following blocks.

    The labels 'NOPOS' and 'NOROT' set in the processed blocks are respected: 'NOPOS' disables the translation and
    'NOROT' disables the rotation of the following blocks until the label is cleared.

    Parameters
    ----------
    rotation : numpy.ndarray, optional
        3x3 rotation matrix.
    translation : numpy.ndarray, optional
        Translation vector [x, y, z] in meters (m), in the original (non-rotated) logical Pulseq coordinates.
    scale : numpy.ndarray, optional
        Gradient scaling vector [x, y, z] in the original (non-rotated) logical Pulseq coordinates. The FOV size is
        *divided* by the provided values. A scaling of 0 on one or several axes sets the gradients on these axes to 0.
    transform : numpy.ndarray, optional
        4x4 homogeneous transform matrix, used as an alternative to a combination of `rotation` and `translation`.
        If `transform` is specified, neither `translation` nor `rotation` can be provided, but `scale` can. In contrast
        to `translation`, the translation part of `transform` is in the world/lab (i.e. new, rotated) coordinates, in
        accordance with the standard homogeneous transform definition.
    use_rotation_extension : bool, default=False
        Whether the rotation is applied via the rotation extension (and thus by the interpreter) instead of rotating
        the gradient events immediately. If the input blocks already use the rotation extension and
        `use_rotation_extension` is False, the gradient events are rotated by the stored rotation prior to further
        calculations.
    prior_phase_cycle : float, default=0
        Previously accumulated phase in cycles, e.g. for combining several `TransformFOV` instances.
    system : Opts, default=Opts()
        System limits.

    Attributes
    ----------
    rotation : numpy.ndarray or None
        3x3 rotation matrix, or None if no rotation is applied.
    translation : numpy.ndarray or None
        Translation vector [x, y, z] in meters (m), or None if no translation is applied.
    scale : numpy.ndarray or None
        Gradient scaling vector [x, y, z], or None if no scaling is applied.

    Raises
    ------
    ValueError
        If `transform` is combined with `rotation` or `translation`.
        If none of `rotation`, `translation`, `scale` or `transform` is provided.
        If any of the parameters has an invalid shape or type.

    Examples
    --------
    >>> fov = pp.TransformFOV(rotation=rot_matrix, translation=[0.01, 0, 0], system=system)
    >>> seq.add_block(*fov.apply_to_block(rf, gz))
    >>> seq_rotated = fov.apply_to_seq(seq)

    See Also
    --------
    pypulseq.rotate_3d.rotate_3d : Rotate gradient events.
    pypulseq.make_rotation.make_rotation : Create a rotation extension event.
    """

    def __init__(
        self,
        rotation: np.ndarray | None = None,
        translation: np.ndarray | list | tuple | None = None,
        scale: np.ndarray | list | tuple | None = None,
        transform: np.ndarray | None = None,
        use_rotation_extension: bool = False,
        prior_phase_cycle: float = 0.0,
        system: Opts | None = None,
    ):
        if rotation is not None:
            rotation = np.asarray(rotation, dtype=float)
            if rotation.shape != (3, 3):
                raise ValueError(f'rotation must be a 3x3 matrix, got shape {rotation.shape}.')
        if translation is not None:
            translation = np.asarray(translation, dtype=float)
            if translation.size != 3:
                raise ValueError(f'translation must have 3 elements, got {translation.size}.')
            translation = translation.ravel()
        if scale is not None:
            scale = np.asarray(scale, dtype=float)
            if scale.size != 3:
                raise ValueError(f'scale must have 3 elements, got {scale.size}.')
            scale = scale.ravel()
        if transform is not None:
            transform = np.asarray(transform, dtype=float)
            if transform.shape != (4, 4):
                raise ValueError(f'transform must be a 4x4 matrix, got shape {transform.shape}.')
        if not isinstance(use_rotation_extension, (bool, np.bool_)):
            raise ValueError('use_rotation_extension must be a boolean.')
        if not isinstance(prior_phase_cycle, numbers.Real):
            raise ValueError('prior_phase_cycle must be a scalar.')

        if transform is not None:
            if rotation is not None or translation is not None:
                raise ValueError(
                    "Neither 'translation' nor 'rotation' can be provided in combination with 'transform'."
                )
            rotation = transform[:3, :3]
            off = transform[3, :3]  # TODO: check whether this is indeed the column
            translation = rotation @ off  # TODO: check the direction of the rotation (or inverse)
            # Alternative: translation column of the standard 4x4 homogeneous matrix
            # off = transform[:3, 3]
            # translation = rotation @ off
        elif rotation is None and translation is None and scale is None:
            raise ValueError('At least one transforming parameter needs to be provided.')

        self.rotation = rotation
        self.translation = translation
        self.scale = scale
        self._prior_phase_cycle = prior_phase_cycle
        self._use_rotation_extension = bool(use_rotation_extension)

        self._rotation_quaternion = None
        if self._use_rotation_extension and self.rotation is not None:
            self._rotation_quaternion = make_rotation(rot_matrix=self.rotation).rot_quaternion

        self._system = Opts.default if system is None else system
        self._labels = {'NOPOS': 0, 'NOROT': 0, 'NOSCL': 0}

    def apply_to_block(self, *args: SimpleNamespace | list | tuple) -> list[SimpleNamespace]:
        """
        Apply the transformation to a single block.

        The phase accumulated by the gradients of the block and the state of the 'NOPOS' and 'NOROT' labels are
        stored in the object and carried over to the next call, so the blocks of a sequence must be processed in
        order.

        Parameters
        ----------
        args : SimpleNamespace, list or tuple
            Events of the block to be transformed. Can also be a single block (as returned by `Sequence.get_block()`)
            or lists of events, e.g. the output of a previous `apply_to_block()` call.

        Returns
        -------
        events : list[SimpleNamespace]
            Transformed events. Can be passed to `Sequence.add_block()` as `seq.add_block(*events)`.

        Raises
        ------
        ValueError
            If a gradient event has no or an unsupported channel.
        """
        # Convert the input into a plain list of events
        block_events = []
        for arg in args:
            if isinstance(arg, (list, tuple)):
                block_events.extend(arg)
            else:
                block_events.append(arg)

        # See if we've got a block as a single object, then convert it to a list of events
        if len(block_events) == 1 and hasattr(block_events[0], 'rf'):
            block_events = list(block_to_events(block_events[0]))

        # Extract the RF, ADC and gradient events from the input
        rf = None
        adc = None
        grads = [None, None, None]
        other = []
        rot_ext_quaternion = None
        for e in block_events:
            if e is None:
                continue
            if isinstance(e, numbers.Real):
                other.append(make_delay(e))  # block_duration of a block passed as input
                continue
            event_type = getattr(e, 'type', None)
            if event_type in ('labelset', 'labelinc'):
                if event_type == 'labelset' and e.label in self._labels:
                    self._labels[e.label] = e.value
                other.append(e)
                continue
            if event_type == 'rf':
                rf = copy(e)
            elif event_type == 'adc':
                adc = copy(e)
            elif event_type in ('trap', 'grad'):
                if not hasattr(e, 'channel'):
                    raise ValueError('Unspecified gradient channel for the gradient object.')
                if e.channel not in ('x', 'y', 'z'):
                    raise ValueError(f'Unsupported gradient channel {e.channel} for the gradient object.')
                grads['xyz'.index(e.channel)] = e
            elif event_type == 'rot3D':
                rot_ext_quaternion = e.rot_quaternion
            else:
                other.append(e)

        grad_raster_time = self._system.grad_raster_time

        # Scale (applied first, prior to any other transformation)
        if self.scale is not None:
            for i in range(3):
                if grads[i] is not None:
                    grads[i] = scale_grad(grad=grads[i], scale=self.scale[i], system=self._system)

        # Translation
        if self.translation is not None:
            # Extract the first and the last time points of the RF and/or ADC events in the block
            t_start = None
            t_end = None
            if rf is not None and adc is not None:
                t_start_adc, t_end_adc = _extract_time(adc)
                t_start_rf, t_end_rf = _extract_time(rf)
                t_start = min(t_start_adc, t_start_rf)
                t_end = max(t_end_adc, t_end_rf)
            elif rf is not None:
                t_start, t_end = _extract_time(rf)
            elif adc is not None:
                t_start, t_end = _extract_time(adc)

            # Remove IDs because the events are changed below
            if rf is not None and hasattr(rf, 'id'):
                delattr(rf, 'id')
            if adc is not None and hasattr(adc, 'id'):
                delattr(adc, 'id')

            # If the block uses the rotation extension and the object is configured not to use it, the gradients
            # are rotated now
            if not self._use_rotation_extension and rot_ext_quaternion is not None:
                grads = _rotate_grads(grads, rot_ext_quaternion, self._system)
                rot_ext_quaternion = None

            # In a block with 'NOROT' the gradients are rotated backwards, because we are normally in the local
            # logical coordinates, which would be rotated if there were no 'NOROT' label. The gradients are restored
            # below.
            # WARNING: this is probably not compatible with `use_rotation_extension`.
            grads_backup = None
            if self._labels['NOROT']:
                grads_backup = grads
                grads = _rotate_grads(grads, self.rotation.T, self._system)

            # Phase cycle of the current block
            phase_cycle_this_block = 0

            # Apply the prior phase cycle to RF and ADC only if 'NOPOS' is not set
            if not self._labels['NOPOS']:
                if rf is not None:
                    rf.phase_offset = rf.phase_offset + 2 * np.pi * self._prior_phase_cycle
                if adc is not None:
                    adc.phase_offset = adc.phase_offset + 2 * np.pi * self._prior_phase_cycle

            # 1 - make a piecewise polynomial for each gradient of the block
            # 2 - only if 'NOPOS' is not set, calculate the RF and ADC phase and frequency offsets caused by that
            #     single gradient
            # 3 - update the phase cycle of the current block
            # 4 - update the prior phase cycle
            for i in range(3):
                if abs(self.translation[i]) <= eps:  # no shift in this direction
                    continue
                g = grads[i]
                if g is None:  # no gradient in the direction of the shift
                    continue

                # 1 - make the piecewise polynomial
                if g.type == 'trap':
                    if abs(g.flat_time) > eps:
                        tt = g.delay + np.cumsum([0, g.rise_time, g.flat_time, g.fall_time])
                        waveform = g.amplitude * np.array([0, 1, 1, 0])
                    elif abs(g.rise_time) > eps and abs(g.fall_time) > eps:  # triangular gradient
                        tt = g.delay + np.cumsum([0, g.rise_time, g.fall_time])
                        waveform = g.amplitude * np.array([0, 1, 0])
                    else:  # 'empty' gradients are skipped
                        if abs(g.amplitude) > eps:
                            warn("'empty' gradient with non-zero magnitude detected", stacklevel=2)
                        continue
                else:  # extended trapezoid or arbitrary gradient
                    tt = g.delay + g.tt
                    waveform = g.waveform

                breaks, coefs, tt_extended, waveform_extended = _generate_breaks_coefs(
                    g, tt, waveform, grad_raster_time, t_start, t_end
                )
                f_pp = PPoly(coefs.T, breaks)
                fi_pp = f_pp.antiderivative()
                fi_breaks = fi_pp.x
                fi_coefs = fi_pp.c.T
                shift = self.translation[i]

                # 2 - apply the RF and ADC phase and frequency offsets of the current gradient only
                if not self._labels['NOPOS']:
                    for e in (rf, adc):
                        if e is None:
                            continue
                        t_s, t_e = _extract_time(e)
                        if _is_grad_const(tt_extended, waveform_extended, t_s, t_e):
                            # Constant gradient: adjust the frequency and phase offsets of the RF or ADC event
                            freq = shift * float(f_pp(t_s))
                            phase_cycle = _frac(
                                _accurate_mod_pp(fi_breaks, fi_coefs, t_s, shift) - freq * (t_s - e.delay)
                            )
                            e.freq_offset = e.freq_offset + freq
                            e.phase_offset = e.phase_offset + 2 * np.pi * phase_cycle
                        elif e.type == 'rf':
                            # Non-constant gradient: the residual phase is added to the RF signal
                            f_center = float(f_pp(rf.delay + rf.center))
                            freq = shift * f_center
                            rf.freq_offset = rf.freq_offset + freq
                            fi_center_shift = _accurate_mod_pp(fi_breaks, fi_coefs, rf.delay + rf.center, shift)
                            phase_cycle = _frac(fi_center_shift - freq * rf.center)
                            rf.phase_offset = rf.phase_offset + 2 * np.pi * phase_cycle
                            phase_cycle_vector = _accurate_mod_pp(fi_breaks, fi_coefs, rf.t + rf.delay, shift)
                            phase_cycle_vector = _frac(
                                phase_cycle_vector - f_center * (rf.t - rf.center) * shift - fi_center_shift
                            )
                            rf.signal = rf.signal * np.exp(1j * 2 * np.pi * phase_cycle_vector)
                        else:
                            # Non-constant gradient: the residual phase is stored for the image reconstruction
                            adc_center = 0.5 * adc.dwell * adc.num_samples
                            f_center = float(f_pp(adc.delay + adc_center))
                            freq = shift * f_center
                            adc.freq_offset = adc.freq_offset + freq
                            fi_center_shift = _accurate_mod_pp(fi_breaks, fi_coefs, adc.delay + adc_center, shift)
                            # The -0.5 and +0.5 avoid unnecessary jumps for values that are very close to 0
                            phase_cycle = _frac(-0.5 + _frac(0.5 + fi_center_shift - freq * adc_center))
                            adc.phase_offset = adc.phase_offset + 2 * np.pi * phase_cycle
                            adc_t = adc.dwell * (np.arange(adc.num_samples) + 0.5)
                            phase_cycle_vector = _accurate_mod_pp(fi_breaks, fi_coefs, adc_t + adc.delay, shift)
                            phase_cycle_vector = _frac(
                                (-0.5 + _frac(0.5 - f_center * (adc_t - adc_center))) * shift
                                + fi_center_shift
                                + phase_cycle_vector
                            )
                            if adc.phase_modulation is None:
                                adc.phase_modulation = 2 * np.pi * phase_cycle_vector
                            else:
                                adc.phase_modulation = adc.phase_modulation + 2 * np.pi * phase_cycle_vector

                # 3 - update the phase cycle of the current block by the current gradient
                phase_cycle_this_block = _frac(
                    phase_cycle_this_block + _accurate_mod_pp(fi_breaks, fi_coefs, tt_extended[-1], shift)
                )

            # Restore the gradients rotated backwards for 'NOROT'
            if grads_backup is not None:
                grads = grads_backup

            # 4 - update the phase stored for the next block
            self._prior_phase_cycle = _frac(self._prior_phase_cycle + phase_cycle_this_block)

        # Rotation
        if self.rotation is not None and not self._labels['NOROT']:
            if self._use_rotation_extension:
                if rot_ext_quaternion is None:
                    rot_ext_quaternion = self._rotation_quaternion
                else:
                    # TODO: check left or right rotation
                    rot_ext_quaternion = _quaternion_multiply(rot_ext_quaternion, self._rotation_quaternion)
            else:
                grads = rotate_3d(*[g for g in grads if g is not None], rotation=self.rotation, system=self._system)

        # Rotation extension support
        if rot_ext_quaternion is not None:
            other.append(make_rotation(quaternion=rot_ext_quaternion))

        return [e for e in [rf, adc, *grads, *other] if e is not None]

    def apply_to_seq(
        self,
        seq: 'Sequence',
        same_seq: bool = False,
        block_range: list[int] | tuple[int, int] | None = None,
    ) -> 'Sequence':
        """
        Apply the transformation to a range of blocks of a sequence.

        The 'NOPOS', 'NOROT' and 'NOSCL' label states are reset before the first block is processed.

        Parameters
        ----------
        seq : Sequence
            Sequence to be transformed.
        same_seq : bool, default=False
            If True, the transformed blocks are appended to `seq` itself. Otherwise, a new sequence is created with
            the same system limits and definitions as `seq`.
        block_range : list[int] or tuple[int, int], default=(1, inf)
            First and last (inclusive) block index of the range of blocks to be transformed. The upper limit can be
            `numpy.inf` to process all blocks up to the end of the sequence.

        Returns
        -------
        seq2 : Sequence
            Sequence containing the transformed blocks.
        """
        from pypulseq.Sequence.sequence import Sequence

        if block_range is None:
            block_range = [1, np.inf]
        block_range = list(block_range)
        if len(block_range) != 2:
            raise ValueError('block_range must have 2 elements.')
        if not np.isfinite(block_range[1]):
            block_range[1] = len(seq.block_durations)

        if same_seq:
            seq2 = seq
        else:
            seq2 = Sequence(seq.system)
            seq2.definitions = copy(seq.definitions)  # copy definitions from the source sequence

        self._labels = {'NOPOS': 0, 'NOROT': 0, 'NOSCL': 0}

        for block_index in range(int(block_range[0]), int(block_range[1]) + 1):
            block = seq.get_block(block_index)
            block2 = self.apply_to_block(block)
            seq2.add_block(*block2)

        return seq2


def _extract_time(event: SimpleNamespace) -> tuple[float, float]:
    """Find the first and the last time point of an RF or ADC event in the block."""
    if event.type == 'adc':
        t_s = event.delay + event.dwell * 0.5
        t_e = event.delay + event.dwell * (event.num_samples - 0.5)
    else:
        t_s = event.delay + event.t[0]
        t_e = event.delay + event.t[-1]
    return t_s, t_e


def _is_grad_const(t: np.ndarray, amp: np.ndarray, t_start: float, t_end: float) -> bool:
    """Check whether the gradient with time points `t` and amplitudes `amp` is constant in [t_start, t_end]."""
    index_s = np.flatnonzero(t <= t_start)
    index_s = index_s[-1] if index_s.size > 0 else 0
    index_e = np.flatnonzero(t >= t_end)
    index_e = index_e[0] if index_e.size > 0 else len(t) - 1
    return bool(np.all(np.abs(amp[index_s : index_e + 1] - amp[index_s]) <= 1e-10))


def _generate_breaks_coefs(
    g: SimpleNamespace,
    tt: np.ndarray,
    waveform: np.ndarray,
    grad_raster_time: float,
    t_start: float | None,
    t_end: float | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Generate the breaks and the coefficients of the piecewise linear polynomial of a gradient.

    Returns the breaks, the coefficients (one row [slope, offset] per interval) and the time points and amplitudes of
    the gradient extended to the interval spanned by the RF and/or ADC events.
    """
    tt = np.asarray(tt, dtype=float).ravel()
    waveform = np.asarray(waveform, dtype=float).ravel()
    if g.type == 'grad' and abs(g.tt[0] - grad_raster_time / 2) < eps:
        # Arbitrary gradient (as opposed to an extended trapezoid): add the first and last gradient amplitudes
        tt = np.concatenate(([tt[0] - grad_raster_time / 2], tt, [tt[-1] + grad_raster_time / 2]))
        waveform = np.concatenate(([g.first], waveform, [g.last]))
    tt_extended = tt
    waveform_extended = waveform

    # Initial breaks and coefficients
    b = tt_extended
    with np.errstate(divide='ignore', invalid='ignore'):
        slope = np.diff(waveform) / np.diff(tt)
    slope[~np.isfinite(slope)] = 0
    c = np.stack((slope, waveform[:-1]), axis=1)

    # Modify the breaks and coefficients if the RF or ADC events start (end) before (after) the first (last) time
    # point of the gradient. Adding a 0 to the waveform instead would create a non-zero slope towards a non-zero
    # g.first or g.last, i.e. a gradient that does not exist, so a [0, 0] row is added to the coefficients instead.
    if t_start is not None and t_start < tt[0]:
        b = np.concatenate(([t_start], b))
        c = np.concatenate(([[0, 0]], c))
        tt_extended = np.concatenate(([t_start], tt_extended))
        waveform_extended = np.concatenate(([0], waveform_extended))
    if t_end is not None and t_end > tt[-1]:
        b = np.concatenate((b, [t_end]))
        c = np.concatenate((c, [[0, 0]]))
        tt_extended = np.concatenate((tt_extended, [t_end]))
        waveform_extended = np.concatenate((waveform_extended, [0]))

    return b, c, tt_extended, waveform_extended


def _frac(x: float | np.ndarray) -> float | np.ndarray:
    """Return the fractional part of `x`, in [0, 1)."""
    return x - np.floor(x)


def _accurate_mod_pp(breaks: np.ndarray, coefs: np.ndarray, t: float | np.ndarray, shift: float) -> float | np.ndarray:
    """
    Accurately calculate the phase cycle of a gradient at the time point(s) `t`.

    Takes the breaks and coefficients of the piecewise polynomial of the integrated gradient (one row per interval,
    highest power first), calculates the area under each interval of the gradient up to `t`, multiplies it by `shift`
    and returns the result modulo 1. The time points `t` must be sorted in ascending order.
    """
    scalar_input = np.ndim(t) == 0
    t = np.atleast_1d(np.asarray(t, dtype=float))
    out = np.zeros(t.shape)
    areas = []
    i_breaks = 0
    for c, t0 in enumerate(t):
        index = np.flatnonzero(breaks <= t0)
        index = index[-1] + 1 if index.size > 0 else 0  # number of breaks <= t0

        while index > i_breaks + 1:
            i_breaks += 1
            dt = breaks[i_breaks] - breaks[i_breaks - 1]
            ab = coefs[i_breaks - 1, 0] * shift * dt**2
            cd = coefs[i_breaks - 1, 1] * shift * dt
            areas.append(_frac(_frac(ab) + _frac(cd)))

        if t0 == breaks[i_breaks]:
            area = _frac(sum(areas))
        else:
            dt = t0 - breaks[i_breaks]
            ab_n = coefs[i_breaks, 0] * shift * dt**2
            cd_n = coefs[i_breaks, 1] * shift * dt
            area = _frac(_frac(sum(areas)) + _frac(ab_n) + _frac(cd_n))
        out[c] = area

    return out[0] if scalar_input else out


def _rotate_grads(grads: list[SimpleNamespace | None], rotation: np.ndarray, system: Opts) -> list:
    """Rotate the gradients [gx, gy, gz] and return them as [gx, gy, gz] again."""
    rotated = rotate_3d(*[g for g in grads if g is not None], rotation=rotation, system=system)
    out = [None, None, None]
    for g in rotated:
        out['xyz'.index(g.channel)] = g
    return out


def _quaternion_multiply(q1: np.ndarray, q2: np.ndarray) -> np.ndarray:
    """Hamilton product of two quaternions [w, x, y, z]."""
    q1 = np.asarray(q1, dtype=float)
    q2 = np.asarray(q2, dtype=float)
    vec = q1[0] * q2[1:] + q2[0] * q1[1:] + np.cross(q1[1:], q2[1:])
    scalar = q1[0] * q2[0] - np.dot(q1[1:], q2[1:])
    return np.concatenate(([scalar], vec))
