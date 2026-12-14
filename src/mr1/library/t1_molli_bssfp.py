# Follows mrseq (https://github.com/PTB-MR/mrseq), Apache-2.0, modified.
"""Cardiac-triggered MOLLI 5(3)3 with bSSFP readouts for T1 mapping.

Two inversions, 5 and 3 single-shot images after them, and 3 cardiac cycles of recovery in between.
"""

import math

import mr1.seq as pp
from mr1.library.parts.preparations import inversion_prep
from mr1.library.parts.pulses import slice_selective_pulse
from mr1.library.parts.readouts import multi_echo_readout, noise_scan
from mr1.library.parts.sampling import cartesian_phase_encoding
from mr1.library.parts.system import SYSTEM
from mr1.library.parts.timing import Time, cardiac_trigger, echo_time, fill_delay, wait
from mr1.seq.events import to_float
from mr1.seq.system import round_to_raster


def t1_molli_bssfp(
    system: pp.Opts = SYSTEM,
    te: float | None = None,
    tr: float | None = None,
    inversion_times: tuple[float, float] = (0.1, 0.18),
    fov: float = 128e-3,
    n_readout: int = 128,
    acceleration: int = 2,
    n_fully_sampled_center: int = 12,
    partial_echo: float = 1.0,
    slice_thickness: float = 8e-3,
    bandwidth_per_pixel: float = 1000,
    n_startup_pulses: int = 11,
) -> pp.Sequence:
    """Create a cardiac-triggered MOLLI 5(3)3 with single-shot bSSFP images, for T1 mapping.

    Two inversions: 5 images after the first, one per cardiac cycle, 3 cycles of recovery, and 3 images
    after the second. All images are at the same time after the trigger.

    Parameters
    ----------
    system
        System limits.
    te
        Echo time [s]; None: the shortest.
    tr
        Repetition time [s]; None: the shortest.
    inversion_times
        Inversion times of the first image after each of the two inversions [s].
    fov
        Field of view in the slice plane [m].
    n_readout
        Matrix size along the readout; the readout is oversampled by 2.
    acceleration
        Undersampling factor of the phase encoding outside the center.
    n_fully_sampled_center
        Number of fully sampled phase encoding lines in the k-space center.
    partial_echo
        Fraction of the readout that is acquired, in [0.5, 1]; less than 1 shortens the echo time.
    slice_thickness
        Slice thickness [m].
    bandwidth_per_pixel
        Receiver bandwidth per pixel [Hz].
    n_startup_pulses
        Number of bSSFP pulses with linearly increasing flip angle before each image.

    Returns
    -------
        The sequence, with the ``FOV``, ``TE`` and ``TR`` definitions.
    """
    if not 0.5 <= partial_echo <= 1:
        raise ValueError('The partial echo factor must be in [0.5, 1].')
    oversampling = 2
    # the longest TI and about the inversion pulse, on the block raster
    min_cardiac_trigger_delay = round_to_raster(max(inversion_times) + 0.02, system.block_duration_raster, 'ceil')
    inversion, time_since_inversion = inversion_prep(system, rf_duration=12e-3)
    rf, gz, gzr = slice_selective_pulse(system, math.radians(35), slice_thickness, duration=0.5e-3, time_bw_product=1.5)
    pre_duration = 0.72e-3
    readout = multi_echo_readout(
        system,
        fov=fov,
        n_readout=n_readout,
        bandwidth_per_pixel=bandwidth_per_pixel,
        oversampling=oversampling,
        partial_echo=partial_echo,
        pre_duration=pre_duration,
    )
    lines, center = cartesian_phase_encoding(n_readout, acceleration, n_fully_sampled_center)
    gy_pre_max = pp.make_trapezoid('y', area=1 / fov * n_readout / 2, duration=pre_duration, system=system)

    def repetition(
        line: int,
        labels: tuple[pp.Label, ...] | None,
        phase: float = 0.0,
        ramp: float = 1.0,
        te_delay: Time = 0.0,
        tr_delay: Time = 0.0,
    ) -> pp.Sequence:
        """Excite at `phase` [rad] with `ramp` times the flip angle, read one line, and rewind all moments.

        `labels` None: no ADC. With a TE, the slice rewinder plays before the pre-phasers.
        """
        signal = rf.signal if ramp == 1.0 else rf.signal * ramp
        pulse = rf.replace(signal=signal, phase_offset=phase)
        excitation = pp.Block(rf=pulse, gz=gz)
        gy_pre = pp.scale_grad(gy_pre_max, line / (n_readout / 2))
        if te is None:
            prephase = pp.Sequence([pp.Block(gx=readout.gx_pre, gy=gy_pre, gz=gzr)])
        else:
            prephase = pp.Sequence([pp.Block(gz=gzr)]) + wait(te_delay) + [pp.Block(gx=readout.gx_pre, gy=gy_pre)]
        adc = readout.adc.replace(phase_offset=phase)
        read = pp.Block(gx=readout.gx) if labels is None else pp.Block(gx=readout.gx, adc=adc, labels=labels)
        rewind = pp.Block(gx=readout.gx_post, gy=pp.scale_grad(gy_pre_max, -line / (n_readout / 2)), gz=gzr)
        return pp.Sequence([excitation]) + prephase + [read, rewind] + wait(tr_delay)

    min_te, min_tr = echo_time(repetition(0, ()), readout.n_pre_echo), repetition(0, ()).duration
    te_delay = fill_delay(te, min_te, system, 'TE')
    tr_delay = fill_delay(tr, min_tr + te_delay, system, 'TR')
    current_te, current_tr = min_te + te_delay, min_tr + te_delay + tr_delay
    soft_delay = pp.make_soft_delay(
        'trig_delay', offset=-min_cardiac_trigger_delay, factor=1.0, default_duration=0.8 - min_cardiac_trigger_delay
    )
    # from the start of the startup pulses to the k-space center
    time_to_center = n_startup_pulses * current_tr + current_te + rf.duration / 2 + max(rf.delay, gz.rise_time)

    seq = pp.Sequence(system=system)
    seq += noise_scan(readout.adc, system)
    phase = 0.0
    contrast = 0
    for part, (n_images, ti) in enumerate(zip((5, 3), inversion_times, strict=True)):
        for image in range(n_images):
            if image == 0:
                # TI: from the center of the inversion to the k-space center of the first image
                ti_delay = ti - time_since_inversion - time_to_center
                trigger_delay = round_to_raster(
                    min_cardiac_trigger_delay - ti_delay - inversion.duration, system.block_duration_raster
                )
                if trigger_delay < 0:
                    raise ValueError('The minimum trigger delay is too short for the inversion times.')
                seq += cardiac_trigger(trigger_delay, soft_delay)
                seq += inversion
                seq.add_block(pp.make_delay(round_to_raster(ti_delay, system.block_duration_raster)))
            else:
                trigger_delay = round_to_raster(
                    min_cardiac_trigger_delay - time_to_center, system.block_duration_raster
                )
                seq += cardiac_trigger(trigger_delay, soft_delay)
            for index in range(-n_startup_pulses, 0):  # flip angle ramp, without ADC
                phase = math.pi - phase  # alternating for bSSFP
                ramp = (n_startup_pulses + index + 1) / n_startup_pulses
                seq += repetition(lines[0], None, phase, ramp, te_delay, tr_delay)
            for line in lines:
                phase = math.pi - phase
                labels = (
                    pp.make_label('LIN', int(line - lines.min())),
                    pp.make_label('IMA', line in center),
                    pp.make_label('ECO', contrast),
                )
                seq += repetition(line, labels, phase, 1.0, te_delay, tr_delay)
            contrast += 1
        if part == 0:
            seq += cardiac_trigger(min_cardiac_trigger_delay, soft_delay) * 3  # recovery

    seq.definitions.update(
        FOV=[fov, fov, slice_thickness],
        ReconMatrix=(n_readout, n_readout, 1),
        SliceThickness=slice_thickness,
        TE=to_float(min_te + te_delay),
        TR=to_float(min_tr + te_delay + tr_delay),
        TI=list(inversion_times),
        ReadoutOversamplingFactor=oversampling,
    )
    return seq
