"""Generate 2D and 3D metabolite-selective 13C spiral sequences at 3 T."""

import math
from dataclasses import dataclass

import numpy as np
import torch

import mr1.seq as pp
from mr1.library.parts.sampling import variable_density_spiral
from mr1.library.parts.system import rasters
from mr1.library.parts.timing import fill_delay, wait
from mr1.seq.events import Gradient, to_float

SYSTEM = pp.Opts(
    max_grad=32,
    grad_unit='mT/m',
    max_slew=120,
    slew_unit='T/m/s',
    rf_dead_time=100e-6,
    rf_ringdown_time=30e-6,
    adc_dead_time=30e-6,
    gamma=10.7084e6,
    b0=3.0,
)

GOLDEN_ANGLE = math.pi * (3 - math.sqrt(5))


@dataclass(frozen=True)
class Metabolite:
    """Carrier offset in Hz, flip angle in degrees and post-acquisition delay in seconds."""

    frequency_offset: float
    flip_angle: float = 40.0
    delay: float = 0.0


PYRUVATE = Metabolite(frequency_offset=0.0)
LACTATE = Metabolite(frequency_offset=380.0, delay=3.8)


def spectral_spatial_excitation(
    system: pp.Opts, flip_angle: float, slice_thickness: float
) -> tuple[pp.RF, pp.ArbitraryGradient]:
    """Design a slice excitation with a ±16 Hz passband around the carrier."""
    flip_angle = math.radians(flip_angle)
    bands = [
        pp.rf.Band(-16.0, 16.0, flip_angle, 0.07 * flip_angle),
        pp.rf.Band(-350.0, -150.0, 0.0, 0.0035 * flip_angle),
        pp.rf.Band(150.0, 350.0, 0.0, 0.0035 * flip_angle),
    ]
    pulse = pp.rf.spsp(
        bands,
        slice_thickness,
        time_bw_product=3.5,
        sampling_frequency=1 / 1533e-6,
        verse_fraction=0.9,
        slice_ripples=(0.07, 0.007),
        max_slew=min(66 * system.gamma, system.max_slew),
        system=system,
    )
    # Reference the trajectory to the peak subpulse to preserve the slice moment.
    rf = pulse.rf
    return rf.replace(center=rf.sample_times[rf.signal.abs().argmax()]), pulse.gradient


def spiral_readout(system: pp.Opts, fov: float, n_readout: int) -> tuple[Gradient, Gradient, pp.ADC]:
    """Build a spiral with a quarter of the central FOV at the outer edge."""
    raster = rasters(system).grad
    spiral = variable_density_spiral(system, 1, [fov, -0.75 * fov], 0.5 * n_readout / fov, limits_fraction=0.99)
    adc = pp.make_adc(len(spiral), dwell=raster, delay=system.adc_dead_time, system=system)
    # Split the vector limits equally between axes so the rewinder can rotate.
    max_grad, max_slew = math.sqrt(0.5) * system.max_grad, math.sqrt(0.5) * system.max_slew

    def with_rewinder(channel: str, waveform: np.ndarray) -> Gradient:
        arm = pp.make_arbitrary_grad(channel, torch.as_tensor(waveform), first=0, delay=adc.delay, system=system)
        last = to_float(arm.last)
        ramp_time = pp.round_to_raster(abs(last) / max_slew, raster, 'ceil')
        ramp = pp.make_extended_trapezoid(channel, amplitudes=[last, 0.0], times=[0.0, ramp_time])
        ramp = ramp.replace(delay=arm.end)
        area = pp.add_gradients([arm, ramp], system=system).area
        rewinder = pp.make_extended_trapezoid_area(
            channel, area=-area, first=0, last=0, max_grad=max_grad, max_slew=max_slew, system=system
        )
        return pp.add_gradients([arm, ramp, rewinder.replace(delay=ramp.end)], system=system)

    return with_rewinder('x', spiral.real), with_rewinder('y', spiral.imag), adc


def spsp_spiral_13c(
    system: pp.Opts = SYSTEM,
    metabolites: tuple[Metabolite, ...] = (PYRUVATE, LACTATE),
    n_repetitions: int = 60,
    tr: float = 0.1,
    fov: float = 120e-3,
    n_readout: int = 32,
    slice_thickness: float = 50e-3,
    n_partitions: int = 1,
    rotation_increment: float = 0.0,
    rf_amplitude_scale: float = 1.0,
    spoiler_cycles: float = 4.0,
) -> pp.Sequence:
    """Acquire one spiral per excitation, labeled by frame (REP), metabolite (SET) and partition (PAR).

    Use one partition for 2D or a stack spanning `slice_thickness` for 3D. Lengths are in meters
    and TR in seconds, excluding the delay after each metabolite. The spiral rotates by
    `rotation_increment` radians per partition, continuing across frames.
    """
    block_raster = rasters(system).block
    largest_flip_angle = max(metabolite.flip_angle for metabolite in metabolites)
    rf, gz = spectral_spatial_excitation(system, largest_flip_angle, slice_thickness)
    gx, gy, adc = spiral_readout(system, fov, n_readout)

    kz = [(partition - n_partitions // 2) / slice_thickness for partition in range(n_partitions)]
    spoiler_areas = [spoiler_cycles / slice_thickness - k for k in kz]

    def trapezoids(areas: list[float], min_duration: float = 0.0) -> list[pp.Block]:
        shortest = pp.make_trapezoid('z', area=max(map(abs, areas)), system=system).duration
        duration = max(to_float(shortest), min_duration)
        return [pp.Block(gz=pp.make_trapezoid('z', area=area, duration=duration, system=system)) for area in areas]

    encode = trapezoids(kz) if n_partitions > 1 else []
    spoil = trapezoids(spoiler_areas, min_duration=2e-3)

    excitation_duration = pp.round_to_raster(torch.maximum(rf.end, gz.end), block_raster, 'ceil')
    read_duration = max(gx.end, gy.end, adc.end)
    encoding_duration = encode[0].duration if encode else 0
    played = to_float(excitation_duration + encoding_duration + read_duration + spoil[0].duration)
    tr_fill = wait(fill_delay(tr, played, system, 'TR'))

    kernels = []
    for metabolite in metabolites:
        scale = metabolite.flip_angle / largest_flip_angle * rf_amplitude_scale
        pulse = rf.replace(signal=rf.signal * scale, freq_offset=metabolite.frequency_offset)
        excite = pp.Block(rf=pulse, gz=gz, min_duration=excitation_duration)
        acquire = pp.Block(gx=gx, gy=gy, adc=adc.replace(freq_offset=metabolite.frequency_offset))
        kernels.append((excite, acquire, pp.round_to_raster(metabolite.delay, block_raster)))

    seq = pp.Sequence(system=system)
    for repetition in range(n_repetitions):
        for index, (excite, acquire, delay) in enumerate(kernels):
            for partition in range(n_partitions):
                labels = (
                    pp.make_label('REP', repetition),
                    pp.make_label('SET', index),
                    pp.make_label('PAR', partition),
                )
                angle = rotation_increment * (repetition * n_partitions + partition)
                rotation = pp.make_rotation(phi=angle) if rotation_increment else None
                seq.append(excite.replace(labels=labels))
                if encode:
                    seq.append(encode[partition])
                seq += [acquire.replace(rotation=rotation), spoil[partition], *tr_fill]
            seq += wait(delay)

    first = seq[:3]
    echo_time = first.adc_times().samples[0] - first.rf_times().excitation[0]
    seq.definitions.update(
        FOV=[fov, fov, slice_thickness],
        ReconMatrix=[n_readout, n_readout, n_partitions],
        SliceThickness=slice_thickness,
        TE=round(to_float(echo_time), 9),
        TR=tr,
    )
    return seq


if __name__ == '__main__':
    for name, sequence in (
        ('spsp_spiral_13c', spsp_spiral_13c()),
        ('spsp_stack_of_spirals_13c', spsp_spiral_13c(n_partitions=8, rotation_increment=GOLDEN_ANGLE)),
    ):
        print(name, sequence, f'{to_float(sequence.duration):.4f} s')
        sequence.write(f'{name}.seq')
