"""Small CPU-only two-pool bolus example; no reconstruction or SNR calibration.

Run from the checkout with ``python examples/hyperpolarized_compartment.py``
after installing mr1. All amplitudes and receiver settings below are explicitly
synthetic. This is a compartment input example, not spatial blood flow.
"""

import math

import torch
from mr2.data import SpatialDimension

import mr1
from mr1.seq import ADC, RF, Block, Label, Sequence


def main():
    # Short sequence because inflow currently disables signal-based pruning.
    # Ultrashort pulses use the instantaneous approximation here.
    blocks = []
    flip, pulse_duration, tr = math.radians(15), 1e-5, 0.5
    for frame in range(6):
        rf = RF(
            signal=torch.tensor([flip / (2 * math.pi * pulse_duration)]),
            dwell=torch.tensor(pulse_duration),
            center=torch.tensor(pulse_duration / 2),
        )
        blocks += [
            Block.from_events(rf),
            Block.from_events(ADC(num_samples=1, dwell=torch.tensor(1e-4)), Label('LIN', frame)),
            Block.from_events(min_duration=tr - pulse_duration - 1e-4),
        ]
    fov = SpatialDimension(0.01, 0.01, 0.01)
    seq = Sequence(blocks, definitions={'FOV': [fov.x, fov.y, fov.z]})
    # Input density is q * arterial polarized magnetization density, in
    # arbitrary magnetization units / m³ / s. Endpoints are zero outside bolus.
    q = 0.2  # synthetic flow/compartment-volume [1/s], also used for washout
    arterial = torch.tensor([0.0, 1.0, 0.5, 0.0], dtype=torch.float64)
    rates = torch.stack((q * arterial, torch.zeros_like(arterial)), 1)[:, :, None, None, None]
    inflow = mr1.LongitudinalInput(torch.tensor([0.0, 0.5, 1.5, 2.5], dtype=torch.float64), rates)
    phantom = mr1.SimPhantom.from_pools(
        {'pyruvate': mr1.Pool(t1=30.0, t2=0.5), 'lactate': mr1.Pool(t1=25.0, t2=0.5, chemical_shift=392.0)},
        fov=fov,
        exchange={('pyruvate', 'lactate'): 0.05, ('pyruvate', 'pyruvate'): q, ('lactate', 'lactate'): q},
        inflow=inflow,
        magnetization_units='density',
    )
    clean = mr1.simulate(seq, phantom, pulses='instantaneous').data
    gain = 1e6  # synthetic ADC units / integrated magnetization unit
    receiver = mr1.ReceiverNoise(power_spectral_density=1e-8, bandwidth=1e4)
    observed = receiver(gain * clean, generator=torch.Generator().manual_seed(2026))
    print('Synthetic ADC samples; input time origin is the first RF center.')
    print(f'Complex receiver RMS: {receiver.rms.item():.4g} ADC units (fixed independently of signal)')
    for frame, (ideal, noisy) in enumerate(zip((gain * clean).flatten(), observed.flatten(), strict=True)):
        print(f'{frame * tr:.2f} s: clean={ideal.item():.5g}, observed={noisy.item():.5g}')


if __name__ == '__main__':
    main()
