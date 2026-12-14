# %% [markdown]
# # A spectral-spatial pulse for hyperpolarized 13C
#
# In a hyperpolarized [1-13C]pyruvate experiment, each metabolite is imaged with its own pulse: a
# spectral-spatial pulse excites one metabolite in a slice and leaves the others, whose magnetization
# does not recover, untouched. `mr1.seq.rf.spsp` designs it from frequency bands with a flip angle each,
# as the toolbox of Kerr and Larson, and `mr1.seq.rf.profile` shows how it acts on every frequency and
# position.

# %%
import math

import matplotlib.pyplot as plt
import torch

import mr1.seq as pp
from mr1.seq.rf import Band

# %% [markdown]
# Lactate at 30°, 395 Hz above pyruvate at 3 T; pyruvate, its hydrate, alanine and bicarbonate not at
# all. Frequencies are relative to the RF frequency, the carrier of the lactate image; the ripples are
# the largest deviations of the flip angle.

# %%
system = pp.Opts(max_grad=32, grad_unit='mT/m', max_slew=120, slew_unit='T/m/s', gamma=10.7084e6, b0=3)
metabolites = {'pyruvate': 0.0, 'alanine': 185.0, 'hydrate': 260.0, 'lactate': 395.0, 'bicarbonate': -320.0}
flip_angles = {'lactate': 30.0}
bands = [
    Band(f - 20, f + 20, math.radians(flip_angles.get(name, 0.0)), math.radians(1.5 if name in flip_angles else 0.3))
    for name, f in metabolites.items()
]
thickness = 20e-3
pulse = pp.rf.spsp(bands, thickness, system=system)
print(
    f'{len(pulse.taps)} sub-pulses at {pulse.sampling_frequency:.1f} Hz, {float(pulse.rf.duration) * 1e3:.2f} ms, '
    f'peak RF {float(pulse.rf.signal.abs().max()):.1f} Hz'
)

# %% [markdown]
# The exact flip angle at every frequency and position, as the PDG model simulates the pulse. The
# response repeats with the sampling frequency; within one period, only lactate is excited, in the slice.

# %%
z = torch.linspace(-2 * thickness, 2 * thickness, 101, dtype=torch.float64)
f = torch.linspace(-600, 600, 241, dtype=torch.float64)
position = torch.stack((z, 0 * z, 0 * z), -1)[:, None]
flip_angle = torch.rad2deg(pp.rf.profile(pulse.rf, pulse.gradient, position=position, offset=f).flip_angle)
for name, frequency in metabolites.items():
    column = int((f - frequency).abs().argmin())
    print(f'{name:12s} {float(flip_angle[len(z) // 2, column]):5.2f}°')

fig, (ax_wave, ax_map) = plt.subplots(1, 2, figsize=(11, 3.8))
time = (torch.arange(len(pulse.rf.signal)) + 0.5) * float(pulse.rf.dwell) * 1e3
ax_wave.plot(time, pulse.rf.signal.abs(), label='|RF| [Hz]')
grad_time = (torch.arange(len(pulse.gradient.waveform)) + 0.5) * float(pulse.gradient.dwell) * 1e3
ax_wave.plot(grad_time, pulse.gradient.waveform / pulse.gradient.waveform.abs().max() * 100, label='gradient [%]')
ax_wave.set(xlabel='time [ms]', title='pulse and slice gradient')
ax_wave.legend()
image = ax_map.pcolormesh(f.numpy(), z.numpy() * 1e3, flip_angle.numpy(), shading='auto')
ax_map.set(xlabel='frequency [Hz]', ylabel='z [mm]', title='flip angle [°]')
fig.colorbar(image, ax=ax_map)
fig.tight_layout()
plt.show()
