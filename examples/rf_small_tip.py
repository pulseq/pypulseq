# %% [markdown]
# # Designing a small-tip slice-selective pulse
#
# In the small-tip approximation, the excitation profile of a pulse is linear in its
# samples, so a pulse for any target profile is a least-squares fit:
# `mr1.seq.rf.small_tip`. `mr1.seq.rf.profile` then simulates the
# exact rotation of the shaped pulse, with its gradient, as the PDG model does, to
# check the design and see where the approximation stops holding.

# %%
import math

import matplotlib.pyplot as plt
import torch

import mr1.seq as pp
from mr1.seq import Block, make_trapezoid

# %% [markdown]
# A 5 mm slice under a constant slice-select gradient: the off-resonance at position
# z is G·z. The fit asks for a 10° passband and no excitation outside a transition
# band, which it leaves free (weight zero). The default regularization keeps the
# RF amplitude bounded.

# %%
duration, dwell, amplitude = 5.12e-3, 1e-5, 2e5  # [s], [s], [Hz/m]
z = torch.linspace(-0.02, 0.02, 801, dtype=torch.float64)
passband, stopband = z.abs() <= 2.5e-3, z.abs() >= 4.5e-3
flip_angle = math.radians(10)
rf = pp.rf.small_tip(
    flip_angle * passband,
    amplitude * z,
    duration,
    weight=(passband | stopband).double(),
    dwell=dwell,
)

# %% [markdown]
# The gradient plays the pulse on its flat top. `pp.rf.profile` takes the events of
# one block, positions in (z, y, x) order and optionally off-resonance and B1; the
# profile is referenced to the pulse center, so no rephaser is needed here.

# %%
gz = make_trapezoid('z', amplitude=amplitude, flat_time=duration, rise_time=2e-4)
rf.delay = gz.rise_time
position = torch.stack((z, 0 * z, 0 * z), -1)
profile = pp.rf.profile(Block(rf=rf, gz=gz), position=position)
print(
    f'passband {math.degrees(profile.flip_angle[passband].min()):.2f}–'
    f'{math.degrees(profile.flip_angle[passband].max()):.2f}°, '
    f'stopband below {math.degrees(profile.flip_angle[stopband].max()):.2f}°, '
    f'peak RF {float(rf.signal.abs().max()):.0f} Hz'
)

# %% [markdown]
# The same design scaled to larger flip angles: the small-tip approximation degrades,
# and the exact profile shows by how much.

# %%
fig, (ax_rf, ax_profile) = plt.subplots(1, 2, figsize=(10, 3.5))
time = (torch.arange(len(rf.signal)) + 0.5) * dwell * 1e3
ax_rf.plot(time, rf.signal.real, label='real')
ax_rf.plot(time, rf.signal.imag, label='imaginary')
ax_rf.set(xlabel='time [ms]', ylabel='RF [Hz]', title='designed pulse (10°)')
ax_rf.legend()
for scale in (1, 3, 9):
    scaled = pp.rf.profile(Block(rf=rf.replace(signal=scale * rf.signal), gz=gz), position=position)
    ax_profile.plot(z * 1e3, scaled.flip_angle / (scale * flip_angle), label=f'{10 * scale}°')
ax_profile.set(xlabel='z [mm]', ylabel='flip angle / target', title='exact profile')
ax_profile.legend()
fig.tight_layout()
plt.show()
