"""Tests for RF pulse design and the exact pulse profile, `mr1.seq.rf`."""

import math
from typing import Any

import pytest
import torch

from mr1.seq import RF, Block, Opts, Sequence, make_adc, make_arbitrary_grad, make_sinc_pulse, make_trapezoid
from mr1.seq.rf import Band, profile, slice_select, slr, small_tip, spsp
from mr1.seq.rf.shinnar_le_roux import ab_to_rotation, firls, rotation_to_ab
from mr1.seq.rf.small_tip_design import small_tip_matrix
from mr1.seq.rf.spectral import alias_bands, spectral_correction, spectral_filter
from mr1.seq.rf.spectral_spatial import verse
from tests import bloch

SYSTEM = Opts(max_grad=math.inf, max_slew=math.inf, rf_dead_time=0, rf_ringdown_time=0, adc_dead_time=0)
"""No gradient limits, no dead times."""

OFFSET = torch.linspace(-4000, 4000, 401, dtype=torch.float64)
PASSBAND = OFFSET.abs() <= 500
STOPBAND = OFFSET.abs() >= 900


def sinc(flip_angle: float, **kwargs: Any) -> RF:
    """Make a 2 ms sinc pulse with a time-bandwidth product of 4."""
    rf = make_sinc_pulse(flip_angle, duration=2e-3, time_bw_product=4, **kwargs)
    assert isinstance(rf, RF)
    return rf


def passband_pulse(flip_angle: float, **kwargs: Any) -> RF:
    """Design a passband of `flip_angle` [rad] up to 500 Hz, stopband from 900 Hz, transition band free."""
    weight = (PASSBAND | STOPBAND).double()
    return small_tip(flip_angle * PASSBAND, OFFSET, 2.56e-3, weight=weight, dwell=1e-5, **kwargs)


def test_small_tip_design_holds_for_small_flip_angles() -> None:
    """At 5°, the exact profile matches the small-tip model and the target; the RF of a real, even target is real."""
    flip_angle = math.radians(5)
    rf = passband_pulse(flip_angle)
    result = profile(rf, offset=OFFSET)
    linear = small_tip_matrix(OFFSET, len(rf.signal), rf.dwell) @ (2 * math.pi * rf.dwell * rf.signal)
    assert float((result.rotation - linear).abs().max()) < 1e-3 * flip_angle
    assert float((result.flip_angle[PASSBAND] - flip_angle).abs().max()) < 0.15 * flip_angle
    assert float(result.flip_angle[STOPBAND].max()) < 0.1 * flip_angle
    assert float(result.phase[PASSBAND].abs().max()) < 0.05
    assert float(rf.signal.imag.abs().max()) < 1e-9 * float(rf.signal.abs().max())
    assert float(rf.center) == pytest.approx(1.28e-3)


def test_phase_and_frequency_offsets_rotate_and_shift_the_profile() -> None:
    """The RF phase offset rotates the profile axis; the frequency offset moves the passband to it."""
    flip_angle = math.radians(5)
    rf = passband_pulse(flip_angle, phase_offset=1.0, freq_offset=1500.0)
    result = profile(rf, offset=OFFSET + 1500.0)
    assert float((result.flip_angle[PASSBAND] - flip_angle).abs().max()) < 0.15 * flip_angle
    assert float((result.phase[PASSBAND] - 1.0).abs().max()) < 0.05


def test_profile_matches_isochromat_rotations() -> None:
    """Against a direct rotation of isochromats through the RF cells, with B1 and RF offsets."""
    rf = sinc(math.radians(70), phase_offset=0.3, freq_offset=200.0)
    offset = torch.linspace(-3000, 3000, 41, dtype=torch.float64)
    b1 = 0.9 * complex(math.cos(0.2), math.sin(0.2))
    result = profile(rf, offset=offset, b1=b1)

    dt = rf.dwell
    time = (torch.arange(len(rf.signal), dtype=torch.float64) + 0.5) * dt
    carrier = torch.exp(1j * (rf.phase_offset + 2 * math.pi * rf.freq_offset * time))
    # The mirror image of Pulseq's sense: right-handed rotations, spins precessing as exp(-2πi f t).
    rotation = (2 * math.pi * dt * b1 * rf.signal * carrier).conj()
    m = torch.zeros(len(offset), 3, dtype=torch.float64)
    m[:, 2] = 1
    for cell in rotation:
        omega = torch.stack((cell.real.expand_as(offset), cell.imag.expand_as(offset), -2 * math.pi * offset * dt), -1)
        m = bloch._rotate(m, omega)
    # Undo the precession from the center to the end, and mirror back to Pulseq's sense.
    duration = len(rf.signal) * dt
    mxy = (torch.complex(m[:, 0], m[:, 1]) * torch.exp(2j * math.pi * offset * (duration - rf.center))).conj()
    torch.testing.assert_close(result.mxy, mxy, rtol=0, atol=1e-10)
    torch.testing.assert_close(result.mz, m[:, 2], rtol=0, atol=1e-10)


@pytest.mark.parametrize('channel', ['x', 'y', 'z'])
def test_gradient_profile_is_the_offset_profile(channel: str) -> None:
    """A constant gradient during the pulse acts as the off-resonance G·r; the ramps around it do not count."""
    rf = sinc(math.radians(30), system=SYSTEM)
    gradient = make_trapezoid(channel, amplitude=1e5, flat_time=2e-3, rise_time=2e-4, system=SYSTEM)
    rf.delay = gradient.rise_time
    coordinate = torch.linspace(-0.02, 0.02, 21, dtype=torch.float64)
    position = torch.zeros(len(coordinate), 3, dtype=torch.float64)
    position[:, 'zyx'.index(channel)] = coordinate
    spatial = profile(rf, gradient, position=position, offset=50.0)
    spectral = profile(rf, offset=1e5 * coordinate + 50.0)
    torch.testing.assert_close(spatial.a, spectral.a)
    torch.testing.assert_close(spatial.b, spectral.b)


def test_profile_broadcasts_and_reports_refocusing() -> None:
    """Offsets and B1 broadcast; a 180° pulse on resonance refocuses with β² = -1 along x."""
    rf = sinc(math.pi)
    result = profile(rf, offset=torch.tensor([0.0, 100.0])[:, None], b1=torch.tensor([1.0, 0.5, 0.0]))
    assert result.a.shape == (2, 3)
    torch.testing.assert_close(result.refocusing[0, 0], torch.tensor(-1 + 0j, dtype=torch.complex128))
    torch.testing.assert_close(result.flip_angle[0], torch.tensor([math.pi, math.pi / 2, 0.0], dtype=torch.float64))


def test_design_gradients() -> None:
    """The design is differentiable with respect to target, offsets, weights and regularization."""
    offset = torch.tensor([-300.0, -100.0, 0.0, 150.0, 400.0], dtype=torch.float64, requires_grad=True)
    target = torch.tensor([0.0, 0.05, 0.1, 0.05, 0.0], dtype=torch.float64, requires_grad=True)
    weight = torch.tensor([1.0, 0.5, 2.0, 1.0, 1.0], dtype=torch.float64, requires_grad=True)
    regularization = torch.tensor(1e-3, dtype=torch.float64, requires_grad=True)

    def samples(target: torch.Tensor, offset: torch.Tensor, weight: torch.Tensor, reg: torch.Tensor) -> torch.Tensor:
        rf = small_tip(target, offset, 4e-4, weight=weight, regularization=reg, dwell=1e-4)
        return torch.view_as_real(rf.signal)

    assert torch.autograd.gradcheck(samples, (target, offset, weight, regularization))


def test_regularization_does_not_depend_on_sampling() -> None:
    """The same regularization gives about the same pulse on a denser offset grid and a finer raster."""
    coarse = passband_pulse(math.radians(5))
    offset = torch.linspace(-4000, 4000, 1601, dtype=torch.float64)
    passband, stopband = offset.abs() <= 500, offset.abs() >= 900
    fine = small_tip(math.radians(5) * passband, offset, 2.56e-3, weight=(passband | stopband).double(), dwell=5e-6)
    coarse_profile, fine_profile = profile(coarse, offset=OFFSET), profile(fine, offset=OFFSET)
    assert float((coarse_profile.rotation - fine_profile.rotation).abs().max()) < 0.02 * math.radians(5)


def test_ppm_offsets_and_dead_time() -> None:
    """Ppm offsets shift the passband and rotate the profile; the delay defaults to the RF dead time."""
    system = Opts(rf_dead_time=1e-4, b0=3.0)
    flip_angle = math.radians(5)
    rf = passband_pulse(flip_angle, freq_ppm=10.0, phase_ppm=0.5 / (1e-6 * system.larmor_frequency), system=system)
    assert float(rf.delay) == pytest.approx(1e-4)
    result = profile(rf, offset=OFFSET + 1e-5 * system.larmor_frequency, larmor_frequency=system.larmor_frequency)
    assert float((result.flip_angle[PASSBAND] - flip_angle).abs().max()) < 0.15 * flip_angle
    assert float((result.phase[PASSBAND] - 0.5).abs().max()) < 0.05


def test_asymmetric_center() -> None:
    """With the center at the end, the profile phase is referenced there: no rephasing after the pulse."""
    flip_angle = math.radians(5)
    rf = passband_pulse(flip_angle, center=2.56e-3)
    result = profile(rf, offset=OFFSET)
    assert float(rf.center) == pytest.approx(2.56e-3)
    linear = small_tip_matrix(OFFSET, len(rf.signal), rf.dwell, center=2.56e-3)
    linear = linear @ (2 * math.pi * rf.dwell * rf.signal)
    # The error of the approximation (of third order in θ) is larger for a pulse that ends at its peak.
    assert float((result.rotation - linear).abs().max()) < 0.03 * flip_angle
    assert float((result.rotation[PASSBAND] - flip_angle).abs().mean()) < 0.3 * flip_angle


def test_profile_apply_and_rotation_gradient() -> None:
    """`apply` from equilibrium is (mxy, mz); `rotation` has finite gradients where nothing is excited."""
    result = profile(sinc(math.radians(60)), offset=torch.linspace(-5000, 5000, 11, dtype=torch.float64))
    mxy, mz = result.apply(torch.zeros_like(result.mxy), torch.ones_like(result.mz))
    torch.testing.assert_close(mxy, result.mxy)
    torch.testing.assert_close(mz, result.mz)
    b = torch.zeros((), dtype=torch.complex128, requires_grad=True)
    a = torch.ones((), dtype=torch.complex128)
    (grad,) = torch.autograd.grad(type(result)(a, b).rotation.real, b)
    assert bool(torch.isfinite(torch.view_as_real(grad)).all())


def test_slr_transforms_invert_each_other() -> None:
    """The inverse SLR transform recovers the rotations, and the polynomials give the exact profile."""
    rotation = torch.polar(torch.rand(64, dtype=torch.float64), 6 * torch.rand(64, dtype=torch.float64))
    a, b = rotation_to_ab(rotation)
    torch.testing.assert_close(ab_to_rotation(a, b), rotation)
    # On a fine raster, the hard-pulse model of SLR is the simulated pulse: compare Mz, independent of the reference.
    rf = slr(math.radians(120), 1e-3, time_bw_product=6, filter_type='min', dwell=1e-6)
    offset = torch.linspace(-15000, 15000, 61, dtype=torch.float64)
    a, b = rotation_to_ab(2 * math.pi * rf.dwell * rf.signal)
    z = torch.exp(2j * math.pi * offset[:, None] * rf.dwell * torch.arange(len(a) + 1, dtype=torch.float64))
    mz = (z[:, :-1] @ a).abs() ** 2 - (z[:, 1:] @ b).abs() ** 2
    torch.testing.assert_close(profile(rf, offset=offset).mz, mz, rtol=0, atol=1e-4)


def test_firls_matches_scipy() -> None:
    signal = pytest.importorskip('scipy.signal')
    for n in (31, 61):
        expected = signal.firls(n, [0, 0.2, 0.3, 1.0], [1, 1, 0, 0], weight=[1, 10])
        taps = firls(n, [(0.0, 0.1), (0.15, 0.5)], [1.0, 0.0], [1.0, 10.0])
        torch.testing.assert_close(taps, torch.as_tensor(expected), rtol=0, atol=1e-10)


OFFSET_SLR = torch.linspace(-12000, 12000, 961, dtype=torch.float64)


@pytest.mark.parametrize('filter_type', ['ls', 'ms', 'min', 'max'])
@pytest.mark.parametrize(
    ('use', 'flip_angle'), [('excitation', 90), ('excitation', 30), ('refocusing', 180), ('inversion', 180)]
)
def test_slr_profiles(use: str, flip_angle: float, filter_type: str) -> None:
    """The exact profile of SLR pulses: flip angle in the passband, nothing in the stopband."""
    duration, time_bw_product = 2e-3, 8
    rf = slr(
        math.radians(flip_angle),
        duration,
        time_bw_product=time_bw_product,
        use=use,
        filter_type=filter_type,
        dwell=1e-5,
    )
    edge = time_bw_product / duration / 2
    passband, stopband = OFFSET_SLR.abs() < 0.7 * edge, OFFSET_SLR.abs() > 1.4 * edge
    result = profile(rf, offset=OFFSET_SLR)
    sinc = filter_type == 'ms'  # a windowed sinc meets no ripple specification
    if use == 'refocusing':  # the spin-echo coefficient; its phase is linear only for linear-phase pulses
        assert float((result.refocusing[passband].abs() - 1).abs().max()) < (0.07 if sinc else 0.015)
        if filter_type in ('ls', 'ms'):
            assert float((result.refocusing[passband] + 1).abs().max()) < (0.11 if sinc else 0.015)
        assert float(result.refocusing[stopband].abs().max()) < 0.01
    elif use == 'inversion':
        assert float(result.mz[passband].max()) < (-0.85 if sinc else -0.98)
        assert float(result.mz[stopband].min()) > 0.99
    else:
        assert float((result.flip_angle[passband] / math.radians(flip_angle) - 1).abs().max()) < 0.045
        assert float(result.flip_angle[stopband].max()) < math.radians(2.5)
    assert rf.use == use
    lower, upper = {'min': (0.75, 1.0), 'max': (0.0, 0.25)}.get(filter_type, (0.5, 0.5))
    assert lower * duration <= float(rf.center) <= upper * duration  # minimum phase ends at its peak
    if filter_type in ('ls', 'ms'):  # real, and symmetric about the center (up to the large-tip transform)
        peak = float(rf.signal.abs().max())
        assert float(rf.signal.imag.abs().max()) < 1e-12 * peak
        assert float((rf.signal - rf.signal.flip(0)).abs().max()) < 0.01 * peak


@pytest.mark.parametrize('filter_type', ['ls', 'min'])
def test_slice_select_refocuses_to_the_pulse_center(filter_type: str) -> None:
    """After the rephaser, the isochromat simulation of the slice is the center-referenced profile."""
    rf = slr(math.radians(60), 2e-3, time_bw_product=6, filter_type=filter_type, system=SYSTEM)
    pulse = slice_select(rf, 5e-3, time_bw_product=6, channel='y', system=SYSTEM)
    assert pulse.gradient.channel == pulse.rephaser.channel == 'y'
    assert float(rf.delay) == 0 < float(pulse.rf.delay)  # the input is not changed
    rf_delayed, gradient, rephaser = pulse
    seq = Sequence(
        [Block.from_events(rf_delayed, gradient), Block.from_events(rephaser), Block(adc=make_adc(1, dwell=2e-6))]
    )
    y = torch.linspace(-8e-3, 8e-3, 33, dtype=torch.float64)
    position = torch.stack((0 * y, y, 0 * y), -1)
    zeros = torch.zeros_like(y)
    signal = bloch.simulate(seq, position, zeros, zeros + 1, math.inf, math.inf)[0]
    reference = (signal * -1j).conj()  # receiver phase π/2; the simulation is the conjugate of Pulseq's sense
    result = profile(rf_delayed, gradient, position=position)
    torch.testing.assert_close(result.mxy, reference, rtol=0, atol=1e-6)
    inside = y.abs() < 1.5e-3
    assert float((result.flip_angle[inside] - math.radians(60)).abs().max()) < math.radians(3)
    assert float(result.phase[inside].abs().max()) < 0.15  # minimum phase: about linear, around the isodelay


def test_slr_flip_angle_gradient() -> None:
    """The SLR pulse is differentiable with respect to its flip angle."""

    def samples(flip_angle: torch.Tensor) -> torch.Tensor:
        return torch.view_as_real(slr(flip_angle, 4e-4, time_bw_product=4, dwell=2e-5).signal)

    assert torch.autograd.gradcheck(samples, (torch.tensor(1.2, dtype=torch.float64, requires_grad=True),))


def test_slr_minimum_phase_with_frequency_offset() -> None:
    """The isodelay, and so the center, does not depend on the frequency offset of the pulse."""
    on_resonance = slr(math.radians(90), 2e-3, time_bw_product=6, filter_type='min', system=SYSTEM)
    shifted = slr(math.radians(90), 2e-3, time_bw_product=6, filter_type='min', freq_offset=3000.0, system=SYSTEM)
    assert float(shifted.center) == pytest.approx(float(on_resonance.center), abs=1e-9)
    result = profile(shifted, offset=OFFSET_SLR + 3000)
    inside = OFFSET_SLR.abs() < 1000
    assert float((result.flip_angle[inside] - math.pi / 2).abs().max()) < 0.03
    assert float(result.phase[inside].abs().max()) < 0.15


GAMMA_13C = 10.7084e6
"""Gyromagnetic ratio of 13C [Hz/T]."""

SYSTEM_13C = Opts(max_grad=32, grad_unit='mT/m', max_slew=120, slew_unit='T/m/s', rf_dead_time=0, gamma=GAMMA_13C)


def test_verse_is_the_identity_for_a_constant_gradient() -> None:
    signal = torch.polar(torch.rand(40, dtype=torch.float64), torch.rand(40, dtype=torch.float64))
    torch.testing.assert_close(verse(signal, torch.full((40,), 3.0, dtype=torch.float64)), signal)


def test_verse_keeps_the_small_tip_slice_profile() -> None:
    """A sinc VERSE-d onto a trapezoid with ramps has the slice profile of the sinc on a constant gradient."""
    n, dwell = 400, 4e-6
    rf = make_sinc_pulse(math.radians(10), duration=n * dwell, time_bw_product=4, dwell=dwell, system=SYSTEM)
    assert isinstance(rf, RF)
    time = (torch.arange(n, dtype=torch.float64) + 0.5) * dwell
    shape = torch.clamp(torch.minimum(time, n * dwell - time) / (0.3 * n * dwell), max=1.0) + 0.05
    constant = torch.full((n,), float(shape.mean()) * 2e5, dtype=torch.float64)
    ramped = shape * 2e5
    z = torch.linspace(-0.01, 0.01, 81, dtype=torch.float64)
    position = torch.stack((z, 0 * z, 0 * z), -1)

    def slice_profile(signal: torch.Tensor, gradient: torch.Tensor) -> torch.Tensor:
        grad = make_arbitrary_grad('z', gradient, first=gradient[0], last=gradient[-1], dwell=dwell, system=SYSTEM)
        return profile(rf.replace(signal=signal), grad, position=position).rotation

    reference = slice_profile(rf.signal, constant)
    versed = slice_profile(verse(rf.signal, ramped), ramped)
    assert float((versed - reference).abs().max()) < 0.02 * math.radians(10)


def test_alias_bands() -> None:
    """Bands fold into one period, split at its edge, and merge if they agree."""
    bands = [Band(-16, 16, 1.0, 0.01), Band(150, 350, 0.0, 0.004), Band(-350, -150, 0.0, 0.002)]
    folded = alias_bands(bands, 652.3)
    assert folded is not None
    edges = [(round(b.low, 4), round(b.high, 4)) for b in folded]
    assert edges == [(-0.5, -0.23), (-0.0245, 0.0245), (0.23, 0.5)]
    assert folded[0].ripple == folded[2].ripple == 0.002  # the parts beyond ±fs/2 merged into the other stop band
    assert alias_bands([Band(-16, 16, 1.0, 0.01), Band(600, 700, 0.0, 0.01)], 652.3) is None  # stop over pass
    assert alias_bands([Band(0, 700, 1.0, 0.01)], 652.3) is None  # wider than the period
    assert alias_bands([Band(100, 300, 1.0, 0.01), Band(-300, -100, 0.0, 0.01)], 600.0) is None  # meet at ±fs/2


@pytest.mark.parametrize('filter_type', ['min', 'max', 'linear'])
def test_spectral_filter_meets_asymmetric_bands(filter_type: str) -> None:
    """Asymmetric bands give complex taps; the fewest taps that meet the bands, one fewer does not."""
    bands = [
        Band(-0.03, 0.03, 0.1, 0.01),
        Band(0.12, 0.2, 0.0, 0.01),
        Band(0.3, 0.36, 1.0, 0.04),
        Band(-0.4, -0.2, 0.0, 0.002),  # a small ripple: its squared magnitude is tiny for the LP
    ]
    taps = spectral_filter(bands, filter_type=filter_type)  # type: ignore[arg-type]
    for band in bands:
        f = torch.linspace(band.low, band.high, 101, dtype=torch.float64)
        response = (torch.exp(-2j * math.pi * f[:, None] * torch.arange(len(taps))) @ taps).abs()
        assert float((response - band.amplitude).abs().max()) <= band.ripple * (1 + 1e-6)
    assert float(taps.imag.abs().max()) > 1e-3
    with pytest.raises(ValueError, match='No filter'):
        spectral_filter(bands, len(taps) - 1, filter_type=filter_type)  # type: ignore[arg-type]
    if filter_type != 'linear':  # minimum phase: the energy first; maximum phase: last
        energy = taps.abs() ** 2
        early = float(energy[: len(taps) // 2].sum() / energy.sum())
        assert early > 0.5 if filter_type == 'min' else early < 0.5


def test_spectral_correction() -> None:
    """Without offsets, the taps themselves (nearly, regularized); with offsets, the same response in the bands."""
    taps = spectral_filter([Band(-0.05, 0.05, 1.0, 0.02), Band(0.15, 0.5, 0.0, 0.01), Band(-0.5, -0.15, 0.0, 0.01)])
    bands = [Band(-0.05, 0.05, 1.0, 0.02), Band(0.15, 0.4, 0.0, 0.01), Band(-0.4, -0.15, 0.0, 0.01)]
    exact = spectral_correction(taps, torch.tensor([0.0]), bands, regularization=0.0)
    torch.testing.assert_close(exact[0], taps)
    corrected = spectral_correction(taps, torch.tensor([0.0, 0.2, -0.3]), bands)
    torch.testing.assert_close(corrected[0], taps, atol=1e-4, rtol=0)
    f = torch.linspace(-0.4, 0.4, 161, dtype=torch.float64)
    inside = (f.abs() <= 0.05) | (f.abs() >= 0.15)
    k = torch.arange(len(taps), dtype=torch.float64)
    reference = torch.exp(-2j * math.pi * f[:, None] * k) @ taps
    shifted = torch.exp(-2j * math.pi * f[:, None] * (k + 0.2)) @ corrected[1]
    assert float((shifted - reference)[inside].abs().max()) < 0.02


def _excitation(pulse: Any, z: torch.Tensor, f: torch.Tensor) -> torch.Tensor:
    """Flip angle [°] of a spectral-spatial pulse at positions z [m] and frequencies f [Hz], `(z, f)`."""
    position = torch.stack((z, 0 * z, 0 * z), -1)[:, None]
    return torch.rad2deg(profile(pulse.rf, pulse.gradient, position=position, offset=f).flip_angle)


@pytest.mark.parametrize('trajectory', ['flyback', 'echo-planar'])
def test_spsp_profile(trajectory: str) -> None:
    """The exact profile: the flip angle in the slice and the band, nothing in the stop bands or outside the slice."""
    thickness, flip_angle = 20e-3, 20.0
    bands = [
        Band(-20, 20, math.radians(flip_angle), math.radians(0.6)),
        Band(150, 400, 0, math.radians(0.2)),
        Band(-400, -150, 0, math.radians(0.2)),
    ]
    pulse = spsp(bands, thickness, trajectory=trajectory, dwell=4e-6, system=SYSTEM_13C)  # type: ignore[arg-type]
    z = torch.linspace(-2 * thickness, 2 * thickness, 81, dtype=torch.float64)
    f = torch.linspace(-400, 400, 161, dtype=torch.float64)
    excitation = _excitation(pulse, z, f)
    inside, outside = z.abs() <= 0.2 * thickness, z.abs() >= 0.8 * thickness
    passband, stopband = f.abs() <= 20, f.abs() >= 150
    assert float((excitation[inside][:, passband] - flip_angle).abs().max()) < 1.5
    assert float(excitation[inside][:, stopband].max()) < 0.3
    assert float(excitation[outside].max()) < 0.5
    assert len(pulse.taps) * (2 if trajectory == 'echo-planar' else 1) > 4
    assert pulse.gradient.channel == 'z' and float(pulse.gradient.delay) == float(pulse.rf.delay)


def test_spsp_rewinder_refocuses_the_slice() -> None:
    """After the rewinder, the isochromat simulation of the band has a flat phase across the slice."""
    thickness = 20e-3
    bands = [Band(380, 420, math.radians(30), math.radians(1.5)), Band(-100, 200, 0, math.radians(0.6))]
    pulse = spsp(bands, thickness, dwell=4e-6, system=SYSTEM_13C)
    seq = Sequence([Block.from_events(pulse.rf, pulse.gradient), Block(adc=make_adc(1, dwell=4e-6))])
    z = torch.linspace(-0.25 * thickness, 0.25 * thickness, 21, dtype=torch.float64)
    position = torch.stack((z, 0 * z, 0 * z), -1)
    signal = bloch.simulate(
        seq, position, torch.full_like(z, 400.0), torch.ones_like(z), math.inf, math.inf, step=4e-6
    )[0]
    phase = torch.angle(signal / signal[len(z) // 2])
    assert float(phase.abs().max()) < 0.1
    assert float(signal.abs().min()) > 0.45  # sin 30° = 0.5
    assert pulse.rewinder_area == pytest.approx(-0.5 * pulse.lobe_area, rel=0.05)


def test_spsp_with_given_taps_as_the_toolbox() -> None:
    """The original 13C pulse from its taps (toolbox γ 1070.5 Hz/G, designed for 40° and 5 cm): peak and lobes."""
    taps = [
        0.014634475 - 0.001049106j, 0.052743646 - 0.001608231j, 0.114416235 - 0.001252824j,
        0.176658863 - 0.000360229j, 0.206728009 + 0.000787512j, 0.186992877 + 0.001625677j,
        0.128925138 + 0.001431755j, 0.063680387 + 0.000546723j, 0.018876836 + 0.000000641j,
    ]  # fmt: skip
    scale = GAMMA_13C / 1070.5e4
    flip_angle = math.radians(40) * scale
    bands = [Band(-16, 16, flip_angle, 0.02), Band(-350, -150, 0, 0.002), Band(150, 350, 0, 0.002)]
    pulse = spsp(
        bands,
        50e-3 / scale,
        time_bw_product=3.5,
        taps=torch.tensor(taps).conj(),  # the toolbox's RF is the conjugate of Pulseq's
        sampling_frequency=1 / 1533e-6,
        verse_fraction=0.9,
        slice_ripples=(0.0732153, 0.0070714),
        dwell=1e-6,
        max_slew=66 * GAMMA_13C,
        system=SYSTEM_13C,
    )
    assert len(pulse.rf.signal) == 13166  # 9 lobes of 901 samples, 8 flybacks of 632, one more after averaging
    assert float(pulse.rf.signal.abs().max()) == pytest.approx(100.35, rel=1e-4)  # the regularized correction
    assert float(pulse.gradient.waveform.max()) == pytest.approx(90844.67, rel=1e-6)  # 8.4835 mT/m
    assert pulse.rewinder_area / pulse.lobe_area == pytest.approx(-0.5007, abs=2e-4)
    assert pulse.sampling_frequency == pytest.approx(652.3157, rel=1e-6)
    with pytest.raises(ValueError, match='sampling frequency they were designed for'):
        spsp(bands, 50e-3 / scale, taps=taps, system=SYSTEM_13C)


def test_linear_phase_filter_with_a_band_across_the_edge() -> None:
    """An even number of taps meets a pass band across ±1/2 (the edge is moved into a gap)."""
    bands = alias_bands([Band(450, 550, 1.0, 0.02), Band(-250, 250, 0.0, 0.02)], 1000.0)
    assert bands is not None
    taps = spectral_filter(bands, 10, filter_type='linear')
    torch.testing.assert_close(taps.flip(0).conj(), taps)
    for band in bands:
        f = torch.linspace(band.low, band.high, 51, dtype=torch.float64)
        response = (torch.exp(-2j * math.pi * f[:, None] * torch.arange(10)) @ taps).abs()
        assert float((response - band.amplitude).abs().max()) <= band.ripple * (1 + 1e-6)


def test_slr_center_of_minimum_and_maximum_phase_180_pulses() -> None:
    """180° pulses refocus at the isodelay of b², inside the pulse; maximum phase mirrors minimum phase."""
    centers = []
    for filter_type in ('min', 'max'):
        rf = slr(math.pi, 2e-3, use='refocusing', filter_type=filter_type, dwell=1e-5)
        assert 0 < float(rf.center) < 2e-3
        centers.append(float(rf.center))
    assert sum(centers) == pytest.approx(2e-3, abs=1e-5)


def test_spsp_water_excitation_on_a_proton_system() -> None:
    """A thick echo-planar water pulse at 3 T: bounded RF, the flip angle, fat untouched, refocused by the rewinder."""
    system = Opts(max_grad=40, grad_unit='mT/m', max_slew=150, slew_unit='T/m/s', rf_dead_time=0)
    thickness = 40e-3
    bands = [Band(-100, 100, math.radians(30), math.radians(1.5)), Band(-540, -340, 0, math.radians(0.5))]
    pulse = spsp(bands, thickness, trajectory='echo-planar', system=system)
    assert float(pulse.rf.signal.abs().max()) < 1000
    z = torch.linspace(-2 * thickness, 2 * thickness, 41, dtype=torch.float64)
    f = torch.linspace(-540, 100, 33, dtype=torch.float64)
    excitation = _excitation(pulse, z, f)
    inside, outside = z.abs() <= 0.2 * thickness, z.abs() >= 0.8 * thickness
    assert float((excitation[inside][:, f >= -100] - 30).abs().max()) < 2.5
    assert float(excitation[inside][:, f <= -340].max()) < 0.75
    assert float(excitation[outside].max()) < 0.5
    seq = Sequence(
        [Block.from_events(pulse.rf, pulse.gradient), Block(adc=make_adc(1, dwell=1e-5))]
    )  # with the rewinder
    z = torch.linspace(-0.25 * thickness, 0.25 * thickness, 11, dtype=torch.float64)
    signal = bloch.simulate(
        seq, torch.stack((z, 0 * z, 0 * z), -1), torch.full_like(z, 50.0), torch.ones_like(z), math.inf, math.inf
    )[0]
    assert float(torch.angle(signal / signal[len(z) // 2]).abs().max()) < 0.1
