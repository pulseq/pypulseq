"""Longitudinal exchange and anisotropic diffusion through the signal model."""

import math
from typing import Any

import pytest
import torch

from mr1 import PDGSignalModel
from mr1.pdg import Pruning
from mr1.seq import Opts, Sequence, make_adc, make_block_pulse, make_delay, make_trapezoid


def sequence() -> Sequence:
    seq = Sequence(definitions={'FOV': [0.02] * 3})
    for angle in (90, 30):
        seq.add_block(make_block_pulse(math.radians(angle), duration=0.001, use='excitation'))
        seq.add_block(*(make_trapezoid(axis, area=200.0, duration=0.002) for axis in ('x', 'y')))
        seq.add_block(make_delay(0.02))
        seq.add_block(make_adc(2, dwell=0.0001))
    return seq


def signal(m0: torch.Tensor, t1: torch.Tensor, **options: Any) -> torch.Tensor:
    adc = options.pop('adc', None)
    model = PDGSignalModel(sequence(), pruning=Pruning.none(), voxel_shape='point', **options)
    return model(m0, t1, m0.new_tensor(0.09), adc=adc)[0].flatten()


@pytest.mark.parametrize(
    'device',
    ['cpu', pytest.param('cuda', marks=pytest.mark.cuda)],
)
def test_isotropic_limit_and_oblique_diffusion(device: str) -> None:
    m0 = torch.ones(1, 1, 1, dtype=torch.float64, device=device)
    d = m0.new_tensor(1e-8)
    iso = torch.eye(3, dtype=m0.dtype, device=device) * d
    reference = signal(m0, m0, adc=d)
    torch.testing.assert_close(signal(m0, m0, diffusion_tensor=iso), reference)
    # Equal x and y gradient waveforms: an xy cross term has the same effect
    # as adding that coefficient to isotropic diffusivity for this sequence.
    cross = d.clone().mul(0.35).requires_grad_()
    xy = m0.new_tensor([[0, 0, 0], [0, 0, 1], [0, 1, 0]])
    actual = signal(m0, m0, diffusion_tensor=iso + cross * xy)
    expected = signal(m0, m0, adc=d + cross)
    torch.testing.assert_close(actual, expected)
    a = torch.autograd.grad(actual.real.sum(), cross)[0]
    b = torch.autograd.grad(expected.real.sum(), cross)[0]
    torch.testing.assert_close(a, b)
    assert a.abs() > 1


@pytest.mark.parametrize(
    'device',
    ['cpu', pytest.param('cuda', marks=pytest.mark.cuda)],
)
def test_exchange_signal_and_derivative(device: str) -> None:
    m0 = torch.tensor([0.65, 0.35], dtype=torch.float64, device=device).reshape(2, 1, 1, 1)
    t1 = m0.new_tensor([0.4, 1.8]).reshape_as(m0)
    torch.testing.assert_close(signal(m0, t1, exchange_rate=0.0), signal(m0, t1))
    rate = m0.new_tensor(7.0, requires_grad=True)

    def loss(k: torch.Tensor) -> torch.Tensor:
        return signal(m0, t1, exchange_rate=k).real.sum()

    grad = torch.autograd.grad(loss(rate), rate)[0]
    fd = (loss(rate.detach() + 0.001) - loss(rate.detach() - 0.001)) / 0.002
    torch.testing.assert_close(grad, fd, rtol=1e-4, atol=1e-10)
    assert abs(grad) > 1e-10
    with pytest.raises(ValueError, match='nonnegative'):
        loss(-rate)


def test_selective_saturation_and_exchange_recovery() -> None:
    # Pool 0 receives a 90 degree pulse, pool 1 a 180 degree pulse. With equal
    # T1 and negligible residual transverse signal, common and difference modes
    # recover at R1 and R1+k01+k10 respectively.
    system = Opts(rf_dead_time=0, rf_ringdown_time=0, adc_dead_time=0)
    seq = Sequence(definitions={'FOV': [0.02] * 3})
    duration, wait = 100e-6, 0.1
    seq.add_block(make_block_pulse(math.pi / 2, duration=duration, use='excitation', system=system))
    seq.add_block(make_delay(wait))
    seq.add_block(make_block_pulse(math.pi / 2, duration=duration, use='excitation', system=system))
    seq.add_block(make_adc(1, dwell=1e-5, system=system))
    m0 = torch.tensor([0.6, 0.4], dtype=torch.float64).reshape(2, 1, 1, 1)
    t1 = m0.new_tensor(1.0)
    t2 = m0.new_tensor(0.001)
    k01 = 4.0
    model = PDGSignalModel(seq, pruning=Pruning.none(), pulses='instantaneous', exchange_rate=k01)
    y = model(m0, t1, t2, relative_b1=m0.new_tensor([1.0, 2.0]).reshape_as(m0))[0].abs().item()
    interval = wait + duration
    # The second pulse reads only pool 0. The mean immediately after the first
    # pulse is -0.4, and pool 0 lies 0.4 above the mean.
    z0 = 1 - 1.4 * math.exp(-interval) + 0.4 * math.exp(-(1 + k01 + k01 * 0.6 / 0.4) * interval)
    expected = 0.6 * z0 * math.exp(-(duration / 2 + 5e-6) / 0.001)
    assert y == pytest.approx(abs(expected), abs=2e-6)


def test_combined_pool_diffusion_maps() -> None:
    m0 = torch.tensor([0.6, 0.4], dtype=torch.float64).reshape(2, 1, 1, 1)
    t1 = m0.new_tensor([0.4, 1.8]).reshape_as(m0)
    d = m0.new_tensor([1e-8, 2e-8]).reshape_as(m0)
    tensor = d[..., None, None] * torch.eye(3, dtype=m0.dtype)
    torch.testing.assert_close(
        signal(m0, t1, adc=d, exchange_rate=4.0), signal(m0, t1, diffusion_tensor=tensor, exchange_rate=4.0)
    )
    with pytest.raises(ValueError, match='semidefinite'):
        signal(m0, t1, diffusion_tensor=-tensor)


@pytest.mark.parametrize('device', ['cpu', pytest.param('cuda', marks=pytest.mark.cuda)])
def test_volume_diffusion_validation(device: str) -> None:
    tensor = torch.eye(3, device=device).expand(1, 256, 256, 3, 3).clone() * 1e-9
    tensor[..., 0, 1] = 1e-17  # roundoff relative to the local tensor scale
    model = PDGSignalModel(sequence(), diffusion_tensor=tensor)
    maps = {'m0': tensor.new_ones(1)}
    model._physics_maps(maps)
    tensor[0, -1, -1, 2, 2] = -1e-9
    with pytest.raises(ValueError, match='semidefinite'):
        model._physics_maps(maps)
    tensor[0, -1, -1, 1, 2] = 1e-11
    with pytest.raises(ValueError, match='symmetric'):
        model._physics_maps(maps)


@pytest.mark.parametrize('name', ['b0', 't2dash'])
def test_exchange_deferred_readout_fields(name: str) -> None:
    m0 = torch.ones(2, 1, 1, 1)
    rates = m0.new_tensor(3.0)
    model = PDGSignalModel(sequence(), exchange_rate=rates)
    field = m0.new_tensor([1.0, 2.0]).reshape_as(m0)
    with pytest.raises(ValueError, match=f'shared {name}'):
        model.build_plan(m0, m0, m0, **{name: field})
    model.exchange_rate = torch.zeros_like(rates)
    model.build_plan(m0, m0, m0, **{name: field})


def test_mixed_precision_tensor_mask() -> None:
    m0 = torch.tensor([[[1e-3, 1.0]]], dtype=torch.float32)
    t1 = torch.tensor(1.0, dtype=torch.float64)
    adc = torch.tensor(1e-9)
    expected = signal(m0, t1, adc=adc, m0_threshold=1e-3)
    actual = signal(m0, t1, diffusion_tensor=torch.eye(3) * adc, m0_threshold=1e-3)
    torch.testing.assert_close(actual, expected)


@pytest.mark.parametrize('device', ['cpu', pytest.param('cuda', marks=pytest.mark.cuda)])
@pytest.mark.parametrize('dtype,destination', [(torch.float32, 1e-42), (torch.float32, 1e-30), (torch.float64, 1e-300)])
def test_near_empty_exchange_destination(device: str, dtype: torch.dtype, destination: float) -> None:
    m0 = torch.tensor([0.65, destination], dtype=dtype, device=device).reshape(2, 1, 1, 1).requires_grad_()
    model = PDGSignalModel(sequence(), exchange_rate=7.0, m0_threshold=None)
    with pytest.raises(ValueError, match='Reverse exchange rate'):
        model(m0, torch.ones_like(m0), torch.ones_like(m0))


def test_stimulated_echo_exchange_diffusion_gradient() -> None:
    """Three pulses store and recover dephased longitudinal states from two pools."""
    seq = sequence()
    seq.add_block(make_block_pulse(math.pi / 3, duration=0.001, use='excitation'))
    seq.add_block(make_trapezoid('x', area=-200, duration=0.002), make_trapezoid('y', area=-200, duration=0.002))
    seq.add_block(make_adc(2, dwell=0.0001))
    density = torch.tensor([0.6, 0.4], dtype=torch.float64).reshape(2, 1, 1, 1)
    t1 = density.new_tensor([0.5, 1.5]).reshape_as(density)
    d = density.new_tensor([1e-8, 7e-8]).reshape_as(density)
    eye = torch.eye(3, dtype=d.dtype)

    def loss(rate: torch.Tensor, scale: torch.Tensor) -> torch.Tensor:
        model = PDGSignalModel(
            seq,
            pruning=Pruning.none(),
            voxel_shape='point',
            exchange_rate=rate,
            diffusion_tensor=(scale * d)[..., None, None] * eye,
        )
        return model(density, t1, t1 * 0.2)[0].abs().sum()

    rate = density.new_tensor(4.0, requires_grad=True)
    scale = density.new_tensor(1.0, requires_grad=True)
    dk, ds = torch.autograd.grad(loss(rate, scale), (rate, scale))
    step = 1e-4
    with torch.no_grad():
        torch.testing.assert_close(
            dk, (loss(rate + step, scale) - loss(rate - step, scale)) / (2 * step), rtol=1e-5, atol=1e-10
        )
        torch.testing.assert_close(
            ds, (loss(rate, scale + step) - loss(rate, scale - step)) / (2 * step), rtol=1e-5, atol=1e-10
        )

    model = PDGSignalModel(seq, pruning=Pruning.none(), voxel_shape='point', exchange_rate=4.0, rebuild='never')
    model.build_plan(density, t1, t1 * 0.2, adc=d)

    def scalar_loss(x: torch.Tensor) -> torch.Tensor:
        return model(density, t1, t1 * 0.2, adc=x * d)[0].abs().sum()

    for value in (0.0, 1.0):
        x = density.new_tensor(value)
        tangent = torch.func.jvp(scalar_loss, (x,), (torch.ones_like(x),))[1]
        reverse = torch.autograd.grad(scalar_loss(x.requires_grad_()), x)[0]
        with torch.no_grad():
            difference = (scalar_loss(x + 1e-5) - scalar_loss(x)) / 1e-5
        torch.testing.assert_close(tangent, reverse)
        torch.testing.assert_close(tangent, difference, rtol=1e-6, atol=1e-10)
