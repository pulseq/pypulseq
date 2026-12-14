"""Volume integration, affine compartment input and independent receiver noise."""

import dataclasses
import math

import numpy as np
import pytest
import torch
from mr2.data import SpatialDimension
from scipy.integrate import solve_ivp

import mr1
from mr1.model import make_voxels
from mr1.pdg import EventSequence, Pruning, Tissue, Voxels, build_plan, execute, lower
from mr1.pdg.execute import relaxation
from mr1.seq import ADC, RF, Block, Label, Sequence


def maps(shape: tuple[int, ...] = (1, 1, 1), **kwargs: torch.Tensor) -> dict[str, torch.Tensor]:
    result = {
        'm0': torch.zeros(shape, dtype=torch.float64),
        'initial': torch.ones(shape, dtype=torch.float64),
        't1': torch.tensor(math.inf, dtype=torch.float64),
        't2': torch.tensor(math.inf, dtype=torch.float64),
    }
    return result | kwargs


def train(angles: list[float], duration: float = 1.0) -> EventSequence:
    n = len(angles)
    return EventSequence(
        angle=torch.tensor(angles, dtype=torch.float64),
        phase=torch.zeros(n, dtype=torch.float64),
        event_time=torch.full((n,), duration, dtype=torch.float64),
        gradm=torch.zeros(n, 3, dtype=torch.float64),
        adc=torch.ones(n, dtype=torch.bool),
        adc_phase=torch.zeros(n, dtype=torch.float64),
        event_counts=(1,) * n,
    )


def signal(events: EventSequence, voxels: Voxels) -> torch.Tensor:
    plan = build_plan(events, [Tissue(math.inf, math.inf)], pruning=Pruning.none())
    return execute(plan, events, voxels, pulses='instantaneous')


@pytest.mark.parametrize('shape', [(1, 2, 2), (2, 4, 4), (4, 8, 8)])
@pytest.mark.parametrize('samples', [1, 5])
def test_density_integral_is_grid_and_quadrature_invariant(shape: tuple[int, ...], samples: int) -> None:
    fov = SpatialDimension(0.01, 0.02, 0.03)
    voxels = make_voxels(maps(shape), fov, slice_samples=samples, magnetization_units='density')
    measured = signal(train([math.pi / 2]), voxels).abs().item()
    assert measured == pytest.approx(math.prod(fov.zyx), rel=1e-12)
    thicker = make_voxels(maps(shape), SpatialDimension(0.02, 0.02, 0.03), magnetization_units='density')
    assert signal(train([math.pi / 2]), thicker).abs().item() == pytest.approx(2 * measured, rel=1e-12)


def test_nonuniform_volumes_and_gradients() -> None:
    initial = torch.tensor([[[2.0, 3.0]]], requires_grad=True, dtype=torch.float64)
    equilibrium = torch.tensor([[[0.5, 0.8]]], requires_grad=True, dtype=torch.float64)
    volumes = torch.tensor([[[1e-8, 4e-8]]], requires_grad=True, dtype=torch.float64)
    values = maps(initial.shape, initial=initial, m0=equilibrium, t1=torch.tensor(2.0))
    voxels = make_voxels(
        values, SpatialDimension(0.01, 0.01, 0.01), magnetization_units='density', voxel_volume=volumes
    )
    # First 90° pulse spends the initial Mz; the second reads thermal recovery.
    result = signal(train([math.pi / 2, math.pi / 2]), voxels).abs().flatten()
    expected = torch.stack(((initial * volumes).sum(), (equilibrium * volumes).sum() * (1 - math.exp(-0.5))))
    torch.testing.assert_close(result, expected)
    actual_grad = torch.autograd.grad(result.sum(), (initial, equilibrium, volumes), retain_graph=True)
    expected_grad = torch.autograd.grad(expected.sum(), (initial, equilibrium, volumes))
    for actual, reference in zip(actual_grad, expected_grad, strict=True):
        torch.testing.assert_close(actual, reference)


def test_density_weights_do_not_affect_threshold_or_spin_state() -> None:
    values = maps((1, 1, 2), initial=torch.tensor([[[0.0, 1.0]]]))
    legacy = make_voxels(values, SpatialDimension(1e-4, 1e-4, 1e-4))
    density = make_voxels(values, SpatialDimension(1e-4, 1e-4, 1e-4), magnetization_units='density')
    assert len(density) == len(legacy) == 1
    torch.testing.assert_close(density.initial, legacy.initial)
    torch.testing.assert_close(density.equilibrium, legacy.equilibrium)
    torch.testing.assert_close(signal(train([0.3, 0.4]), density), signal(train([0.3, 0.4]), legacy) * 5e-13)


def test_constant_input_washout_and_rf_history() -> None:
    source = mr1.LongitudinalInput(torch.tensor([0.0]), torch.tensor([2.0], dtype=torch.float64))
    voxels = make_voxels(
        maps((1, 1, 1, 1), initial=torch.zeros(1, 1, 1, 1), exchange=torch.tensor([[0.5]])),
        SpatialDimension(1.0, 1.0, 1.0),
        inflow=source,
    )
    assert len(voxels) == 1  # initially empty, fed by the source
    events = train([math.pi / 2] * 4)
    measured = signal(events, voxels).abs().flatten()
    # Each pulse spends all Mz. Spins entering afterwards supply the next pulse;
    # transverse states survive and must be included in the observed signal.
    r = math.exp(-0.5)
    z = 4 * (1 - r)
    # Independent Cartesian Bloch recurrence, including coherent old transverse spins.
    my, mz, expected = 0.0, 0.0, []
    for _ in range(4):
        my, mz = -mz, my
        my *= r
        mz = mz * r + z
        expected.append(abs(my))
    torch.testing.assert_close(measured, torch.tensor(expected, dtype=torch.float64))


def test_piecewise_linear_input_matches_independent_kinetics() -> None:
    times = torch.tensor([0.0, 0.3, 0.9, 1.4, 2.0], dtype=torch.float64)
    rates = torch.tensor([[0.2, 0.0], [1.0, 0.0], [0.4, 0.1], [0.0, 0.2], [0.0, 0.0]], dtype=torch.float64)
    source = mr1.LongitudinalInput(times, rates)
    # Forward conversion + washout + T1; diagonal is the explicit total loss in A.
    generator = torch.tensor([[[-0.7, 0.0], [0.3, -0.5]]], dtype=torch.float64)
    duration = torch.tensor([0.4, 0.8, 1.0, 0.1], dtype=torch.float64)
    added = source.integrate(generator, duration)
    start = 0.0
    for dt, contribution in zip(duration[:-1], added, strict=True):
        end = start + float(dt)
        numerical = solve_ivp(
            lambda t, m: generator[0].numpy() @ m + np.array([np.interp(t, times, rates[:, p]) for p in range(2)]),
            (start, end),
            np.zeros(2),
            rtol=1e-11,
            atol=1e-12,
            max_step=0.005,
        ).y[:, -1]
        np.testing.assert_allclose(contribution, numerical, atol=2e-10)
        start = end


def test_mass_balance_and_input_gradients() -> None:
    values = torch.tensor([[1.0, 0.0], [0.0, 0.0]], dtype=torch.float64, requires_grad=True)
    source = mr1.LongitudinalInput(torch.tensor([0.0, 2.0]), values)
    generator = torch.tensor([[[-0.3, 0.1], [0.3, -0.1]]], dtype=torch.float64, requires_grad=True)
    duration = torch.tensor([2.0, 0.1], dtype=torch.float64, requires_grad=True)
    result = source.integrate(generator, duration)
    assert result.sum().item() == pytest.approx(1.0)  # triangle area; internal transfer conserves total
    assert torch.autograd.gradcheck(
        lambda v, a, d: mr1.LongitudinalInput(source.times, v).integrate(a, d), (values, generator, duration)
    )


def test_zero_input_preserves_source_free_exchange() -> None:
    voxels = make_voxels(
        maps((2, 1, 1, 1), exchange=torch.tensor([[0.2, 0.1], [0.3, 0.4]])), SpatialDimension(1.0, 1.0, 1.0)
    )
    empty = dataclasses.replace(voxels, inflow=mr1.LongitudinalInput(torch.tensor([0.0]), torch.zeros(1, 2)))
    torch.testing.assert_close(signal(train([0.2, 0.3, 0.4]), voxels), signal(train([0.2, 0.3, 0.4]), empty))


def test_no_exchange_input_and_equilibrium_are_separate() -> None:
    voxels = make_voxels(
        maps(t1=torch.tensor(2.0), m0=torch.tensor(0.7)),
        SpatialDimension(1.0, 1.0, 1.0),
        inflow=mr1.LongitudinalInput(torch.tensor([0.0]), torch.tensor([0.3])),
    )
    result = relaxation(voxels, torch.tensor([1.0, 0.1])).regrowth[1, 0]
    assert result.item() == pytest.approx((0.7 + 0.3 / 0.5) * (1 - math.exp(-0.5)) / 2)


def test_input_gradients_through_rf_history_and_readout() -> None:
    events = train([0.3, 0.7, 0.2], 0.8)
    plan = build_plan(events, [Tissue(4.0, math.inf)], pruning=Pruning.none())

    def acquired(values: torch.Tensor, times: torch.Tensor, loss: torch.Tensor) -> torch.Tensor:
        voxels = make_voxels(
            maps((1, 1, 1, 1), exchange=loss.reshape(1, 1), t1=torch.tensor(4.0)),
            SpatialDimension(1.0, 1.0, 1.0),
            inflow=mr1.LongitudinalInput(times, values),
        )
        return torch.view_as_real(execute(plan, events, voxels, pulses='instantaneous'))

    values = torch.tensor([0.2, 1.0, 0.1], dtype=torch.float64, requires_grad=True)
    times = torch.tensor([-0.1, 0.5, 2.5], dtype=torch.float64, requires_grad=True)
    loss = torch.tensor(0.2, dtype=torch.float64, requires_grad=True)
    assert torch.autograd.gradcheck(acquired, (values, times, loss))


def test_receiver_noise_statistics_bandwidth_and_signal_independence() -> None:
    clean = torch.zeros(2, 100_000, dtype=torch.complex128)
    psd = torch.tensor([[0.02], [0.08]], dtype=torch.float64)
    receiver = mr1.ReceiverNoise(psd, 100.0)
    noise = receiver(clean, generator=torch.Generator().manual_seed(7))
    power = psd[:, 0] * 100.0  # total complex power = PSD × bandwidth
    torch.testing.assert_close(noise.abs().square().mean(1), power, rtol=0.02, atol=0)
    torch.testing.assert_close(noise.real.var(1), power / 2, rtol=0.02, atol=0)
    torch.testing.assert_close(noise.imag.var(1), power / 2, rtol=0.02, atol=0)
    normalized = noise / power[:, None].sqrt()
    assert (normalized.mean(1).abs() < 0.01).all()
    assert ((normalized.real * normalized.imag).mean(1).abs() < 0.01).all()
    assert (normalized[0].conj() * normalized[1]).mean().abs() < 0.02
    wider = mr1.ReceiverNoise(psd, 400.0)(clean, generator=torch.Generator().manual_seed(7))
    torch.testing.assert_close(wider, 2 * noise)
    bright = receiver(clean + 100, generator=torch.Generator().manual_seed(7))
    torch.testing.assert_close(bright - 100, noise)


def test_model_and_phantom_route_density_and_input() -> None:
    rf = RF(signal=torch.tensor([100.0]), dwell=1e-4, center=torch.tensor(5e-5))
    seq = Sequence(
        [Block.from_events(rf), Block.from_events(ADC(num_samples=1, dwell=1e-4))],
        definitions={'FOV': [0.01, 0.02, 0.03]},
    )
    phantom = mr1.SimPhantom(**maps(), fov=seq.fov, magnetization_units='density')
    result = mr1.simulate(seq, phantom).data
    reference = mr1.PDGSignalModel(seq)(**phantom.maps())[0]
    torch.testing.assert_close(result, reference * math.prod(seq.fov.zyx))
    source = mr1.LongitudinalInput(torch.tensor([0.0]), torch.tensor([1.0]))
    fed = dataclasses.replace(phantom, initial=torch.zeros_like(phantom.initial), inflow=source)
    seq += [
        Block.from_events(min_duration=0.1),
        Block.from_events(rf),
        Block.from_events(ADC(num_samples=1, dwell=1e-4), Label('LIN', 1)),
    ]
    data = mr1.simulate(seq, fed).data.flatten()
    assert data[0].abs() == 0 and data[1].abs() > 0


def test_phantom_preserves_uniform_grid_and_small_volume_variation() -> None:
    volumes = torch.tensor([[[1e-8, 4e-8]]], dtype=torch.float64, requires_grad=True)
    phantom = mr1.SimPhantom(
        **maps((1, 1, 2)),
        fov=SpatialDimension(0.01, 0.01, 0.01),
        magnetization_units='density',
        voxel_volume=volumes,
    )
    assert phantom.matrix.zyx == (1, 1, 2)
    torch.testing.assert_close(phantom.voxel_volume, volumes)
    integrated = signal(train([math.pi / 2]), phantom.voxels()).abs().sum()
    torch.testing.assert_close(integrated, volumes.sum())
    torch.testing.assert_close(torch.autograd.grad(integrated, volumes)[0], torch.ones_like(volumes))


def test_from_pools_preserves_constant_grid() -> None:
    phantom = mr1.SimPhantom.from_pools(
        {'tissue': mr1.Pool(t1=1.0, t2=0.1, m0=torch.ones(1, 4, 4))},
        fov=SpatialDimension(0.01, 0.2, 0.2),
    )
    assert phantom.matrix.zyx == (1, 4, 4)
    assert phantom.m0.shape == (1, 1, 4, 4)
    assert len(phantom.voxels()) == 16


def test_subdivision_preserves_weighted_signal_and_input_gradients() -> None:
    initial = torch.tensor([[[[1.0, 0.0, 0.0]]], [[[0.0, 0.0, 0.0]]]], dtype=torch.float64, requires_grad=True)
    volumes = torch.tensor([[[1e-8, 2e-8, 3e-8]]], dtype=torch.float64, requires_grad=True)
    times = torch.tensor([0.0, 0.5, 2.0], dtype=torch.float64, requires_grad=True)
    rates = torch.zeros(3, 2, 1, 1, 3, dtype=torch.float64)
    rates[1, 1, 0, 0, 2] = 2.0
    rates.requires_grad_()
    source = mr1.LongitudinalInput(times, rates)
    signals, derivatives = [], []
    for samples in (1, 3):
        voxels = make_voxels(
            maps(initial.shape, initial=initial, exchange=torch.zeros(2, 2)),
            SpatialDimension(0.01, 0.01, 0.03),
            slice_samples=samples,
            magnetization_units='density',
            voxel_volume=volumes,
            inflow=source,
        )
        signals.append(signal(train([0.3, 0.4]), voxels))
        derivatives.append(torch.autograd.grad(signals[-1].abs().sum(), (initial, volumes, rates, times)))
    # The first cell carries the RF history. The initially empty third cell
    # receives ∫₀¹ u(t) dt = 4/3 before the second pulse; the middle cell is empty.
    expected = -1j * torch.tensor(
        [1e-8 * math.sin(0.3), 1e-8 * math.sin(0.7) + 3e-8 * (4 / 3) * math.sin(0.4)], dtype=torch.float64
    )
    torch.testing.assert_close(signals[0].flatten(), expected, rtol=1e-12, atol=0)
    torch.testing.assert_close(signals[0], signals[1], rtol=1e-12, atol=0)
    for one, subdivided in zip(*derivatives, strict=True):
        torch.testing.assert_close(one, subdivided, rtol=1e-10, atol=1e-16)


def test_input_during_shaped_rf_converges_to_bloch_solution() -> None:
    duration, theta = 0.04, math.pi / 2
    rf = RF(
        signal=torch.full((40,), theta / (2 * math.pi * duration), dtype=torch.float64),
        dwell=torch.tensor(0.001),
        center=torch.tensor(duration / 2),
    )
    seq = Sequence([Block.from_events(rf), Block.from_events(ADC(num_samples=1, dwell=1e-4))])
    source = mr1.LongitudinalInput(torch.tensor([0.0]), torch.tensor([1.0], dtype=torch.float64))
    voxels = make_voxels(maps(initial=torch.zeros(1, 1, 1)), SpatialDimension(1.0, 1.0, 1.0), inflow=source)
    # Continuous on-resonance Bloch equation with unit longitudinal source,
    # no relaxation: |My(T)| = (1 - cos(omega*T)) / omega.
    reference = (1 - math.cos(theta)) / (theta / duration)
    errors = []
    for segment in (0.01, 0.005, 0.0025):
        events = lower(seq, segment)
        plan = build_plan(events, [Tissue(math.inf, math.inf)], pruning=Pruning.none())
        errors.append(abs(execute(plan, events, voxels).abs().item() - reference))
    assert errors[1] < errors[0] * 0.6
    assert errors[2] < errors[1] * 0.6
    assert errors[2] < 0.0015


@pytest.mark.parametrize(
    ('psd', 'bandwidth'), [(-1.0, 1.0), (1.0, 0.0), (math.nan, 1.0), (1j, 1.0), (1.0, torch.tensor(1j))]
)
def test_invalid_noise_parameters(psd: float | complex, bandwidth: float | torch.Tensor) -> None:
    with pytest.raises(ValueError):
        mr1.ReceiverNoise(psd, bandwidth)(torch.zeros(2, dtype=torch.complex64))


@pytest.mark.parametrize('exchange', [None, torch.tensor([[0.2]], dtype=torch.float64)])
def test_single_pulse_with_input(exchange: torch.Tensor | None) -> None:
    values = maps((1, 1, 1, 1))
    if exchange is not None:
        values['exchange'] = exchange
    source = mr1.LongitudinalInput(torch.tensor([0.0]), torch.tensor([1.0]))
    baseline = make_voxels(values, SpatialDimension(1.0, 1.0, 1.0))
    fed = make_voxels(values, SpatialDimension(1.0, 1.0, 1.0), inflow=source)
    # Longitudinal arrivals after the sole RF cannot contribute transverse signal.
    torch.testing.assert_close(signal(train([0.3]), fed), signal(train([0.3]), baseline))


def test_receiver_noise_rejects_data_shape_or_dtype() -> None:
    with pytest.raises(RuntimeError):
        mr1.ReceiverNoise(torch.ones(2, 1), 1.0)(torch.zeros(1, 8, dtype=torch.complex128))
    with pytest.raises(ValueError):
        mr1.ReceiverNoise(1.0, 1.0)(torch.ones(8))


def test_receiver_noise_precision_zero_and_gradients() -> None:
    assert mr1.ReceiverNoise(1e-30, 1e-16).rms.item() == pytest.approx(1e-23, rel=1e-14, abs=0)
    clean = torch.ones(8, dtype=torch.complex128, requires_grad=True)
    noisy = mr1.ReceiverNoise(1e-30, 1e-16)(clean * 0, generator=torch.Generator().manual_seed(5))
    assert noisy.abs().max() > 0
    unchanged = mr1.ReceiverNoise(0.0, 1.0)(clean)
    torch.testing.assert_close(unchanged, clean)
    torch.testing.assert_close(torch.autograd.grad(unchanged.real.sum(), clean)[0], torch.ones_like(clean))


@pytest.mark.cuda
def test_receiver_noise_cuda_scalar_parameters() -> None:
    psd = torch.ones(2, 1, device='cuda')
    receiver = mr1.ReceiverNoise(psd, 100.0)
    torch.testing.assert_close(receiver.rms, torch.full((2, 1), 10.0, dtype=torch.float64, device='cuda'))
    clean = torch.zeros(2, 8, device='cuda', dtype=torch.complex128)
    assert receiver(clean).shape == clean.shape


def test_module_moves_preserve_volume_parameter_and_knot_precision() -> None:
    rf = RF(signal=torch.tensor([100.0]), dwell=1e-4, center=torch.tensor(5e-5))
    seq = Sequence([Block.from_events(rf), Block.from_events(ADC(num_samples=2, dwell=1e-4))])
    times = torch.tensor([1.0, 1.0 + 1e-10], dtype=torch.float64)
    source = mr1.LongitudinalInput(times, torch.ones(2, dtype=torch.float64))
    volume = torch.nn.Parameter(torch.tensor(1e-8, dtype=torch.float64))
    model = mr1.PDGSignalModel(
        seq, fov=SpatialDimension(0.01, 0.01, 0.01), magnetization_units='density', voxel_volume=volume, inflow=source
    )
    model.float()
    model._apply(lambda tensor: tensor.clone())
    assert isinstance(model.voxel_volume, torch.nn.Parameter)
    assert model.voxel_volume.dtype == torch.float32
    torch.testing.assert_close(model.inflow.times, times)
    assert model.inflow.times[1] > model.inflow.times[0]
    assert model.inflow.values.dtype == torch.float32


@pytest.mark.parametrize('volume', [torch.tensor(-1.0), torch.tensor(math.inf), torch.tensor(1 + 1j)])
def test_invalid_density_volume(volume: torch.Tensor) -> None:
    with pytest.raises(ValueError):
        make_voxels(maps(), SpatialDimension(1.0, 1.0, 1.0), magnetization_units='density', voxel_volume=volume)


@pytest.mark.parametrize(
    ('times', 'values'),
    [([], []), ([0.0, 0.0], [1.0, 1.0]), ([math.nan], [1.0]), ([0.0], [math.inf]), ([0.0], [1j]), ([0.0, 1.0], [1.0])],
)
def test_invalid_longitudinal_input(times: list, values: list) -> None:
    with pytest.raises(ValueError):
        mr1.LongitudinalInput(torch.tensor(times), torch.tensor(values))


def test_invalid_volume_convention() -> None:
    with pytest.raises(ValueError, match='magnetization_units'):
        make_voxels(maps(), SpatialDimension(1.0, 1.0, 1.0), magnetization_units='unknown')
    with pytest.raises(ValueError, match='requires density'):
        make_voxels(maps(), SpatialDimension(1.0, 1.0, 1.0), voxel_volume=torch.tensor(1.0))


def test_kdata_preserves_small_multiline_samples_and_gradients() -> None:
    rf = RF(signal=torch.tensor([100.0]), dwell=1e-4, center=torch.tensor(5e-5))
    blocks = []
    for line in range(2):
        blocks += [Block.from_events(rf), Block.from_events(ADC(num_samples=3, dwell=1e-4), Label('LIN', line))]
    seq = Sequence(blocks, definitions={'FOV': [0.01] * 3})
    initial = torch.ones(1, 1, 1, dtype=torch.float64, requires_grad=True)
    values = maps(initial=initial, t2=torch.tensor(0.005))
    model = mr1.PDGSignalModel(seq, magnetization_units='density', pruning=Pruning.none())
    direct = model(**values)[0]
    data = model.kdata(**values).data
    assert data.shape == (1, 1, 1, 2, 3)
    assert data.abs().max() < 1e-6 and not torch.equal(data[..., 0], data[..., 1])
    torch.testing.assert_close(data, direct, atol=0, rtol=0)
    actual = torch.autograd.grad(data.abs().sum(), initial)[0]
    torch.testing.assert_close(actual, data.abs().sum().detach().reshape_as(initial), atol=0, rtol=1e-12)


def test_spatial_pool_input_matches_independent_kinetics() -> None:
    shape = (2, 1, 1, 2)
    rate = torch.tensor([[0.2, 0.1], [0.3, 0.4]], dtype=torch.float64)
    knots = torch.tensor([0.0, 0.7, 2.5], dtype=torch.float64)
    input_values = torch.tensor(
        [[[0.0, 0.1], [0.0, 0.0]], [[1.0, 0.5], [0.2, 0.0]], [[0.0, 0.0], [0.0, 0.0]]], dtype=torch.float64
    )
    source = mr1.LongitudinalInput(knots, input_values[:, :, None, None, :])
    volumes = torch.tensor([[[1e-8, 3e-8]]], dtype=torch.float64)
    voxels = make_voxels(
        maps(shape, exchange=rate),
        SpatialDimension(0.01, 0.01, 0.02),
        inflow=source,
        slice_samples=3,
        magnetization_units='density',
        voxel_volume=volumes,
    )
    angles = [0.3, 0.4, 0.5]
    measured = signal(train(angles), voxels).flatten()
    generator = np.array([[-0.5, 0.1], [0.3, -0.5]])  # transfer plus washout, no T1
    my, mz, expected = np.zeros((2, 2)), np.ones((2, 2)), []
    for index, angle in enumerate(angles):
        my, mz = math.cos(angle) * my - math.sin(angle) * mz, math.sin(angle) * my + math.cos(angle) * mz
        my *= np.exp(-np.array([0.2, 0.4]))[:, None]  # existing same-shift transverse loss convention
        expected.append(-0.0 + 1j * (my * volumes.numpy().reshape(1, 2)).sum())
        if index < len(angles) - 1:

            def derivative(t: float, m: np.ndarray) -> np.ndarray:
                input_at_t = np.array(
                    [[np.interp(t, knots, input_values[:, p, v]) for v in range(2)] for p in range(2)]
                )
                return (generator @ m.reshape(2, 2) + input_at_t).ravel()

            mz = (
                solve_ivp(derivative, (index, index + 1), mz.ravel(), rtol=1e-10, atol=1e-12, max_step=0.01)
                .y[:, -1]
                .reshape(2, 2)
            )
    torch.testing.assert_close(measured, torch.tensor(expected, dtype=torch.complex128), atol=1e-16, rtol=1e-8)
