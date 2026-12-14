"""Central differences through the public sequence-to-signal path."""

from collections.abc import Callable

import pytest
import torch
from mr2.algorithms.reconstruction import DirectReconstruction
from mr2.data import DcfData
from torch.autograd import forward_ad

from mr1 import PDGSignalModel
from mr1.pdg import Pruning
from tests.helper import DEVICES, disk
from tests.sequences import flash

PARAMETERS = ['t1', 't2', 'rf_shape', 'rf_phase', 'gradient', 'delay']


def signal_loss(*parameters: str) -> Callable[..., torch.Tensor]:
    """Get a real loss of the complex signal of a FLASH sequence as a function of a step of each of ``parameters``.

    The pulses have the same shape, but ``'rf_shape'`` and ``'rf_phase'`` change only the first.
    """
    seq = flash(4)
    model = PDGSignalModel(seq, voxel_shape='point', pruning=Pruning.none(), rebuild='never')
    rf = seq[0].rf
    waveform, phase = rf.signal, rf.phase_offset
    amplitude, delay = seq[2].gx.amplitude, seq[2].adc.delay

    def loss(*steps: torch.Tensor) -> torch.Tensor:
        step = dict(zip(parameters, steps, strict=True))
        if 'rf_shape' in step:
            rf.signal = waveform * (1 + step['rf_shape'] * torch.linspace(0.2, 1, rf.signal.numel()))
        if 'rf_phase' in step:
            rf.phase_offset = phase + step['rf_phase']
        if 'gradient' in step:
            seq[2].gx.amplitude = amplitude * (1 + step['gradient'])
        if 'delay' in step:
            seq[2].adc.delay = delay + 1e-5 * step['delay']
        m0 = torch.zeros(1, 4, 4)
        m0[0, 1, 3], m0[0, 3, 0] = 1, 0.3
        t2 = 0.04 * (1 + step['t2']) if 't2' in step else torch.tensor(0.04)
        t1 = 0.1 * (1 + step['t1']) if 't1' in step else torch.tensor(0.8)
        signal = model(m0, t1, t2, b0=torch.tensor(37.0))[0].flatten()
        return (signal.real * torch.linspace(-1, 1, len(signal)) + 0.4 * signal.imag).sum()

    loss(*(torch.tensor(0.0) for _ in parameters))  # all steps use the plan of the unchanged sequence
    return loss


def backward(loss: Callable[[torch.Tensor], torch.Tensor], step: torch.Tensor) -> torch.Tensor:
    step = step.clone().requires_grad_()
    return torch.autograd.grad(loss(step), step)[0]


def forward_ad_tangent(loss: Callable[[torch.Tensor], torch.Tensor], step: torch.Tensor) -> torch.Tensor:
    with forward_ad.dual_level():
        return forward_ad.unpack_dual(loss(forward_ad.make_dual(step, torch.ones_like(step)))).tangent


@pytest.mark.parametrize('parameter', PARAMETERS)
def test_complex_signal_derivative(parameter: str) -> None:
    loss = signal_loss(parameter)
    h = torch.tensor(0.0005 if parameter == 'gradient' else 0.01, dtype=torch.float64)
    difference = (loss(h) - loss(-h)) / (2 * h)
    zero = torch.zeros_like(h)
    tangent = torch.func.jvp(loss, (zero,), (torch.ones_like(zero),))[1]
    for actual in (backward(loss, zero), tangent):
        torch.testing.assert_close(actual, difference, atol=2e-6, rtol=0.01, check_dtype=False)


def test_rf_shape_derivative_interfaces() -> None:
    loss = signal_loss('rf_shape')
    zero = torch.tensor(0.0, dtype=torch.float64)
    expected = backward(loss, zero)
    for transform in (torch.func.grad, torch.func.jacrev, torch.func.jacfwd):
        torch.testing.assert_close(transform(loss)(zero), expected, atol=2e-6, rtol=0.01, check_dtype=False)
    torch.testing.assert_close(forward_ad_tangent(loss, zero), expected, atol=2e-6, rtol=0.01, check_dtype=False)


SECOND_DERIVATIVES: dict[str, Callable[[Callable[[torch.Tensor], torch.Tensor], torch.Tensor], torch.Tensor]] = {
    'reverse over forward': lambda loss, step: torch.func.grad(torch.func.jacfwd(loss))(step),
    'forward over forward': lambda loss, step: torch.func.jacfwd(torch.func.jacfwd(loss))(step),
}


@pytest.mark.parametrize('derivative', SECOND_DERIVATIVES.values(), ids=SECOND_DERIVATIVES.keys())
@pytest.mark.parametrize('parameter', PARAMETERS)
def test_complex_signal_second_derivative(parameter: str, derivative: Callable) -> None:
    loss = signal_loss(parameter)
    h = torch.tensor(0.0005 if parameter == 'gradient' else 0.01, dtype=torch.float64)
    zero = torch.tensor(0.0, dtype=torch.float64)
    first = torch.func.jacfwd(loss)
    difference = (first(h) - first(-h)) / (2 * h)
    torch.testing.assert_close(derivative(loss, zero), difference, atol=2e-5, rtol=0.01, check_dtype=False)


MIXED_DERIVATIVES: dict[str, Callable[[Callable[..., torch.Tensor], torch.Tensor, torch.Tensor], torch.Tensor]] = {
    'reverse over forward': lambda loss, a, b: torch.func.grad(lambda a: torch.func.jacfwd(lambda b: loss(a, b))(b))(a),
    'forward over forward': lambda loss, a, b: torch.func.jacfwd(lambda a: torch.func.jacfwd(lambda b: loss(a, b))(b))(
        a
    ),
}


@pytest.mark.parametrize('derivative', MIXED_DERIVATIVES.values(), ids=MIXED_DERIVATIVES.keys())
@pytest.mark.parametrize('outer', ['rf_shape', 'rf_phase', 'gradient', 'delay'])
def test_complex_signal_mixed_derivative(outer: str, derivative: Callable) -> None:
    """The outer transform differentiates the sequence, the inner one a relaxation time."""
    loss = signal_loss(outer, 't2')
    h = torch.tensor(0.0005 if outer == 'gradient' else 0.01, dtype=torch.float64)
    zero = torch.tensor(0.0, dtype=torch.float64)
    inner = lambda a: torch.func.jacfwd(lambda b: loss(a, b))(zero)
    difference = (inner(h) - inner(-h)) / (2 * h)
    torch.testing.assert_close(derivative(loss, zero, zero), difference, atol=2e-5, rtol=0.01, check_dtype=False)


@pytest.mark.parametrize(
    'derivative',
    [
        lambda loss, step: torch.func.grad(torch.func.grad(loss))(step),
        lambda loss, step: torch.func.jacfwd(torch.func.grad(loss))(step),
        lambda loss, step: torch.func.hessian(loss)(step),
        lambda loss, step: torch.func.jacrev(torch.func.jacrev(loss))(step),
        lambda loss, step: torch.autograd.functional.jvp(loss, step, torch.ones_like(step)),  # by a double backward
    ],
    ids=['reverse over reverse', 'forward over reverse', 'func.hessian', 'jacrev of jacrev', 'functional.jvp'],
)
def test_differentiating_the_adjoint_raises(derivative: Callable) -> None:
    """The hand-written backward passes have no derivative: an error, not a wrong result."""
    for parameter in ('t2', 'gradient'):
        with pytest.raises(NotImplementedError, match='custom autograd'):
            derivative(signal_loss(parameter), torch.tensor(0.0, dtype=torch.float64))


@pytest.mark.parametrize('device', DEVICES)
def test_jacobians_of_the_signal_agree(device: str) -> None:
    """Reverse mode runs the adjoint once per output (on CUDA as graphs), forward mode the forward kernels."""
    model = PDGSignalModel(flash(8), pruning=Pruning.none())
    m0 = disk(8).to(device)

    def signal(tissue: torch.Tensor) -> torch.Tensor:
        t1, t2, t2dash = tissue.unbind()
        return torch.view_as_real(model(m0, t1, t2, t2dash)[0]).flatten()

    tissue = torch.tensor([0.8, 0.08, 0.05], device=device)
    reverse = torch.func.jacrev(signal)(tissue)
    scale = reverse.abs().amax(0)
    assert (scale > 0).all()
    for other in (torch.func.jacfwd(signal)(tissue), torch.autograd.functional.jacobian(signal, tissue)):
        torch.testing.assert_close(other / scale, reverse / scale, rtol=0, atol=1e-3)


@pytest.mark.parametrize(
    'transform',
    [torch.func.grad, torch.func.jacfwd, lambda signal: torch.func.jacfwd(torch.func.jacfwd(signal))],
    ids=['grad', 'jacfwd', 'jacfwd of jacfwd'],
)
def test_plan_built_inside_a_transform_is_reused_outside(transform: Callable) -> None:
    model = PDGSignalModel(flash(4))
    m0 = disk(4)

    def signal(t2: torch.Tensor) -> torch.Tensor:
        return model(m0, torch.tensor(0.8), t2)[0].abs().sum()

    t2 = torch.tensor(0.08)
    transform(signal)(t2)
    plan = model.plan
    torch.testing.assert_close(backward(signal, t2), torch.func.jacfwd(signal)(t2), rtol=1e-4, atol=0)
    assert model.plan is plan


def test_gradients_flow_through_kdata_and_reconstruction() -> None:
    seq = flash(8)
    amplitude = seq[2].gx.amplitude.clone().requires_grad_()
    seq[2].gx.amplitude = amplitude
    kdata = PDGSignalModel(seq).kdata(disk(8), torch.tensor(0.8), torch.tensor(0.08))
    dcf = DcfData.from_traj_voronoi(kdata.traj.detach())  # mr2 cannot differentiate its density compensation
    image = DirectReconstruction(kdata, dcf=dcf, csm=None)(kdata).data
    (data_gradient,) = torch.autograd.grad(image.abs().square().sum(), amplitude, retain_graph=True)
    assert data_gradient.abs() > 0
    # k_x of the last sample of a line grows with the readout amplitude; the order of the lines is fixed.
    (trajectory_gradient,) = torch.autograd.grad(kdata.traj.kx[0, 0, 0, 0, -1], amplitude)
    assert trajectory_gradient > 0


def test_point_spin_visible_above_grid_nyquist() -> None:
    from mr1.seq import ADC, Block, Sequence
    from tests.helper import excitation, trapezoid

    seq = Sequence(
        [excitation(), Block(gx=trapezoid(100, 1e-3)), Block(adc=ADC(num_samples=2, dwell=1e-5))],
        definitions={'FOV': [0.2, 0.2, 0.005]},
    )
    model = PDGSignalModel(seq, voxel_shape='point')
    signal = model(torch.ones(1, 1, 1), torch.tensor(1.0), torch.tensor(0.1))[0]
    assert signal.abs().min() > 0.98


def test_point_grid_flash_spoiler_rephasing() -> None:
    density = torch.linspace(0.4, 1, 4).expand(1, 4, 4)
    seq = flash(4)
    tissue = (density, torch.tensor(0.8), torch.tensor(0.08))
    signal = PDGSignalModel(seq, voxel_shape='point')(*tissue)[0]
    reference = PDGSignalModel(seq, voxel_shape='point', pruning=Pruning.none())(*tissue)[0]
    assert (signal - reference).norm() < 0.01 * reference.norm()


def test_box_voxel_spoiler_sidelobe_survives_pruning() -> None:
    from mr1.seq import ADC, Block, Sequence
    from tests.helper import excitation, trapezoid

    # 7.5 cycles/m across a 0.2 m box gives sinc(1.5), in its first negative sidelobe.
    seq = Sequence(
        [excitation(), Block(gx=trapezoid(7.5, 1e-3)), Block(adc=ADC(num_samples=2, dwell=1e-5))],
        definitions={'FOV': [0.2, 0.2, 0.005]},
    )
    tissue = (torch.ones(1, 1, 1), torch.tensor(1.0), torch.tensor(0.1))
    point = PDGSignalModel(seq, voxel_shape='point')(*tissue)[0]
    box = PDGSignalModel(seq, voxel_shape='box')(*tissue)[0]
    torch.testing.assert_close(box, point * torch.sinc(torch.tensor(1.5)))
