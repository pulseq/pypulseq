"""Tests for the PDG signal model, phantoms and voxels."""

import cmath
import math
from collections.abc import Callable
from dataclasses import replace

import numpy as np
import pytest
import torch
from mr2.algorithms.reconstruction import DirectReconstruction
from mr2.data import CsmData, IHeader, KData, KTrajectory, SpatialDimension
from mr2.data.enums import AcqFlags
from mr2.utils import RandomGenerator

import mr1
from mr1.model import make_voxels, tissues_from_maps
from mr1.pdg import EventSequence, ExecutionPlan, Pruning, PulseShapes, Tissue, build_plan, execute, lower, readout
from mr1.pdg._core import build_graph
from mr1.pdg.execute import trajectories
from mr1.seq import ADC, Block, Label
from mr1.seq.layout import encoding_matrix
from tests.helper import DEVICES, N, correlation, disk, excitation, maps, pulse
from tests.sequences import bssfp, epi, flash, tse

FOV = SpatialDimension(0.005, 0.2, 0.2)


@pytest.mark.parametrize('device', DEVICES)
def test_flash_kdata_reconstructs(device: str) -> None:
    model = mr1.PDGSignalModel(flash(N)).to(device)
    kdata = model.kdata(**maps(device))
    assert isinstance(kdata, KData)
    assert kdata.data.shape == (1, 1, 1, N, N)
    torch.testing.assert_close(model(**maps(device))[0], kdata.data)
    image = DirectReconstruction(kdata, csm=None)(kdata)
    assert correlation(image.data.abs().cpu(), disk()) > 0.99


def test_kdata_matrix_is_the_kspace_coverage_not_the_recon_matrix_definition() -> None:
    seq = flash(N)
    seq.definitions['ReconMatrix'] = (N // 2, N, 1)
    header = mr1.PDGSignalModel(seq).kdata(**maps()).header
    assert header.recon_matrix.zyx == header.encoding_matrix.zyx == (1, N, N)


def test_encoding_matrix_ignores_oversampling_and_allows_odd_cartesian_matrices() -> None:
    zero = torch.zeros(1, 1, 1, 1, 1)
    oversampled = (torch.arange(-2 * N, 2 * N) / 4 + 1 / 8).reshape(1, 1, 1, 1, -1)  # half-sample offset
    odd = torch.arange(-2.0, 3.0).reshape(1, 1, 1, -1, 1)
    assert encoding_matrix(KTrajectory(zero, odd, oversampled)).zyx == (1, 5, N)
    # Asymmetric / partial-Fourier Cartesian ranges stay in-bounds for mr2's round(k) + M // 2 in [0, M - 1].
    pos_pf = torch.arange(-2.0, 8.0).reshape(1, 1, 1, -1, 1)
    neg_pf = torch.arange(-7.0, 3.0).reshape(1, 1, 1, 1, -1)
    assert encoding_matrix(KTrajectory(zero, pos_pf, neg_pf)).zyx == (1, 15, 14)


def test_kdata_filters_acquisitions_by_their_flags() -> None:
    adc = ADC(num_samples=N, dwell=1e-5)
    seq = flash(N)
    seq += [
        Block.from_events(Label('NAV', True)),
        excitation(),
        Block.from_events(adc, Label('REV', True)),
        Block.from_events(Label('NAV', False)),
    ]
    model = mr1.PDGSignalModel(seq)
    kdata = model.kdata(**maps())
    assert kdata.data.shape == (1, 1, 1, N, N) and int(kdata.header.acq_info.flags.max()) == 0
    assert model.kdata(**maps(), acquisition_filter_criterion=None).data.numel() == (N + 1) * N
    navigator = AcqFlags.ACQ_IS_NAVIGATION_DATA | AcqFlags.ACQ_IS_REVERSE
    navigators = model.kdata(**maps(), acquisition_filter_criterion=lambda a: a.flags == navigator.value)
    assert navigators.data.shape == (1, 1, 1, 1, N)


@pytest.mark.parametrize('builder', [flash, bssfp, tse])
def test_builders_encode_the_voxel_grid(builder: Callable[[int], mr1.seq.Sequence]) -> None:
    seq = builder(N)
    kdata = mr1.PDGSignalModel(seq).kdata(**maps())
    grid = torch.arange(N) - N // 2.0
    torch.testing.assert_close(kdata.traj.kx[0, 0, 0, 0].cpu(), grid, atol=1e-3, rtol=0)
    torch.testing.assert_close(kdata.traj.ky[0, 0, 0, :, 0].cpu(), grid, atol=1e-3, rtol=0)
    if builder is tse:  # echoes in the middle of the readouts: dephasing time zero at k_x = 0
        events = lower(seq)
        tau = events.kspace()[events.adc, 3].reshape(N, N)[:, N // 2]
        assert float(tau.abs().max()) < 1e-5


LABELINGS = {
    'reversed k1': (lambda line: [Label('LIN', N - 1 - line)], lambda lines: lines.flip(0)[None, None, None]),
    'slices': (
        lambda line: [Label('LIN', line // 2), Label('SLC', line % 2)],
        lambda lines: lines.reshape(N // 2, 2, N).transpose(0, 1)[:, None, None],
    ),
    'k2': (
        lambda line: [Label('LIN', line % (N // 2)), Label('PAR', line // (N // 2))],
        lambda lines: lines.reshape(2, N // 2, N)[None, None],
    ),
}


@pytest.mark.parametrize(('labels', 'expected'), LABELINGS.values(), ids=LABELINGS.keys())
def test_lines_are_sorted_by_label(
    labels: Callable[[int], list[Label]], expected: Callable[[torch.Tensor], torch.Tensor]
) -> None:
    seq = flash(N)
    acquisition_order = mr1.PDGSignalModel(seq)(**maps())[0][0, 0, 0]
    for block in seq:
        if block.adc is not None:
            block.labels = labels(block.labels[0].value)
    torch.testing.assert_close(mr1.PDGSignalModel(seq)(**maps())[0], expected(acquisition_order))


def test_several_readouts_per_excitation_become_separate_lines() -> None:
    model = mr1.PDGSignalModel(epi(N), pruning=Pruning(min_emitted_signal=1e-3, min_latent_signal=1e-3))
    kdata = model.kdata(**maps(t2dash=torch.tensor(1.0)))
    assert kdata.data.shape == (1, 1, 1, N, N)
    torch.testing.assert_close(kdata.traj.ky[0, 0, 0, :, 0], torch.arange(N) - N // 2.0, atol=1e-3, rtol=0)
    kx = kdata.traj.kx[0, 0, 0]
    assert float(kx[0, 0]) < 0 < float(kx[1, 0])  # odd lines run backwards


def test_tissue_components_add_up() -> None:
    fat = maps(t1=torch.tensor(0.3), t2=torch.tensor(0.08), b0=torch.tensor(30.0))
    water = maps(m0=0.5 * disk())
    both = {
        'm0': torch.stack((fat['m0'], water['m0'])),
        't1': torch.tensor([0.3, 1.0])[:, None, None, None],
        't2': torch.tensor([0.08, 0.1])[:, None, None, None],
        't2dash': torch.tensor(0.05),
        'b0': torch.tensor([30.0, 0.0])[:, None, None, None],
    }
    assert len(tissues_from_maps(both)) == 3  # mean tissue and both components
    (only_fat,) = tissues_from_maps({**both, 'm0': torch.stack((fat['m0'], 0 * water['m0']))})  # no empty tissue
    assert only_fat.t1 == pytest.approx(0.3) and only_fat.t2 == pytest.approx(0.08)
    model = mr1.PDGSignalModel(bssfp(N))
    model.build_plan(**both)
    torch.testing.assert_close(model(**both)[0], model(**fat)[0] + model(**water)[0], rtol=1e-4, atol=1e-4)


def test_complex_m0_rotates_signal() -> None:
    model = mr1.PDGSignalModel(flash(N))
    real = maps()
    rotated = real | {'m0': real['m0'] * cmath.exp(0.7j)}
    torch.testing.assert_close(model(**rotated)[0], model(**real)[0] * cmath.exp(0.7j), rtol=1e-4, atol=1e-4)


def test_frequency_offsets_are_a_change_of_frame() -> None:
    """Shifting off-resonance, RF and ADC frequency by f only adds the phase -2π f (ADC start - RF start)."""
    frequency, gap = 250.0, 3.3e-3

    def signal(offset: float) -> torch.Tensor:
        rf = pulse(math.radians(30), 1e-3, delay=1e-4)
        rf.freq_offset = offset
        adc = ADC(num_samples=4, dwell=1e-5, delay=2e-5, freq_offset=offset)
        blocks = [
            Block.from_events(rf, min_duration=1e-3 + 1e-4),
            Block.from_events(min_duration=gap - 1e-3 - 1e-4),
            Block.from_events(adc),
        ]
        model = mr1.PDGSignalModel(
            mr1.seq.Sequence(blocks, definitions={'FOV': [0.01, 0.01, 0.01]}), voxel_shape='point'
        )
        return model(torch.ones(1, 1, 1), torch.tensor(1.0), torch.tensor(1.0), b0=torch.tensor(offset))[0]

    # Both carriers start with their event, after its delay; the sign is that of mr2's k-space (conjugate of Pulseq).
    expected = signal(0.0) * cmath.exp(-2j * math.pi * frequency * (gap + 2e-5 - 1e-4))
    torch.testing.assert_close(signal(frequency), expected, rtol=1e-4, atol=1e-6)


def reference_readout(
    plan: ExecutionPlan,
    measured: torch.Tensor,
    phase: torch.Tensor,
    decay: torch.Tensor,
    scale: torch.Tensor,
    voxel_phase: torch.Tensor,
    voxel_decay: torch.Tensor,
    coil: torch.Tensor,
    motion: torch.Tensor | None,
) -> torch.Tensor:
    """`readout.Readout` spelled out with complex tensors, for all pairs at once."""
    cycles = phase @ voxel_phase
    if motion is not None:
        cycles = cycles + motion[plan.pair_sample]
    weight = scale[:, None] * torch.polar(torch.exp(-(decay @ voxel_decay)), -2 * torch.pi * cycles)
    rows = (measured[plan.pair_row] * weight) @ coil
    return rows.new_zeros((len(plan.adc_event), coil.shape[1])).index_add(0, plan.pair_sample, rows)


@pytest.mark.parametrize('device', DEVICES)
@pytest.mark.parametrize('coils', [1, 12])
@pytest.mark.parametrize('moving', [False, True])
def test_readout_matches_reference(device: str, coils: int, moving: bool, monkeypatch: pytest.MonkeyPatch) -> None:
    """Signal and all gradients of the tiled readout against plain complex autograd."""
    monkeypatch.setattr(readout, 'BLOCK_ELEMENTS', 5000)  # several blocks
    voxel_count = 23
    events = lower(bssfp(N)).to(device)
    plan = build_plan(events, [Tissue(1.0, 0.1)])
    rng = RandomGenerator(seed=0)
    pairs, samples = len(plan.pair_row), len(plan.adc_event)
    leaves = [
        rng.complex64_tensor((plan.measured_count, voxel_count)),
        rng.float32_tensor((pairs, 5)),
        rng.float32_tensor((pairs, 3)),
        rng.float32_tensor((pairs,)),
        rng.float32_tensor((5, voxel_count)),
        rng.float32_tensor((3, voxel_count)),
        rng.complex64_tensor((voxel_count, coils)),
        *([rng.float32_tensor((samples, voxel_count))] if moving else []),
    ]
    measured, phase, decay, scale, voxel_phase, voxel_decay, coil, *rest = (
        x.to(device).requires_grad_() for x in leaves
    )
    motion = rest[0] if moving else None
    expected = reference_readout(plan, measured, phase, decay, scale, voxel_phase, voxel_decay, coil, motion)
    weight = rng.complex64_tensor(expected.shape).to(device)
    expected_gradients = torch.autograd.grad(
        (expected * weight).real.sum(), [measured, phase, decay, scale, voxel_phase, voxel_decay, coil, *rest]
    )

    signal_re, signal_im = readout.Readout.apply(
        plan, measured.real, measured.imag, phase, decay, scale, voxel_phase, voxel_decay, coil.real, coil.imag, motion
    )
    signal = torch.complex(signal_re, signal_im)
    torch.testing.assert_close(signal, expected, rtol=1e-4, atol=1e-4)
    actual = torch.autograd.grad(
        (signal * weight).real.sum(), [measured, phase, decay, scale, voxel_phase, voxel_decay, coil, *rest]
    )
    for got, want in zip(actual, expected_gradients, strict=True):
        torch.testing.assert_close(got, want, rtol=1e-3, atol=1e-3 * float(want.abs().max()))


def test_readout_without_coils() -> None:
    plan = build_plan(lower(bssfp(N)), [Tissue(1.0, 0.1)])
    pairs, voxel_count = len(plan.pair_row), 3
    signal = readout.Readout.apply(
        plan,
        *torch.zeros(2, plan.measured_count, voxel_count),
        torch.zeros(pairs, 5),
        torch.zeros(pairs, 3),
        torch.zeros(pairs),
        torch.zeros(5, voxel_count),
        torch.zeros(3, voxel_count),
        *torch.zeros(2, voxel_count, 0),
        None,
    )
    assert [x.shape for x in signal] == [(len(plan.adc_event), 0)] * 2


@pytest.mark.cuda
def test_cuda_graphs_match_cpu() -> None:
    """Two forward calls before their backward: each call must keep its own state."""
    t2 = (0.05, 0.1)
    results = []
    for device in ('cuda', 'cpu'):
        model = mr1.PDGSignalModel(flash(N)).to(device)
        leaves = [torch.tensor(value, device=device, requires_grad=True) for value in t2]
        signals = [model(**maps(device, t2=leaf))[0] for leaf in leaves]
        grads = torch.autograd.grad(sum(signal.abs().square().sum() for signal in signals), leaves)
        results.append([x.cpu() for x in (*signals, *grads)])
    torch.testing.assert_close(results[0], results[1], rtol=1e-4, atol=1e-4)


@pytest.mark.cuda
def test_plan_device_has_an_index() -> None:
    events = lower(flash(N))
    plan = build_plan(events, [Tissue(1.0, 0.1)]).to('cuda')
    assert plan.device == torch.device('cuda:0') and plan.to('cuda:0') is plan
    signal = execute(plan, events.to('cuda:0'), make_voxels(maps('cuda:0'), FOV))
    assert signal.device == torch.device('cuda:0')


def test_voxels_without_m0_do_not_change_the_plan() -> None:
    events = lower(bssfp(N))
    b1 = torch.linspace(0.3, 1.5, N).expand(1, N, N)
    extreme = torch.where(disk() > 0, b1, torch.tensor([0.0, 10.0]).repeat(N // 2).expand(1, N, N))
    tissue = [Tissue(1.0, 0.1)]
    expected = build_plan(events, tissue, make_voxels(maps(relative_b1=b1), FOV)).graph
    graph = build_plan(events, tissue, make_voxels(maps(relative_b1=extreme), FOV, m0_threshold=None)).graph
    assert graph.keys() == expected.keys()
    for name in graph:
        torch.testing.assert_close(torch.as_tensor(graph[name]), torch.as_tensor(expected[name]), msg=name)


def test_flip_angle_optimization_steps() -> None:
    """The pattern of examples/optimize_flip_angles.py: every step sets the pulses from the leaf angles."""
    seq = mr1.seq.Sequence([excitation(), Block.from_events(min_duration=2e-3)])
    for _ in range(2):
        seq += [
            Block.from_events(pulse(math.radians(120), 1e-4, use='refocusing')),
            Block.from_events(min_duration=4e-3),
            Block.from_events(ADC(1, 1e-5)),
        ]
        seq.append(Block.from_events(min_duration=4e-3))
    refocusing = [block.rf for block in seq if block.rf is not None and block.rf.use == 'refocusing']
    model = mr1.PDGSignalModel(seq, fov=FOV)
    unit = refocusing[0].signal.detach() / refocusing[0].signal.detach().abs().max()
    angles = torch.full((2,), math.radians(120), requires_grad=True)
    optimizer = torch.optim.Adam([angles], lr=0.02)
    for _ in range(2):
        for rf, angle in zip(refocusing, angles, strict=True):
            rf.signal = unit * (angle / (2 * math.pi * 1e-4))
        loss = model(torch.ones(1, 1, 1), torch.tensor(1.0), torch.tensor(0.08))[0].abs().sum()
        optimizer.zero_grad()
        loss.backward()
        optimizer.step()
    assert angles.grad is not None and bool((angles.grad != 0).all())


def test_coils_from_tensor_and_csm_data() -> None:
    coil_maps = torch.stack((torch.ones(1, N, N), torch.linspace(0, 1, N).expand(1, N, N) * 1j)).to(torch.complex64)
    single = mr1.PDGSignalModel(flash(N)).kdata(**maps())
    csm = CsmData(data=coil_maps[None], header=IHeader.from_kheader(single.header))
    for coils in (coil_maps, csm):
        kdata = mr1.PDGSignalModel(flash(N), csm=coils).kdata(**maps())
        assert kdata.data.shape == (1, 2, 1, N, N)
        torch.testing.assert_close(kdata.data[:, :1], single.data, rtol=1e-4, atol=1e-5)


def test_sequence_changes_take_effect() -> None:
    seq = flash(N)
    model = mr1.PDGSignalModel(seq)
    weak = model.kdata(**maps())
    plan = model.plan
    for block in seq:
        if block.rf is not None:
            block.rf.amplitude = 2 * block.rf.amplitude
    assert model.kdata(**maps()).data.abs().sum() > weak.data.abs().sum()
    seq[2].gx.amplitude = 2 * seq[2].gx.amplitude  # one readout gradient object in every line
    strong = model.kdata(**maps())
    assert float(strong.traj.kx.abs().max()) > float(weak.traj.kx.abs().max())  # trajectory of the current sequence
    assert model.plan is plan  # same event layout: plan reused
    seq.definitions['FOV'] = [0.4, 0.4, 0.005]
    torch.testing.assert_close(model.kdata(**maps()).traj.kx.abs().max(), 2 * strong.traj.kx.abs().max())
    model.sequence = flash(N + 2)
    assert model(**maps(m0=disk(N + 2)))[0].shape[-1] == N + 2
    assert model.plan is not plan


@pytest.mark.parametrize('device', DEVICES)
def test_precision_follows_the_maps(device: str) -> None:
    model = mr1.PDGSignalModel(bssfp(N))
    single = model.kdata(**maps(device))
    double = model.kdata(**{name: value.double() for name, value in maps(device).items()})
    assert single.data.dtype == torch.complex64 and double.data.dtype == torch.complex128
    assert single.traj.kx.dtype == torch.float32 and double.traj.kx.dtype == torch.float64
    scale = double.data.abs().max()
    torch.testing.assert_close(single.data.to(torch.complex128) / scale, double.data / scale, rtol=0, atol=2e-5)


def test_plan_follows_the_voxel_grid_and_the_adc_layout() -> None:
    model = mr1.PDGSignalModel(flash(N))
    model(**maps())
    plan = model.plan
    model(**maps(m0=disk(2 * N)))  # the same sequence on a finer grid: another Nyquist frequency
    assert model.plan is not plan
    events = lower(model.sequence)
    shifted = replace(events, adc=events.adc.roll(1))
    assert model._plan_rebuild_key(events, maps(), 'cpu') != model._plan_rebuild_key(shifted, maps(), 'cpu')


def test_plan_rebuild_modes() -> None:
    model = mr1.PDGSignalModel(flash(N), rebuild='never')
    plan = model.build_plan(**maps())
    assert model.plan is plan and plan.state_count > 0 and 'states' in repr(plan)
    model(**maps())
    assert model.plan is plan
    model.sequence = flash(N + 2)  # another event layout
    with pytest.raises(ValueError, match='build_plan'):
        model(**maps(m0=disk(N + 2)))
    model.rebuild = 'always'
    model(**maps(m0=disk(N + 2)))
    rebuilt = model.plan
    model(**maps(m0=disk(N + 2)))
    assert model.plan is not rebuilt and model.plan is not plan


def test_relaxation_times_must_be_positive() -> None:
    with pytest.raises(ValueError, match='positive'):
        mr1.PDGSignalModel(flash(N))(**maps(t2=torch.tensor(-0.1)))
    background_t1 = disk() * 1.0  # zero where m0 is zero
    assert mr1.PDGSignalModel(flash(N))(**maps(t1=background_t1))[0].isfinite().all()
    assert tissues_from_maps(maps(t1=background_t1))[0].t1 == pytest.approx(1.0)  # the prepass ignores them


def test_gradients_flow_to_sequence_and_maps() -> None:
    seq = flash(N)
    amplitude = seq[0].rf.amplitude.clone().requires_grad_()
    for block in seq:
        if block.rf is not None:
            block.rf.amplitude = amplitude  # one shared flip angle
    readout_amplitude = seq[2].gx.amplitude.clone().requires_grad_()
    seq[2].gx.amplitude = readout_amplitude
    t1 = torch.tensor(1.0, requires_grad=True)
    mr1.PDGSignalModel(seq)(**maps(t1=t1))[0].abs().square().sum().backward()
    for leaf in (amplitude, readout_amplitude, t1):
        assert leaf.grad is not None and leaf.grad.abs() > 0


def test_initial_magnetization_and_motion() -> None:
    seq = flash(N)
    model = mr1.PDGSignalModel(seq)
    model.build_plan(**maps())
    events = lower(seq)
    voxels = make_voxels(maps(), model.fov)
    relaxed = execute(model.plan, events, voxels)
    saturated = execute(model.plan, events, voxels, initial_mag=torch.zeros(len(voxels), dtype=torch.complex64))
    assert saturated.abs().sum() < relaxed.abs().sum()
    static = execute(model.plan, events, voxels, voxel_motion=lambda t: voxels.pos.expand(len(t), -1, -1))
    torch.testing.assert_close(static, relaxed, rtol=1e-4, atol=1e-5)


def test_voxel_dephasing() -> None:
    k = torch.tensor([[0.0, 0.0, 0.0], [0.0, 0.0, 40.0], [0.0, 0.0, 80.0]])  # Nyquist: N / 2 / 0.2 m = 40 / m
    dephasing = {shape: make_voxels(maps(), FOV, voxel_shape=shape).dephasing(k) for shape in ('sinc', 'box', 'point')}
    torch.testing.assert_close(dephasing['point'], torch.ones(3))
    torch.testing.assert_close(dephasing['box'], torch.tensor([1.0, 2 / math.pi, 0.0]), atol=1e-6, rtol=0)
    torch.testing.assert_close(dephasing['sinc'], torch.tensor([1.0, 1.0, 0.0]), atol=1e-6, rtol=0)


def test_invalid_model_inputs() -> None:
    with pytest.raises(ValueError, match='Unknown voxel shape'):
        mr1.PDGSignalModel(flash(N), voxel_shape='round')(**maps())  # type: ignore[arg-type]
    without_fov = mr1.seq.Sequence(flash(N).blocks)
    with pytest.raises(ValueError, match='no FOV'):
        mr1.PDGSignalModel(without_fov)
    assert mr1.PDGSignalModel(without_fov, fov=FOV)(**maps())[0].shape == (1, 1, 1, N, N)
    with pytest.raises(ValueError, match='no ADC samples'):
        mr1.PDGSignalModel(
            mr1.seq.Sequence(
                [excitation(), Block.from_events(min_duration=1e-3)], definitions={'FOV': [0.2, 0.2, 0.005]}
            )
        )(**maps())


def test_make_voxels() -> None:
    assert len(make_voxels(maps(), FOV)) == int(disk().sum())  # voxels without m0 are skipped
    assert len(make_voxels(maps(), FOV, m0_threshold=None)) == N * N
    with pytest.raises(ValueError, match='other dimensions'):
        make_voxels(maps(), FOV, csm=torch.ones(2, 1, 1, N, N))
    with pytest.raises(ValueError, match='4 dimensions'):
        make_voxels(maps(), FOV, csm=torch.ones(2, N, N))
    # Narrower floating-point dtypes promote to float32.
    assert make_voxels({k: v.bfloat16() for k, v in maps().items()}, FOV).dtype == torch.float32


@pytest.mark.parametrize('device', DEVICES)
def test_sim_phantom_works_with_default_optional_maps(device: str) -> None:
    ph = mr1.SimPhantom(disk().to(device), torch.tensor(1.0, device=device), torch.tensor(0.1, device=device), FOV)
    assert ph.voxels().device.type == device
    bw = mr1.SimPhantom.from_brainweb({'gry': disk()[0].to(device)}, FOV, rng=torch.Generator().manual_seed(0))
    assert mr1.simulate(flash(N), bw).data.device.type == device


def test_sub_threshold_background_with_zero_t2_is_ignored_by_prepass() -> None:
    m0 = disk().clone()
    m0[m0 == 0] = 1e-8  # below default m0_threshold=1e-6
    t2 = disk() * 0.1
    out = mr1.PDGSignalModel(flash(N))(**maps(m0=m0, t2=t2))[0]
    ref = mr1.PDGSignalModel(flash(N))(**maps())[0]
    torch.testing.assert_close(out, ref)


def test_phantom_grid_can_differ_from_the_encoding_grid() -> None:
    fine = disk(2 * N)
    kdata = mr1.PDGSignalModel(flash(N)).kdata(**maps(m0=fine))  # 32 x 32 maps over the same FOV
    assert kdata.data.shape == (1, 1, 1, N, N)
    image = DirectReconstruction(kdata, csm=None)(kdata).data.abs()[0, 0, 0]
    assert correlation(image, torch.nn.functional.avg_pool2d(fine, 2)[0]) > 0.95


def test_simulate_brainweb_components() -> None:
    fractions = {'gry': disk()[0] * 0.7, 'wht': disk()[0] * 0.3}
    phantom = mr1.SimPhantom.from_brainweb(fractions, FOV, t2dash=0.05, rng=torch.Generator().manual_seed(0))
    assert phantom.m0.shape == (2, 1, N, N)
    assert phantom.matrix.zyx == (1, N, N)
    kdata = mr1.simulate(flash(N), phantom)
    assert kdata.data.shape == (1, 1, 1, N, N) and kdata.data.abs().max() > 0


def test_acquisitions_of_different_lengths_warn() -> None:
    seq = flash(N)
    seq.insert(1, Block.from_events(ADC(num_samples=4, dwell=1e-5)))  # a short navigator after the first pulse
    with pytest.warns(UserWarning, match='different lengths'):
        data = mr1.PDGSignalModel(seq)(**maps())[0]
    assert data.shape[-1] == N * N + 4


@pytest.mark.parametrize('device', DEVICES)
def test_adjoint_gradients_match_finite_differences(device: str) -> None:
    """Gradients of the hand-written adjoint against central differences in float64."""
    n = 8
    seq = bssfp(n, dummies=2)
    rng = RandomGenerator(seed=1)
    base = {
        't1': torch.tensor(0.8, dtype=torch.float64),
        'phase': rng.float64_tensor((1, n, n)),
        'relative_b1': torch.tensor(0.9 + 0.2j, dtype=torch.complex128),
        'csm': rng.complex128_tensor((2, 1, n, n)),
        'initial_mag': rng.complex128_tensor(n * n),
        'velocity': torch.tensor([0.0, 0.05, 0.1], dtype=torch.float64),
    }
    base = {name: value.to(device) for name, value in base.items()}
    model = mr1.PDGSignalModel(seq, m0_threshold=None)
    plan = model.build_plan(disk(n).to(device), base['t1'], torch.tensor(0.1, device=device))
    events = lower(seq).to(device)

    def loss(values: dict[str, torch.Tensor]) -> torch.Tensor:
        m0 = disk(n).to(device) * torch.exp(1j * values['phase'])
        maps_ = maps(device, m0=m0, t1=values['t1'], relative_b1=values['relative_b1'], t2=torch.tensor(0.1).double())
        voxels = make_voxels(maps_, model.fov, values['csm'], m0_threshold=None)
        motion = lambda t: voxels.pos + values['velocity'] * t[:, None, None]
        signal = execute(plan, events, voxels, values['initial_mag'], motion)
        assert signal.dtype == torch.complex128
        return (signal.real + 0.6 * signal.imag).square().sum()

    leaves = {name: value.clone().requires_grad_() for name, value in base.items()}
    gradients = torch.autograd.grad(loss(leaves), list(leaves.values()))
    for (name, value), gradient in zip(base.items(), gradients, strict=True):
        direction = rng.randn_like(value.cpu()).to(device)
        step = 1e-6 * direction
        difference = (loss(base | {name: value + step}) - loss(base | {name: value - step})) / 2e-6
        analytic = (gradient.conj() * direction).real.sum()
        assert analytic.abs() > 0, name
        torch.testing.assert_close(analytic, difference, rtol=1e-5, atol=0, msg=name)


@pytest.mark.parametrize('device', DEVICES)
def test_phantom_without_m0_gives_no_signal(device: str) -> None:
    model = mr1.PDGSignalModel(flash(N)).to(device)
    data = model(**maps(device, m0=torch.zeros(1, N, N, device=device)))[0]
    assert data.shape == (1, 1, 1, N, N) and not data.any()
    # A subsequent non-zero phantom still produces signal (zero-m0 did not poison the plan).
    assert model(**maps(device))[0].abs().max() > 0


@pytest.mark.cuda
def test_cuda_graphs_survive_inference_mode_and_model_move() -> None:
    model = mr1.PDGSignalModel(flash(N), rebuild='never')
    model.build_plan(**maps('cpu'))
    model.cuda()
    assert model.plan is not None and model.plan.device.type == 'cuda'
    with torch.inference_mode():
        _ = model(**maps('cuda'))
    t1 = torch.tensor(1.0, device='cuda', requires_grad=True)
    model(**maps('cuda', t1=t1))[0].abs().square().sum().backward()
    assert t1.grad is not None and t1.grad.abs() > 0
    # Differentiable csm also moves with model.cuda().
    csm = torch.ones((2, 1, N, N), dtype=torch.complex64, requires_grad=True)
    m_csm = mr1.PDGSignalModel(flash(N), csm=csm).cuda()
    assert m_csm.csm is not None and m_csm.csm.device.type == 'cuda'


@pytest.mark.parametrize('device', DEVICES)
def test_plan_built_in_inference_mode_supports_autograd(device: str) -> None:
    model = mr1.PDGSignalModel(flash(N), rebuild='never')
    with torch.inference_mode():
        model.build_plan(**maps(device))
    t2 = torch.tensor(0.1, device=device, requires_grad=True)
    model(**maps(device, t2=t2))[0].abs().square().sum().backward()
    assert t2.grad is not None and t2.grad.abs() > 0


@pytest.mark.parametrize('device', DEVICES)
def test_double_backward_is_rejected(device: str) -> None:
    model = mr1.PDGSignalModel(flash(N))
    m0 = disk().to(device).requires_grad_()
    t1 = torch.tensor(1.0, device=device, requires_grad=True)
    loss = model(**maps(device, m0=m0, t1=t1))[0].abs().square().sum()
    grad_m0, grad_t1 = torch.autograd.grad(loss, (m0, t1), create_graph=True)
    for grad in (grad_m0, grad_t1):
        with pytest.raises(NotImplementedError, match='custom autograd'):
            grad.sum().backward()


def test_live_trajectories_match_the_prepass() -> None:
    """The (k, τ) of every state, rebuilt from the sequence through its parents, is where the prepass put it."""
    seq = lower(tse(N))
    voxels = make_voxels(maps(), FOV)
    plan = build_plan(seq, tissues_from_maps(maps()), voxels, Pruning.none())
    kt, _, _, _ = trajectories(plan, seq, voxels)
    expected = torch.as_tensor(plan.graph['kt'])
    extent = torch.stack((*[expected[:, :3].abs().max()] * 3, expected[:, 3].abs().max()))  # one for k, one for τ
    torch.testing.assert_close(kt / extent, expected / extent, rtol=0, atol=1e-6)


def test_large_flip_angles_with_inhomogeneous_b1_do_not_wrap() -> None:
    for degrees in (360, 450):
        seq = mr1.seq.Sequence(
            [Block.from_events(pulse(math.radians(degrees), 1e-4)), Block.from_events(ADC(num_samples=4, dwell=1e-5))]
        )
        got = mr1.PDGSignalModel(seq, fov=FOV)(**maps(relative_b1=torch.tensor(0.75)))[0]
        expected = mr1.PDGSignalModel(seq, fov=FOV, pruning=Pruning.none())(**maps(relative_b1=torch.tensor(0.75)))[0]
        assert expected.abs().max() > 0
        torch.testing.assert_close(got, expected)


def test_graph_merge_preserves_emitted_signal_of_all_tissues() -> None:
    p90, p180 = pulse(math.pi / 2, 1e-4), pulse(math.pi, 1e-4)
    adc = ADC(num_samples=1, dwell=1e-5)
    seq = mr1.seq.Sequence(
        [
            Block.from_events(p90),
            Block.from_events(min_duration=10e-3),
            Block.from_events(p90),
            Block.from_events(min_duration=10e-3),
            Block.from_events(adc),
            Block.from_events(min_duration=10e-3),
            Block.from_events(p180),
            Block.from_events(min_duration=20e-3),
            Block.from_events(adc),
        ]
    )
    events = lower(seq)
    first, second = Tissue(1.0, 1.0, t2dash=0.001), Tissue(1.0, 0.005, t2dash=10.0)
    pruning = Pruning(0.01, 0.01)
    single = build_plan(events, [second], pruning=pruning)
    merged = build_plan(events, [first, second], pruning=pruning)
    assert merged.measured_count >= single.measured_count
    assert merged.measured_count >= build_plan(events, [first], pruning=pruning).measured_count


def test_point_voxel_prepass_keeps_signal_beyond_nyquist() -> None:
    # 1x1x1 voxel in 0.2 m FOV has nyquist = 2.5 cycles/m; readout runs at k = 40 cycles/m.
    grad = mr1.seq.TrapezoidGradient(amplitude=4e4, rise_time=0.0, flat_time=1e-3, fall_time=0.0, channel='x')
    seq = mr1.seq.Sequence([excitation(), Block.from_events(grad), Block.from_events(ADC(num_samples=4, dwell=1e-5))])
    got = mr1.PDGSignalModel(seq, fov=FOV, voxel_shape='point')(
        torch.ones(1, 1, 1), torch.tensor(1.0), torch.tensor(0.1)
    )[0]
    expected = mr1.PDGSignalModel(seq, fov=FOV, voxel_shape='point', pruning=Pruning.none())(
        torch.ones(1, 1, 1), torch.tensor(1.0), torch.tensor(0.1)
    )[0]
    assert expected.abs().max() > 0
    torch.testing.assert_close(got, expected)


def test_invalid_event_layouts_and_rebuild_are_rejected() -> None:
    with pytest.raises(ValueError, match='positive'):
        EventSequence(
            angle=torch.zeros(2),
            phase=torch.zeros(2),
            event_time=torch.ones(1),
            gradm=torch.zeros(1, 3),
            adc=torch.zeros(1, dtype=torch.bool),
            adc_phase=torch.zeros(1),
            event_counts=(1, 0),
        )
    with pytest.raises(ValueError, match='nonempty'):
        EventSequence(
            angle=torch.zeros(0),
            phase=torch.zeros(0),
            event_time=torch.ones(0),
            gradm=torch.zeros(0, 3),
            adc=torch.zeros(0, dtype=torch.bool),
            adc_phase=torch.zeros(0),
            event_counts=(),
        )
    with pytest.raises(ValueError, match='positive'):
        PulseShapes(torch.zeros(1), torch.zeros(1, 4), (1, 0), torch.zeros(2, 2, 4))
    empty = np.zeros(0)
    with pytest.raises(ValueError, match='nonempty'):
        build_graph(np.zeros((1, 0)), np.zeros((1, 0)), [1.0], [], empty, np.zeros((0, 3)), np.zeros(0, dtype=bool),
                    np.array([[1.0, 0.1, 0.0, 0.0]]), 0.0, 0.0, None, 0.0, [1.0, 1.0, 1.0], 'sinc')  # fmt: skip
    with pytest.raises(ValueError, match='rebuild'):
        mr1.PDGSignalModel(flash(8), rebuild='sometimes')  # type: ignore[arg-type]


def _slice_selective(flip_angle: float, thickness: float) -> mr1.seq.Sequence:
    """Get a slice-selective excitation with its rewinder and a short readout."""
    system = mr1.seq.Opts()
    rf, gz, rewinder = mr1.seq.make_sinc_pulse(
        flip_angle,
        duration=2e-3,
        slice_thickness=thickness,
        apodization=0.5,
        return_gz=True,
        system=system,
        use='excitation',
    )
    adc = mr1.seq.make_adc(4, dwell=1e-5, delay=system.adc_dead_time, system=system)
    return mr1.seq.Sequence([Block(rf=rf, gz=gz), Block(gz=rewinder), Block(adc=adc)], system=system)


def test_slice_samples_resolve_the_slice_profile() -> None:
    thickness, fov = 5e-3, SpatialDimension(0.02, 0.2, 0.2)  # a slab four slices thick
    seq = _slice_selective(math.radians(5), thickness)
    values = torch.ones(1, 1, 1), torch.tensor(1.0), torch.tensor(1.0)

    def signal(slice_samples: int, m0: torch.Tensor = values[0]) -> torch.Tensor:
        return mr1.PDGSignalModel(seq, fov=fov, slice_samples=slice_samples)(m0, *values[1:])[0].flatten()[0]

    # one position sees the pulse as at the slice center: the whole slab is excited
    assert float(signal(1).abs()) == pytest.approx(math.sin(math.radians(5)), rel=5e-3)
    # small flip angles: the slice profile integrates to the slice thickness
    assert float(signal(32).abs()) == pytest.approx(math.sin(math.radians(5)) * thickness / fov.z, rel=0.02)
    torch.testing.assert_close(signal(32), signal(64), rtol=1e-4, atol=0)
    # the same as a phantom that holds the positions as voxels, each with its share of the magnetization
    explicit = torch.linspace(1, 1 + 1e-6, 5)[:, None, None] / 5  # not constant, to be sure of five voxels
    torch.testing.assert_close(signal(5), signal(1, explicit), rtol=1e-5, atol=0)


def test_slice_samples_keep_the_layout_of_the_voxels() -> None:
    fov = SpatialDimension(0.02, 0.2, 0.2)
    csm = torch.arange(1.0, 5.0).reshape(1, 2, 2, 1).to(torch.complex64)
    maps = {'m0': torch.ones(2, 2, 1), 't1': torch.ones(()), 't2': torch.ones(())}
    voxels = make_voxels(maps, fov, csm, slice_samples=3)
    assert len(voxels) == 12 and float(voxels.nyquist[0]) == pytest.approx(6 / (2 * 0.02))
    torch.testing.assert_close(voxels.m0, torch.full((12,), 1 / 3))
    z = torch.tensor([-0.01, 0.0]).repeat_interleave(3) + torch.tensor([-1.0, 0.0, 1.0]).repeat(2) * 0.01 / 3
    torch.testing.assert_close(voxels.pos[::2, 0], z)  # symmetric within every voxel
    torch.testing.assert_close(voxels.coil[0].real, torch.arange(1.0, 5.0).reshape(2, 1, 2).expand(2, 3, 2).flatten())
    with pytest.raises(ValueError, match='slice_samples'):
        make_voxels(maps, fov, slice_samples=0)


def test_kdata_header_holds_the_times_of_the_acquisitions() -> None:
    seq = flash(N)
    seq.definitions |= {'TE': 3e-3, 'TR': 8e-3, 'Name': 'flash'}
    reverse = [Label('LIN', N - 1 - line) for line in range(N)]  # acquire the lines in reverse order
    for block, label in zip((b for b in seq if b.adc is not None), reverse, strict=True):
        block.labels = (label,)
    header = mr1.PDGSignalModel(seq).kdata(**maps()).header
    first_samples = seq.adc_times().samples.reshape(N, N)[:, 0].flip(0)  # sorted by line, as the data
    start = header.acq_info.acquisition_time_stamp[0, 0, 0, :, 0]
    dwell = header.acq_info.sample_time_us[0, 0, 0, :, 0] * 1e-6
    torch.testing.assert_close(start + dwell / 2, first_samples)
    assert header.te == [3e-3] and header.tr == [8e-3] and header.ti == [] and header.protocol_name == 'flash'


def test_readout_layout_default_filter_matches_generic_path() -> None:
    from mr2.data.acq_filters import is_image_acquisition

    from mr1.seq.layout import ReadoutLayout, _accepts

    flags = torch.tensor(
        [
            0,
            AcqFlags.ACQ_IS_NAVIGATION_DATA.value,
            AcqFlags.ACQ_IS_NOISE_MEASUREMENT.value,
            AcqFlags.ACQ_IS_PARALLEL_CALIBRATION.value,
            AcqFlags.ACQ_IS_PARALLEL_CALIBRATION_AND_IMAGING.value,
            AcqFlags.ACQ_IS_REVERSE.value,
        ]
    )
    labels = {'k1': torch.arange(len(flags)), 'flags': flags}
    assert _accepts(is_image_acquisition, labels, len(flags)) == _accepts(
        lambda a: is_image_acquisition(a), labels, len(flags)
    )
    no_flags = {'k1': torch.arange(4)}
    assert _accepts(is_image_acquisition, no_flags, 4) == _accepts(lambda a: is_image_acquisition(a), no_flags, 4)
    fast = ReadoutLayout((4,) * len(flags), labels, FOV, is_image_acquisition)
    generic = ReadoutLayout((4,) * len(flags), labels, FOV, lambda a: is_image_acquisition(a))
    assert fast.order is not None and generic.order is not None
    assert (fast.order == generic.order).all()
    assert fast.selection is not None and generic.selection is not None
    torch.testing.assert_close(fast.selection, generic.selection)
