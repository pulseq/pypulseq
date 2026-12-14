"""Tests for mr2 trajectories of sequences and gradients from trajectories."""

import math
from collections.abc import Callable

import numpy as np
import pypulseq as pp
import pytest
import torch
from mr2.data import AcqIdx, AcqInfo, KData, KHeader, KTrajectory, Rotation, SpatialDimension

import mr1
from mr1.seq import ADC, Block, Label, Opts, Sequence, make_adc, make_trapezoid
from mr1.seq.layout import ReadoutLayout
from mr1.seq.trajectory import traj_to_grad
from tests.helper import N, excitation, maps
from tests.sequences import flash, tse


@pytest.mark.parametrize('builder', [flash, tse])
def test_trajectory_matches_the_model(builder: Callable[[int], Sequence]) -> None:
    seq = builder(N)
    for block in seq:  # as read from a Pulseq 1.4 file: pulses are excitations or refocusings by their angle
        if block.rf is not None:
            block.rf.use = 'undefined'
    expected = mr1.PDGSignalModel(seq).kdata(**maps()).traj
    actual = seq.trajectory()
    for a, b in ((actual.kx, expected.kx), (actual.ky, expected.ky)):
        torch.testing.assert_close(a.float(), b.expand_as(a).float(), atol=1e-3, rtol=0)
    assert actual.shape[-3:] == (1, N, N)


def test_rotated_radial_spokes() -> None:
    system = Opts()
    gx = make_trapezoid('x', flat_area=32 / 0.2, flat_time=1e-3, system=system)
    pre = make_trapezoid('x', area=-float(gx.area) / 2, duration=1e-3, system=system)
    adc = make_adc(32, duration=1e-3, delay=float(gx.rise_time), system=system)
    seq = Sequence(system=system)
    angles = torch.arange(4) * math.pi / 4
    for spoke, angle in enumerate(angles):
        rotation = Rotation.from_matrix(_about_z(float(angle)))
        seq.append(excitation())
        seq.add_block(pre, rotation)
        seq.add_block(gx, adc, rotation, Label('LIN', spoke))
    seq.definitions['FOV'] = [0.2, 0.2, 0.005]
    traj = seq.trajectory()
    kx, ky = traj.kx[:, 0, 0, :, -1].flatten(), traj.ky[:, 0, 0, :, -1].flatten()  # last sample of each spoke
    torch.testing.assert_close(torch.atan2(ky, kx), angles.double(), atol=1e-6, rtol=0)
    del seq.definitions['FOV']
    with pytest.raises(ValueError, match='FOV definition'):
        seq.trajectory()


def _about_z(angle: float) -> torch.Tensor:
    """Rotation about z by `angle` (x toward y) in mr2's (z, y, x) order."""
    c, s = math.cos(angle), math.sin(angle)
    return torch.tensor([[1, 0, 0], [0, c, s], [0, -s, c]], dtype=torch.float64)


def test_traj_to_grad() -> None:
    k = np.cumsum(np.random.default_rng(0).normal(size=(3, 50)), axis=1)
    g, slew = traj_to_grad(torch.tensor(k), 1e-5)
    expected_g, expected_slew = pp.traj_to_grad(k, 1e-5)
    np.testing.assert_allclose(g.numpy(), expected_g)
    np.testing.assert_allclose(slew.numpy(), expected_slew)
    dwell = 1e-5
    readout = make_trapezoid('x', flat_area=N / 0.2, flat_time=N * dwell)
    seq = Sequence(
        [
            excitation(),
            Block.from_events(readout, ADC(num_samples=N, dwell=dwell, delay=readout.rise_time)),
        ]
    )
    seq.definitions['FOV'] = [0.2, 0.2, 0.005]
    gradient, _ = traj_to_grad(seq.trajectory(), dwell, SpatialDimension(0.005, 0.2, 0.2))
    torch.testing.assert_close(gradient.x, torch.full_like(gradient.x, 1 / (0.2 * dwell)), rtol=1e-6, atol=1e-3)


@pytest.mark.parametrize(
    'labels',
    [
        {},
        {'k1': torch.arange(12).flip(0)},
        {'k1': torch.arange(12) // 2, 'slice': torch.arange(12) % 2},
        {'k1': torch.arange(12) % 4, 'k2': torch.arange(12) // 4},
        {'k1': torch.tensor([2, 0, 1] * 4), 'k2': torch.arange(12) % 2, 'repetition': torch.arange(12) // 6},
        {'k1': torch.tensor([*range(8), *range(4)]), 'k2': torch.tensor([0] * 8 + [1] * 4)},  # no common k1
    ],
    ids=['unlabeled', 'reversed k1', 'slices', 'k2', 'unordered', 'ragged'],
)
def test_layout_sorts_lines_like_mr2(labels: dict[str, torch.Tensor]) -> None:
    lines, samples = 12, 5
    fov = SpatialDimension(0.005, 0.2, 0.2)
    layout = ReadoutLayout((samples,) * lines, labels, fov)
    idx = {name: value.reshape(-1, 1, 1, 1, 1) for name, value in ({'k1': torch.arange(lines)} | labels).items()}
    matrix = SpatialDimension(1, lines, samples)
    header = KHeader(recon_matrix=matrix, encoding_matrix=matrix, recon_fov=fov, encoding_fov=fov)
    header.acq_info = AcqInfo(idx=AcqIdx(**idx))
    line_number = torch.arange(lines).reshape(-1, 1, 1, 1, 1)
    zero = torch.zeros(1, 1, 1, 1, 1)
    expected = KData(header, line_number, KTrajectory(zero, zero, zero)).reshape_by_idx()
    assert layout.order is not None
    np.testing.assert_array_equal(layout.order, expected.data[:, 0, :, :, 0])
    for name in ('k1', 'k2', 'slice', 'repetition'):
        torch.testing.assert_close(
            getattr(layout.header.acq_info.idx, name), getattr(expected.header.acq_info.idx, name)
        )


def test_layout_with_different_numbers_of_lines_per_slice() -> None:
    labels = {'k1': torch.tensor([*range(8), *range(4)]), 'slice': torch.tensor([0] * 8 + [1] * 4)}
    with pytest.warns(UserWarning, match='different numbers of lines'):
        layout = ReadoutLayout((5,) * 12, labels, SpatialDimension(0.005, 0.2, 0.2))
    assert layout.order is not None
    np.testing.assert_array_equal(layout.order[:, 0, 0], np.arange(12))  # sorted by slice, then k1
    assert layout.header.acq_info.idx.slice.shape == (12, 1, 1, 1, 1)
