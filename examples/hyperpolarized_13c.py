"""Simulate and reconstruct synthetic pyruvate and lactate volumes.

    python -m examples.hyperpolarized_13c --frames 2 --iterations 5

Save signal curves and a central slice at peak lactate as a PNG.
"""

import argparse
import math
from pathlib import Path

import matplotlib.pyplot as plt
import torch
from mr2.algorithms.optimizers import pdhg
from mr2.algorithms.reconstruction import DirectReconstruction, RegularizedIterativeSENSEReconstruction
from mr2.data import DcfData, KTrajectory, SpatialDimension
from mr2.operators import (
    FiniteDifferenceOp,
    FourierOp,
    IdentityOp,
    LinearOperatorMatrix,
    ProximableFunctionalSeparableSum,
    RearrangeOp,
    ZeroOp,
)
from mr2.operators.functionals import L2NormSquared, L21Norm

import mr1
from examples.spsp_spiral_13c import GOLDEN_ANGLE, LACTATE, PYRUVATE, spsp_spiral_13c

MATRIX = SpatialDimension(8, 32, 32)
FOV = SpatialDimension(0.05, 0.12, 0.12)


def phantom_grid():
    z, y, x = torch.meshgrid(*[(torch.arange(n) - n // 2) / n for n in MATRIX.zyx], indexing='ij')
    radius = torch.sqrt((x / 0.40) ** 2 + (y / 0.43) ** 2 + (z / 0.48) ** 2)
    return z, y, x, radius


def phantom():
    """Two regions with different initial pyruvate concentrations and conversion rates."""
    z, y, x, radius = phantom_grid()
    support = ((1 - radius) / 0.15).clamp(0, 1)
    left = torch.exp(-((x + 0.16 - 0.12 * z) ** 2 / 0.018 + (y + 0.10) ** 2 / 0.018 + (z + 0.12) ** 2 / 0.065))
    right = torch.exp(-((x - 0.16) ** 2 / 0.022 + (y - 0.12 + 0.10 * z) ** 2 / 0.022 + (z - 0.14) ** 2 / 0.045))
    density = support * (0.18 + 0.90 * left + 0.65 * right + 0.12 * (x + 0.5))
    return mr1.SimPhantom.from_pools(
        {
            'pyruvate': mr1.Pool(
                initial=density, t1=40 + 10 * x + 5 * torch.cos(2 * torch.pi * y) + 2 * z, t2=0.2, t2dash=0.05
            ),
            'lactate': mr1.Pool(
                t1=27 + 4 * torch.sin(2 * torch.pi * x) - 3 * y + 2 * z,
                t2=0.2,
                t2dash=0.05,
                chemical_shift=LACTATE.frequency_offset,
            ),
        },
        fov=FOV,
        exchange={('pyruvate', 'lactate'): 0.003 + 0.04 * left + 0.018 * right},
        b0=12 * x + 5 * y + 3 * right - 2 * left + 4 * z,
        relative_b1=1 + 0.20 * x - 0.10 * y + 0.05 * torch.cos(2 * torch.pi * y) + 0.08 * z,
        voxel_shape='point',
    )


def simulate(frames, device='cpu'):
    """Match the longitudinal depletion of one 20° excitation per volume."""
    angle = math.acos(math.cos(math.radians(20)) ** (1 / MATRIX.z))
    sequence = spsp_spiral_13c(
        n_repetitions=frames,
        n_partitions=MATRIX.z,
        fov=FOV.x,
        n_readout=MATRIX.x,
        slice_thickness=FOV.z,
        rotation_increment=GOLDEN_ANGLE,
        rf_amplitude_scale=math.degrees(angle) / PYRUVATE.flip_angle,
    )
    model = mr1.PDGSignalModel(sequence, voxel_shape='point', pruning=mr1.pdg.Pruning(merge_tolerance=1e-3))
    kd = model.kdata(**phantom().to(device).maps())
    kd.header.recon_matrix = kd.header.encoding_matrix = MATRIX
    return kd


def reconstruct(kd):
    """Reconstruct each volume with density compensation and regularized CG."""
    # Rotating an arm preserves its Voronoi weights.
    arm = KTrajectory(kz=kd.traj.kz.new_zeros(1, 1, 1, 1, 1), ky=kd.traj.ky[:1, :, :1], kx=kd.traj.kx[:1, :, :1])
    dcf = DcfData.from_traj_voronoi(arm.cpu()).to(kd.data.device)
    direct = DirectReconstruction(kd, csm=None, dcf=dcf)
    cg = RegularizedIterativeSENSEReconstruction(kd, csm=None, dcf=dcf, n_iterations=64, regularization_weight=0.1)
    return direct(kd).data, cg(kd).data


def tgv(kd, initial, iterations):
    """Apply spatiotemporal TGV independently to each metabolite."""
    data = kd.data.unflatten(0, (2, -1))
    x = initial.unflatten(0, (2, -1))
    kz, ky, kx = kd.traj.as_tensor().unflatten(1, (2, -1))
    fourier = FourierOp(MATRIX, MATRIX, KTrajectory(kz=kz, ky=ky, kx=kx)).to(x.device)

    # Free boundaries in time, z, y and x.
    dims = (-5, -3, -2, -1)
    scales = x.real.new_tensor([4.0, 0.6, 1.0, 1.0])
    edges = x.real.new_ones((4, 1, *x.shape[1:]))
    for component, dim in zip(edges, dims, strict=True):
        component.select(dim, -1).zero_()
    mask = edges * IdentityOp()
    difference = FiniteDifferenceOp(dim=dims, mode='forward').to(x.device)
    weights = edges * scales.view(4, *([1] * x.ndim))
    gradient = weights * difference
    symmetrize = 0.5 * (IdentityOp() + RearrangeOp('i j ... -> j i ...'))
    symmetric = symmetrize @ (weights.unsqueeze(1) * difference)

    operator = LinearOperatorMatrix(((fourier, ZeroOp()), (gradient, -mask), (ZeroOp(), symmetric)))
    objective = ProximableFunctionalSeparableSum(
        L2NormSquared(target=data), L21Norm(weight=0.3, group_dim=0), L21Norm(weight=0.6, group_dim=(0, 1))
    ).to(x.device)
    a = 1.1 * float(fourier.operator_norm(torch.randn_like(x), dim=(-3, -2, -1)).amax())
    d2 = 4 * float(scales.square().sum())
    step = 0.95 / math.sqrt(max(a * a + 2 * d2, 2 + d2))
    image, _ = pdhg(
        f=objective,
        g=None,
        operator=operator,
        initial_values=(x, gradient(x)[0]),
        primal_stepsize=step,
        dual_stepsize=step,
        max_iterations=iterations,
        tolerance=0,
    )
    return image.squeeze(2)


def plot(times, direct, cg, result, path):
    images = torch.stack((direct.reshape_as(result), cg.reshape_as(result), result)).abs().cpu()
    times = times.cpu().mean(-1).numpy()
    mask = phantom_grid()[-1] < 1
    signal = images[2, :, :, mask].mean(-1)
    peak = int(signal[1].argmax())

    fig = plt.figure(figsize=(9, 8), layout='constrained')
    grid = fig.add_gridspec(3, 3)
    curves = fig.add_subplot(grid[0, :])
    for i, name in enumerate(('Pyruvate', 'Lactate')):
        curves.plot(times[i], signal[i].numpy(), label=name)
        slices = images[:, i, peak, MATRIX.z // 2]
        for j, method in enumerate(('DCF', 'CG', 'TGV')):
            ax = fig.add_subplot(grid[i + 1, j])
            ax.imshow(slices[j].numpy(), cmap='inferno', vmin=0, vmax=float(slices.max()), interpolation='nearest')
            ax.set(xticks=[], yticks=[])
            if i == 0:
                ax.set_title(method)
            if j == 0:
                ax.set_ylabel(f'{name} · {times[i, peak]:.1f} s')
    curves.axvline(times[1, peak], color='0.6', linestyle=':')
    curves.set(title='Mean TGV signal in the phantom', xlabel='Time (s)', ylabel='Magnitude (a.u.)')
    curves.legend()
    fig.supxlabel('Central slice at peak lactate · shared intensity scale within each row', fontsize=10)
    fig.savefig(path, dpi=160)
    plt.close(fig)


@torch.no_grad()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--frames', type=int, default=60)
    parser.add_argument('--iterations', type=int, default=200)
    parser.add_argument('--device', choices=('cpu', 'cuda'), default='cpu')
    parser.add_argument('--out', type=Path, default=Path('hyperpolarized_13c.png'))
    args = parser.parse_args()
    torch.manual_seed(42)
    print('Simulating the two exchanging pools')
    kd = simulate(args.frames, args.device)
    noise = mr1.ReceiverNoise(power_spectral_density=0.8**2 / 1e5, bandwidth=1e5)
    kd.data = noise(kd.data)
    print('Reconstructing DCF and CG')
    direct, cg = reconstruct(kd)
    print('Reconstructing spatial and temporal TGV')
    result = tgv(kd, cg, args.iterations)
    times = kd.header.acq_info.acquisition_time_stamp.reshape(2, args.frames, MATRIX.z)
    plot(times, direct, cg, result, args.out)
    print(f'Saved {args.out}')


if __name__ == '__main__':
    main()
