"""Joint M0 and T2 precision from one complex FID, with independent Gaussian noise per quadrature."""

import math

import torch

from mr1 import PDGSignalModel
from mr1.seq import Sequence, make_adc, make_block_pulse


def main() -> None:
    """Compare local uncertainty for two acquisition windows with the same sample count."""
    parameters = torch.tensor([1.0, 0.080], dtype=torch.float64)  # M0, T2 in seconds
    noise_sd = 0.01  # signal units, per real or imaginary sample
    for dwell in (0.001, 0.010):
        sequence = Sequence()
        sequence.add_block(make_block_pulse(math.pi / 6, duration=100e-6, use='excitation'))
        sequence.add_block(make_adc(8, dwell=dwell))
        sequence.definitions['FOV'] = [0.01] * 3
        model = PDGSignalModel(sequence, voxel_shape='point')

        def quadratures(theta: torch.Tensor, model: PDGSignalModel = model) -> torch.Tensor:
            m0, t2 = theta.unbind()
            signal = model(m0.reshape(1, 1, 1), theta.new_tensor(1.0), t2, t2dash=theta.new_tensor(1e8))[0]
            return torch.view_as_real(signal).flatten()

        model.build_plan(parameters[:1].reshape(1, 1, 1), parameters.new_tensor(1.0), parameters[1])
        jacobian = torch.autograd.functional.jacobian(quadratures, parameters)
        fisher = jacobian.T @ jacobian / noise_sd**2
        sd = torch.linalg.cholesky(fisher).cholesky_inverse().diagonal().sqrt()
        print(f'{8 * dwell * 1000:g} ms window: SD bounds M0 {sd[0]:.4f}, T2 {1000 * sd[1]:.2f} ms')


if __name__ == '__main__':
    main()
