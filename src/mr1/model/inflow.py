"""Prescribed longitudinal magnetization input to well-mixed compartments."""

from __future__ import annotations

import itertools
from dataclasses import dataclass

import torch


@dataclass(frozen=True)
class LongitudinalInput:
    """Piecewise-linear input rate, independent of the current magnetization.

    ``times`` is a finite, strictly increasing vector [s] relative to the first
    simulated RF center. ``values`` has shape ``(knots, *map_shape)`` and units
    of magnetization per second (density per second in density mode). It must
    broadcast to the existing parameter grid. Endpoint values are held outside
    the knot range; one knot gives a constant input. Use zero endpoints for a
    finite bolus. Incoming spins have longitudinal magnetization only.

    For a well-mixed compartment, a typical input is ``flow / volume`` [1/s]
    times arterial concentration times polarization times the conversion to
    magnetization. The matching washout is a positive exchange diagonal entry.
    This object prescribes polarized magnetization, not concentration transport,
    thermal recovery, or spatial advection. Values may be signed. Tensor values
    and times remain differentiable within the fixed ordering of knots/events.
    """

    times: torch.Tensor
    values: torch.Tensor

    def __post_init__(self) -> None:
        """Validate the tabulated rate."""
        if self.times.ndim != 1 or not len(self.times):
            raise ValueError('Input times must be a nonempty vector')
        if self.values.ndim < 1 or self.values.shape[0] != len(self.times):
            raise ValueError('Input values need one leading entry per time')
        if self.times.is_complex() or self.values.is_complex():
            raise ValueError('Longitudinal input must be real')
        if not bool(torch.isfinite(self.times).all() and torch.isfinite(self.values).all()):
            raise ValueError('Input times and values must be finite')
        if not bool((self.times[1:] > self.times[:-1]).all()):
            raise ValueError('Input times must be strictly increasing')

    def integrate(self, generator: torch.Tensor, duration: torch.Tensor) -> torch.Tensor:
        """Integrate input under a constant generator between successive RF centers.

        The flattened values are ``(knots, pools * spatial)``; ``generator`` is
        ``(spatial, pools, pools)``. Return additions ``(intervals, voxels)``.
        Split at each knot and use an augmented matrix exponential, including
        the linear slope exactly. No inverse of the possibly singular generator
        is needed. The last repetition has no following RF and is omitted.
        """
        spatial, pools, _ = generator.shape
        times = self.times.to(device=generator.device, dtype=generator.dtype)
        values = self.values.to(generator).reshape(len(times), pools, spatial).transpose(1, 2)
        ends = duration[:-1].to(generator).cumsum(0)
        starts = ends - duration[:-1].to(generator)
        additions = []
        for start, end in zip(starts, ends, strict=True):
            inside = times[(times.detach() > start.detach()) & (times.detach() < end.detach())]
            edges = torch.cat((start[None], inside, end[None]))
            added = generator.new_zeros(spatial, pools)
            for left, right in itertools.pairwise(edges):
                middle = ((left + right) / 2).detach()
                index = int(torch.searchsorted(times.detach(), middle, right=True)) - 1
                if index < 0 or index >= len(times) - 1:
                    value = values[0 if index < 0 else -1]
                    slope = torch.zeros_like(value)
                else:
                    slope = (values[index + 1] - values[index]) / (times[index + 1] - times[index])
                    value = values[index] + slope * (left - times[index])
                # Auxiliary states (1, elapsed time) generate value + slope * elapsed.
                top = torch.cat((generator, value[..., None], slope[..., None]), -1)
                bottom = generator.new_zeros(spatial, 2, pools + 2)
                bottom[:, 1, pools] = 1
                propagator = torch.linalg.matrix_exp(torch.cat((top, bottom), 1) * (right - left))
                added = (propagator[:, :pools, :pools] @ added[..., None])[..., 0] + propagator[:, :pools, pools]
            additions.append(added.T.reshape(-1))
        return torch.stack(additions) if additions else generator.new_empty((0, pools * spatial))
