"""Readout: the signal of all (measured state, ADC sample) pairs, summed over voxels, and its adjoint.

The weight of a pair in a voxel is ``scale · exp(-decay · rates) · exp(-2πi phase)`` with
``decay · rates = |τ| R2' + t R2 + b D`` and ``phase = τ B0 + k · pos + t · shift`` (plus motion), with the
time ``t`` since the pulse and the chemical shift of the voxel. It is
recomputed in the forward and in the backward pass, block by block: a block is a range of measured
states times a range of their ADC samples, so that all its tensors are `(states, samples, …)`.

Every sum is a reduction over the last axis of a broadcast expression. `torch.compile` fuses such
reductions with the weights and with each other when their results are stacked, so nothing of
size pairs × voxels is stored (except the gradient of the weighted values with several coils, and
the phase of moving voxels). Complex values are pairs of real tensors.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import torch

from mr1._func import PerSample, jvp, per_sample
from mr1.pdg.data import Voxels

if TYPE_CHECKING:
    from mr1.pdg.graph import ExecutionPlan

BLOCK_ELEMENTS = 2**27
"""Largest number of (pair, voxel) weights of a block."""
COIL_CHUNK = 8
"""Coils that a kernel call handles. The sums over this many coils still compile into one kernel that
computes every weight once; with many more, the compiler splits them and stores the weights."""


@dataclass(frozen=True)
class Pairs:
    """Trajectory of the readout pairs (measured state, ADC sample of its repetition), grouped by state."""

    tau: torch.Tensor
    """Dephasing time of the state at the sample [s], `(pairs,)`."""
    k: torch.Tensor
    """Position of the state in k-space (z, y, x) at the sample [cycles/m], `(pairs, 3)`."""
    time: torch.Tensor
    """Time since the pulse [s], `(pairs,)`."""
    b: torch.Tensor
    """Diffusion weighting since the pulse [s/m²], `(pairs,)`."""
    scale: torch.Tensor
    """Intra-voxel dephasing at ``k``, `(pairs,)`."""


def weights(
    phase: torch.Tensor,
    decay: torch.Tensor,
    voxel_phase: torch.Tensor,
    voxel_decay: torch.Tensor,
    motion: torch.Tensor | None,
    active: torch.Tensor | None = None,
) -> tuple[torch.Tensor, torch.Tensor]:
    """Get the readout weights without their scale, real and imaginary.

    The rows of the pair properties must broadcast against the rows of the voxel properties, which
    sets the layout of the result.

    Parameters
    ----------
    phase
        τ [s], k (z, y, x) [cycles/m] and time since the pulse [s] of the pairs, `(5, ...)`.
    decay
        |τ| [s], time since the pulse [s] and diffusion weighting [s/m²] of the pairs, `(3, ...)`.
    voxel_phase
        B0 [Hz], position (z, y, x) [m] and chemical shift [Hz] of the voxels, `(5, ...)`.
    voxel_decay
        R2', R2 [1/s] and D [m²/s] of the voxels, `(3, ...)`.
    motion
        Phase of moving voxels for every pair [cycles], in the layout of the result, or None.
    active
        Which packets are in the slab at each sample, in the same layout as the phase.
    """
    # The products are spelled out so that the compiler fuses them with the sums that use the weights.
    cycles = (
        phase[0] * voxel_phase[0]
        + phase[1] * voxel_phase[1]
        + phase[2] * voxel_phase[2]
        + phase[3] * voxel_phase[3]
        + phase[4] * voxel_phase[4]
    )
    if motion is not None:
        cycles = cycles + motion
    angle = (-2 * math.pi) * cycles
    attenuation = decay[0] * voxel_decay[0]
    for i in range(1, voxel_decay.shape[0]):
        attenuation = attenuation + decay[i] * voxel_decay[i]
    magnitude = torch.exp(-attenuation)
    if active is not None:
        magnitude = torch.where(active, magnitude, 0.0)
    return magnitude * torch.cos(angle), magnitude * torch.sin(angle)


@torch.compile(dynamic=True)
def measure_block(
    x_re: torch.Tensor,
    x_im: torch.Tensor,
    phase: torch.Tensor,
    decay: torch.Tensor,
    scale: torch.Tensor,
    voxel_phase: torch.Tensor,
    voxel_decay: torch.Tensor,
    coil_re: torch.Tensor,
    coil_im: torch.Tensor,
    motion: torch.Tensor | None,
    active: torch.Tensor | None = None,
) -> torch.Tensor:
    """Get the signal of the pairs of a block, `(2, states, samples, coils)` (real, imaginary).

    Parameters
    ----------
    x_re, x_im
        Values of the measured states of the block, `(states, voxels)`.
    phase, decay, voxel_phase, voxel_decay
        As in `weights`.
    scale
        Intra-voxel dephasing of every pair, `(states, samples)`.
    coil_re, coil_im
        Receive sensitivity times m0 of every voxel, `(voxels, coils)`.
    motion
        Phase of moving voxels for every pair [cycles], `(states, samples, voxels)`, or None.
    active
        Packet visibility at each sample, or None for all voxels.
    """
    w_re, w_im = weights(
        phase.movedim(2, 0)[..., None], decay.movedim(2, 0)[..., None], voxel_phase, voxel_decay, motion, active
    )
    x_re, x_im = x_re[:, None], x_im[:, None]
    y_re = scale[:, :, None] * (x_re * w_re - x_im * w_im)
    y_im = scale[:, :, None] * (x_re * w_im + x_im * w_re)
    # A loop over the coils: the compiler turns all these sums into one kernel that computes every
    # weight once, whatever the number of coils (a broadcast over a coil axis does not).
    coils = range(coil_re.shape[1])
    signal_re = [(y_re * coil_re[:, c] - y_im * coil_im[:, c]).sum(2) for c in coils]
    signal_im = [(y_re * coil_im[:, c] + y_im * coil_re[:, c]).sum(2) for c in coils]
    return torch.stack((torch.stack(signal_re, dim=2), torch.stack(signal_im, dim=2)))


@torch.compile(dynamic=True)
def adjoint_voxels(
    g_re: torch.Tensor,
    g_im: torch.Tensor,
    x_re: torch.Tensor,
    x_im: torch.Tensor,
    phase: torch.Tensor,
    decay: torch.Tensor,
    scale: torch.Tensor,
    voxel_phase: torch.Tensor,
    voxel_decay: torch.Tensor,
    coil_re: torch.Tensor,
    coil_im: torch.Tensor,
    motion: torch.Tensor | None,
    active: torch.Tensor | None = None,
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor | None]:
    """Gradients of `measure_block` per state and voxel: sums over the samples, on `(states, voxels, samples)`.

    Parameters
    ----------
    g_re, g_im
        Gradient of the signal of the pairs, `(states, samples, coils)`.
    x_re, x_im, phase, decay, scale, voxel_phase, voxel_decay, coil_re, coil_im, motion, active
        As in `measure_block`.

    Returns
    -------
        Stacked `(10, states, voxels)`: the gradients of ``x_re``, ``x_im``, the three rows of
        ``voxel_decay`` and the five rows of ``voxel_phase``. The gradients of ``coil_re`` and ``coil_im``
        per state, `(2, states, voxels, coils)`. The gradient of ``motion`` `(states, voxels, samples)`, or None.
    """
    moved = None if motion is None else motion.transpose(1, 2)
    w_re, w_im = weights(
        phase.movedim(2, 0)[:, :, None],
        decay.movedim(2, 0)[:, :, None],
        voxel_phase[:, :, None],
        voxel_decay[:, :, None],
        moved,
        None if active is None else active.transpose(1, 2),
    )
    # The gradient of a value for every sample is a = scale · signal gradient · conj(coil) · conj(weight);
    # the gradients of the logarithm of the weight's magnitude and of its phase [cycles] follow from conj(value) · a.
    coils = range(coil_re.shape[1])
    y_re, y_im = torch.zeros_like(w_re), torch.zeros_like(w_re)
    for c in coils:
        y_re = y_re + g_re[:, None, :, c] * coil_re[:, c, None] + g_im[:, None, :, c] * coil_im[:, c, None]
        y_im = y_im + g_im[:, None, :, c] * coil_re[:, c, None] - g_re[:, None, :, c] * coil_im[:, c, None]
    a_re = scale[:, None] * (y_re * w_re + y_im * w_im)
    a_im = scale[:, None] * (y_im * w_re - y_re * w_im)
    log_gradient = x_re[:, :, None] * a_re + x_im[:, :, None] * a_im
    cycles_gradient = (-2 * math.pi) * (x_re[:, :, None] * a_im - x_im[:, :, None] * a_re)
    rows = [a_re.sum(2), a_im.sum(2)]
    rows += [-(log_gradient * decay[:, None, :, i]).sum(2) for i in range(voxel_decay.shape[0])]
    rows += [(cycles_gradient * phase[:, None, :, i]).sum(2) for i in range(5)]
    v_re = scale[:, None] * (x_re[:, :, None] * w_re - x_im[:, :, None] * w_im)
    v_im = scale[:, None] * (x_re[:, :, None] * w_im + x_im[:, :, None] * w_re)
    coil_gradient_re = [(v_re * g_re[:, None, :, c] + v_im * g_im[:, None, :, c]).sum(2) for c in coils]
    coil_gradient_im = [(v_re * g_im[:, None, :, c] - v_im * g_re[:, None, :, c]).sum(2) for c in coils]
    coil_gradient = torch.stack((torch.stack(coil_gradient_re, dim=2), torch.stack(coil_gradient_im, dim=2)))
    return torch.stack(rows), coil_gradient, None if motion is None else cycles_gradient


@torch.compile(dynamic=True)
def adjoint_pairs(
    g_re: torch.Tensor,
    g_im: torch.Tensor,
    x_re: torch.Tensor,
    x_im: torch.Tensor,
    phase: torch.Tensor,
    decay: torch.Tensor,
    scale: torch.Tensor,
    voxel_phase: torch.Tensor,
    voxel_decay: torch.Tensor,
    coil_re: torch.Tensor,
    coil_im: torch.Tensor,
    motion: torch.Tensor | None,
    active: torch.Tensor | None = None,
) -> torch.Tensor:
    """Gradients of `measure_block` per pair: sums over the voxels, on `(states, samples, voxels)`.

    Parameters
    ----------
    g_re, g_im, x_re, x_im, phase, decay, scale, voxel_phase, voxel_decay, coil_re, coil_im, motion, active
        As in `adjoint_voxels`.

    Returns
    -------
        Stacked `(9, states, samples)`: the gradients of ``scale``, the three columns of ``decay`` and the
        five columns of ``phase``.
    """
    w_re, w_im = weights(
        phase.movedim(2, 0)[..., None], decay.movedim(2, 0)[..., None], voxel_phase, voxel_decay, motion, active
    )
    y_re, y_im = torch.zeros_like(w_re), torch.zeros_like(w_re)
    for c in range(coil_re.shape[1]):
        y_re = y_re + g_re[:, :, c, None] * coil_re[:, c] + g_im[:, :, c, None] * coil_im[:, c]
        y_im = y_im + g_im[:, :, c, None] * coil_re[:, c] - g_re[:, :, c, None] * coil_im[:, c]
    v_re, v_im = x_re[:, None] * w_re - x_im[:, None] * w_im, x_re[:, None] * w_im + x_im[:, None] * w_re
    pair_log = v_re * y_re + v_im * y_im  # without the scale
    pair_cycles = (-2 * math.pi) * scale[:, :, None] * (v_re * y_im - v_im * y_re)
    pairs = [pair_log.sum(2)]
    pairs += [-(scale[:, :, None] * pair_log * voxel_decay[i]).sum(2) for i in range(voxel_decay.shape[0])]
    pairs += [(pair_cycles * voxel_phase[i]).sum(2) for i in range(5)]
    return torch.stack(pairs)


def blocks(plan: ExecutionPlan, voxel_count: int) -> list[tuple[int, int, int, int]]:
    """Split the readout pairs into blocks ``(first row, rows, first pair, samples)`` of bounded size.

    A block holds the pairs of ``rows`` measured states with ``samples`` ADC samples each, or a
    range of the samples of one state if a single state exceeds the size.
    """
    limit = max(1, BLOCK_ELEMENTS // max(1, voxel_count))
    result: list[tuple[int, int, int, int]] = []
    for first_row, rows, first_pair, samples in plan.readout_runs:
        if samples > limit:
            result.extend(
                (first_row + row, 1, first_pair + row * samples + lo, min(limit, samples - lo))
                for row in range(rows)
                for lo in range(0, samples, limit)
            )
        else:
            step = limit // samples
            result.extend(
                (first_row + lo, min(step, rows - lo), first_pair + lo * samples, samples)
                for lo in range(0, rows, step)
            )
    return result


def _active(limits: torch.Tensor | None, sample: torch.Tensor, rows: int) -> torch.Tensor | None:
    """Apply the half-open packet lifetimes only to this block of readout pairs."""
    if limits is None:
        return None
    index = sample.reshape(rows, -1, 1)
    return (limits[0] <= index) & (index < limits[1])


def signal(
    plan: ExecutionPlan,
    measured_re: torch.Tensor,
    measured_im: torch.Tensor,
    phase: torch.Tensor,
    decay: torch.Tensor,
    scale: torch.Tensor,
    voxel_phase: torch.Tensor,
    voxel_decay: torch.Tensor,
    coil_re: torch.Tensor,
    coil_im: torch.Tensor,
    motion: torch.Tensor | None,
    sample_limits: torch.Tensor | None = None,
) -> tuple[torch.Tensor, torch.Tensor]:
    """Get the signal of every ADC sample and coil, `(samples, coils)` real and imaginary.

    Parameters
    ----------
    plan
        The execution plan.
    measured_re, measured_im
        Values of the measured states, `(measured states, voxels)`.
    phase, decay, scale
        τ, k and time `(pairs, 5)`, decay exponents `(pairs, 3)` and dephasing `(pairs,)`, see `measure_block`.
    voxel_phase, voxel_decay
        Voxel properties, see `weights`.
    coil_re, coil_im
        Receive sensitivity times m0 of every voxel, `(voxels, coils)`.
    motion
        Phase of moving voxels at every ADC sample [cycles], `(samples, voxels)`, or None.
    sample_limits
        First included and first excluded ADC sample per packet, `(2, voxels)`, or None.
    """
    chunks = [coil_re.new_zeros((2, len(plan.adc_event), 0))]
    for coils in range(0, coil_re.shape[1], COIL_CHUNK):
        chunk = slice(coils, coils + COIL_CHUNK)
        # Summed without writing in place, for forward-mode autograd and `torch.vmap`.
        total = coil_re.new_zeros((2, len(plan.adc_event), coil_re[:, chunk].shape[1]))
        for first_row, rows, first_pair, samples in blocks(plan, coil_re.shape[0]):
            pairs = slice(first_pair, first_pair + rows * samples)
            sample = plan.pair_sample[pairs]
            block = measure_block(
                measured_re[first_row : first_row + rows],
                measured_im[first_row : first_row + rows],
                phase[pairs].unflatten(0, (rows, samples)),
                decay[pairs].unflatten(0, (rows, samples)),
                scale[pairs].unflatten(0, (rows, samples)),
                voxel_phase,
                voxel_decay,
                coil_re[:, chunk],
                coil_im[:, chunk],
                None if motion is None else motion[sample].unflatten(0, (rows, samples)),
                _active(sample_limits, sample, rows),
            )
            total = total.index_add(1, sample, block.flatten(1, 2))
        chunks.append(total)
    result = torch.cat(chunks, dim=2)
    return result[0], result[1]


def gradients(
    by_voxels: bool,
    by_pairs: bool,
    plan: ExecutionPlan,
    signal_re: torch.Tensor,
    signal_im: torch.Tensor,
    measured_re: torch.Tensor,
    measured_im: torch.Tensor,
    phase: torch.Tensor,
    decay: torch.Tensor,
    scale: torch.Tensor,
    voxel_phase: torch.Tensor,
    voxel_decay: torch.Tensor,
    coil_re: torch.Tensor,
    coil_im: torch.Tensor,
    motion: torch.Tensor | None,
    sample_limits: torch.Tensor | None = None,
) -> tuple[torch.Tensor, ...]:
    """Get the gradients of the tensors of `signal` from the gradient of the signal.

    Parameters
    ----------
    by_voxels
        Compute the gradients per state and voxel: of the values, the voxel properties, the coils and the motion.
    by_pairs
        Compute the gradients per pair: of ``phase``, ``decay`` and ``scale``.
    plan
        The execution plan.
    signal_re, signal_im
        Gradient of the signal, `(samples, coils)`.
    measured_re, measured_im, phase, decay, scale, voxel_phase, voxel_decay, coil_re, coil_im, motion, sample_limits
        As in `signal`.

    Returns
    -------
        The gradients in the order of the tensors of `signal`; that of ``motion`` only if it is given.
        Gradients that were not computed are zero.
    """
    seed_re, seed_im = torch.zeros_like(measured_re), torch.zeros_like(measured_im)
    pair_gradient = torch.zeros((6 + decay.shape[-1], len(plan.pair_sample)), dtype=scale.dtype, device=scale.device)
    voxel_gradient = torch.zeros((5 + decay.shape[-1], coil_re.shape[0]), dtype=scale.dtype, device=scale.device)
    coil_gradient = torch.zeros((2, *coil_re.shape), dtype=scale.dtype, device=scale.device)
    motion_gradient = None if motion is None else torch.zeros_like(motion)
    for first_row, rows, first_pair, samples in blocks(plan, coil_re.shape[0]):
        pairs = slice(first_pair, first_pair + rows * samples)
        sample = plan.pair_sample[pairs]
        for coils in range(0, coil_re.shape[1], COIL_CHUNK):
            chunk = slice(coils, coils + COIL_CHUNK)
            arguments = (
                signal_re[sample][:, chunk].unflatten(0, (rows, samples)),
                signal_im[sample][:, chunk].unflatten(0, (rows, samples)),
                measured_re[first_row : first_row + rows],
                measured_im[first_row : first_row + rows],
                phase[pairs].unflatten(0, (rows, samples)),
                decay[pairs].unflatten(0, (rows, samples)),
                scale[pairs].unflatten(0, (rows, samples)),
                voxel_phase,
                voxel_decay,
                coil_re[:, chunk],
                coil_im[:, chunk],
                None if motion is None else motion[sample].unflatten(0, (rows, samples)),
                _active(sample_limits, sample, rows),
            )
            if by_voxels:
                by_voxel, by_coil, moved = adjoint_voxels(*arguments)
                seed_re[first_row : first_row + rows] += by_voxel[0]
                seed_im[first_row : first_row + rows] += by_voxel[1]
                voxel_gradient += by_voxel[2:].sum(1)
                coil_gradient[:, :, chunk] += by_coil.sum(1)
                if motion_gradient is not None and moved is not None:
                    motion_gradient.index_add_(0, sample, moved.transpose(1, 2).flatten(0, 1))
            if by_pairs:
                pair_gradient[:, pairs] += adjoint_pairs(*arguments).flatten(1)
    return (
        seed_re,
        seed_im,
        pair_gradient[1 + decay.shape[-1] :].T,
        pair_gradient[1 : 1 + decay.shape[-1]].T,
        pair_gradient[0],
        voxel_gradient[decay.shape[-1] :],
        voxel_gradient[: decay.shape[-1]],
        coil_gradient[0],
        coil_gradient[1],
        *(() if motion_gradient is None else (motion_gradient,)),
    )


class Readout(torch.autograd.Function):
    """The readout (`signal`) with its hand-written adjoint (`gradients`), which recomputes the weights block by block.

    Works with `torch.func`. The backward pass runs once per sample for batched gradients
    (`torch.func.jacrev`) and cannot be differentiated again. Forward mode (`torch.func.jvp`)
    differentiates `signal`, to any order.
    """

    @staticmethod
    def forward(plan: ExecutionPlan, *tensors: torch.Tensor | None) -> tuple[torch.Tensor, torch.Tensor]:
        """Get the signal of every ADC sample and coil, `(samples, coils)` real and imaginary, see `signal`."""
        # The kernels must not see tensors that require gradients.
        return signal(plan, *(None if x is None else x.detach() for x in tensors))  # ty: ignore[invalid-argument-type]

    @staticmethod
    def setup_context(ctx: Any, inputs: tuple[Any, ...], output: tuple[torch.Tensor, ...]) -> None:  # noqa: ARG004
        """Keep the arguments for the backward and the forward-mode pass."""
        ctx.plan, *tensors = inputs
        ctx.save_for_backward(*tensors)
        ctx.save_for_forward(*tensors)

    @staticmethod
    def backward(ctx: Any, *signal_gradients: Any) -> tuple[torch.Tensor | None, ...]:
        """Get the gradients of the arguments of `forward` from the gradient of the signal."""
        plan = ctx.plan
        # Autograd says which gradients it needs: those per state and voxel (values, voxels, coils, motion)
        # and those per pair (trajectory) come from different kernels.
        by_voxels = any(ctx.needs_input_grad[i] for i in (1, 2, 6, 7, 8, 9, 10))
        by_pairs = any(ctx.needs_input_grad[3:6])

        def adjoint(*tensors: Any) -> tuple[torch.Tensor, ...]:
            # The kernels must not see tensors that require gradients.
            detached = (None if x is None else x.detach() for x in tensors)
            return gradients(by_voxels, by_pairs, plan, *detached)  # ty: ignore[invalid-argument-type]

        result = PerSample.apply(adjoint, *signal_gradients, *ctx.saved_tensors)
        return (None, *result) + (None,) * (len(ctx.saved_tensors) - len(result))

    @staticmethod
    def vmap(info: Any, in_dims: tuple[int | None, ...], *arguments: Any) -> Any:
        """Run the readout once per sample."""
        return per_sample(Readout.apply, info.batch_size, in_dims, *arguments)

    @staticmethod
    def jvp(ctx: Any, *_: Any) -> tuple[torch.Tensor, ...]:
        """Get the tangent of the signal by forward-mode autograd through `signal`."""
        return jvp(lambda *tensors: signal(ctx.plan, *tensors), ctx.saved_tensors)


def measure(
    plan: ExecutionPlan,
    pairs: Pairs,
    voxels: Voxels,
    measured_re: torch.Tensor,
    measured_im: torch.Tensor,
    motion: torch.Tensor | None = None,
    sample_limits: torch.Tensor | None = None,
) -> torch.Tensor:
    """Get the signal of every ADC sample and coil before the receiver phase, complex `(samples, coils)`.

    Parameters
    ----------
    plan
        The execution plan.
    pairs
        Trajectory of the readout pairs.
    voxels
        The voxels; their dtype sets the precision.
    measured_re, measured_im
        Values of the measured states right after their pulse, `(measured states, voxels)`.
    motion
        Phase of moving voxels at every ADC sample [cycles], `(samples, voxels)`, or None.
    sample_limits
        First included and first excluded ADC sample per packet, `(2, voxels)`, or None.
    """
    dtype = voxels.dtype
    coil = (voxels.coil * voxels.m0).T
    if voxels.integration_weight is not None:
        coil = coil * voxels.integration_weight[:, None]
    shift = torch.zeros_like(voxels.b0) if voxels.shift is None else voxels.shift
    signal_re, signal_im = Readout.apply(
        plan,
        measured_re,
        measured_im,
        torch.cat((pairs.tau[:, None], pairs.k, pairs.time[:, None]), dim=1).to(dtype),
        torch.cat(
            (pairs.tau.abs()[:, None], pairs.time[:, None], pairs.b[:, None] if pairs.b.ndim == 1 else pairs.b), dim=1
        ).to(dtype),
        pairs.scale.to(dtype),
        torch.cat((voxels.b0[None], voxels.pos.T, shift[None])),
        torch.cat((voxels.r2dash[None], voxels.r2[None], voxels.diffusion_rates)),
        coil.real.contiguous(),
        coil.imag.contiguous(),
        motion,
        sample_limits,
    )
    return torch.complex(signal_re, signal_im)
