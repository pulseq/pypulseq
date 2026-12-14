"""The loop over repetitions: RF mixing and relaxation of all states, and its adjoint.

Values are real tensors (real and imaginary part separately), `(states of a layer, voxels)`.
A layer keeps the values right after its pulse. The next pulse reads them relaxed over the
repetition: ``u = x · exp(-exponents · rates)``, plus the T1 regrowth for ``Z(0, 0)``, the first
state of every layer. Only these values are stored for the backward pass, which runs the
transposed loop (`Loop`). On CUDA both loops are captured once as CUDA graphs and replayed (`CudaLoop`).

With exchange between pools, the voxels are ordered `(pools, spatial voxels)` and the longitudinal
states of a layer, its first rows, are first multiplied by the propagator of the repetition, a matrix
`(pools, pools)` for every spatial voxel (`exchanged`). This runs outside the compiled kernels and
without CUDA graphs.
"""

from __future__ import annotations

import gc
from collections.abc import Callable
from typing import TYPE_CHECKING, Any

import torch

from mr1._func import PerSample, jvp, per_sample

if TYPE_CHECKING:
    from mr1.pdg.graph import ExecutionPlan

KERNEL_VARIANTS = 64
"""Variants of a kernel that `torch.compile` may build; further ones run uncompiled.

A kernel (here and in `mr1.pdg.readout`) is compiled again for every device type, dtype, optional
argument and axis of length one that it meets, which exceeds PyTorch's default of 8. The setting belongs
to the importing thread: the threads in which autograd runs backward passes on CUDA keep the default.
"""
torch._dynamo.config.recompile_limit = KERNEL_VARIANTS  # ty: ignore[invalid-assignment]

FIRST_CONJUGATING = 4
"""Relations from this index on (``-+`` and ``-z``) read the complex conjugate of their source."""


def relaxed(
    x_re: torch.Tensor, x_im: torch.Tensor, exponents: torch.Tensor, rates: torch.Tensor, regrowth: torch.Tensor
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Get what the next pulse reads from a layer (real, imaginary), and the decay of every state and voxel.

    Parameters
    ----------
    x_re, x_im
        Values of the layer right after its pulse, `(states, voxels)`.
    exponents
        Decay exponents of the layer for (D, R1, R2), `(states, 3)`.
    rates
        D, R1 and R2 of the voxels, `(3, voxels)`.
    regrowth
        T1 regrowth of ``Z(0, 0)``, the first state of the layer, `(voxels,)`.
    """
    decay = torch.exp(-(exponents @ rates))
    first = (torch.arange(x_re.shape[0], device=x_re.device) == 0).to(x_re.dtype)[:, None]
    return x_re * decay + first * regrowth, x_im * decay, decay


def exchanged(x: torch.Tensor, propagator: torch.Tensor, rows: int, transpose: bool = False) -> torch.Tensor:
    """Apply the exchange between pools to the first ``rows`` rows of a layer, its longitudinal states.

    Parameters
    ----------
    x
        Values of the layer, `(states, voxels)` with the voxels ordered `(pools, spatial voxels)`.
    propagator
        Propagator of the longitudinal magnetization, `(pools, pools, spatial voxels)`.
    rows
        Number of longitudinal states of the layer.
    transpose
        Apply the transposed propagator, for the adjoint.
    """
    pools = propagator.shape[-3]
    longitudinal = x[:rows].unflatten(1, (pools, -1))
    equation = 'qps,nqs->nps' if transpose else 'pqs,nqs->nps'
    mixed = torch.einsum(('n' if propagator.ndim == 4 else '') + equation, propagator, longitudinal)
    return torch.cat((mixed.flatten(1), x[rows:]))


def add_rows(index: torch.Tensor, values: torch.Tensor, rows: int) -> torch.Tensor:
    """Sum the rows of ``values`` `(edges, voxels)` that share an ``index`` `(edges,)`, into `(rows, voxels)`.

    An element-wise ``scatter_add``: ``index_add`` handles one row at a time on the CPU, which costs
    more than the arithmetic for the few thousand voxels of a row.
    """
    zero = torch.zeros((rows, values.shape[1]), dtype=values.dtype, device=values.device)
    return zero.scatter_add(0, index[:, None].expand_as(values), values)


@torch.compile(dynamic=True)
def mix(
    x_re: torch.Tensor,
    x_im: torch.Tensor,
    exponents: torch.Tensor,
    rates: torch.Tensor,
    regrowth: torch.Tensor,
    coefficient_re: torch.Tensor,
    coefficient_im: torch.Tensor,
    source: torch.Tensor,
    target: torch.Tensor,
    relation: torch.Tensor,
    targets: int,
) -> tuple[torch.Tensor, torch.Tensor]:
    """Apply a pulse: ``new[target] += coefficient[relation] · relaxed[source]`` along the RF edges.

    Parameters
    ----------
    x_re, x_im, exponents, rates, regrowth
        The previous layer, see `relaxed`.
    coefficient_re, coefficient_im
        RF coefficients of the pulse, `(6, voxels)`.
    source, target, relation
        Source in the previous layer, target in the new layer and RF relation of every edge, `(edges,)`.
    targets
        Number of states of the new layer.
    """
    read_re, read_im, _ = relaxed(x_re, x_im, exponents, rates, regrowth)
    sign = (1 - 2 * (relation >= FIRST_CONJUGATING).to(x_re.dtype))[:, None]
    s_re, s_im = read_re[source], sign * read_im[source]
    c_re, c_im = coefficient_re[relation], coefficient_im[relation]
    return add_rows(target, c_re * s_re - c_im * s_im, targets), add_rows(target, c_re * s_im + c_im * s_re, targets)


@torch.compile(dynamic=True)
def adjoint(
    x_re: torch.Tensor,
    x_im: torch.Tensor,
    exponents: torch.Tensor,
    rates: torch.Tensor,
    regrowth: torch.Tensor,
    coefficient_re: torch.Tensor,
    coefficient_im: torch.Tensor,
    source: torch.Tensor,
    target: torch.Tensor,
    relation: torch.Tensor,
    next_re: torch.Tensor,
    next_im: torch.Tensor,
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
    """Transpose of `mix`: pull the adjoint of the new layer back through the pulse and the relaxation.

    Parameters
    ----------
    x_re, x_im, exponents, rates, regrowth, coefficient_re, coefficient_im, source, target, relation
        As in `mix`.
    next_re, next_im
        Adjoint of the new layer, `(targets, voxels)`.

    Returns
    -------
        The adjoint of the previous layer without its readout seeds (real, imaginary), the gradient of
        the decay exponent of every state and voxel, the gradient of the regrowth `(voxels,)` and the
        gradient of the RF coefficients `(6, voxels)` (real, imaginary).
    """
    read_re, read_im, decay = relaxed(x_re, x_im, exponents, rates, regrowth)
    sign = (1 - 2 * (relation >= FIRST_CONJUGATING).to(x_re.dtype))[:, None]
    s_re, s_im = read_re[source], sign * read_im[source]
    c_re, c_im = coefficient_re[relation], coefficient_im[relation]
    l_re, l_im = next_re[target], next_im[target]
    u_re = add_rows(source, c_re * l_re + c_im * l_im, x_re.shape[0])
    u_im = add_rows(source, sign * (c_re * l_im - c_im * l_re), x_re.shape[0])
    gradient_re = add_rows(relation, s_re * l_re + s_im * l_im, coefficient_re.shape[0])
    gradient_im = add_rows(relation, s_re * l_im - s_im * l_re, coefficient_re.shape[0])
    return decay * u_re, decay * u_im, -decay * (x_re * u_re + x_im * u_im), u_re[0], gradient_re, gradient_im


def forward(
    plan: ExecutionPlan,
    init_re: torch.Tensor,
    init_im: torch.Tensor,
    coefficient_re: torch.Tensor,
    coefficient_im: torch.Tensor,
    exponents: torch.Tensor,
    rates: torch.Tensor,
    regrowth: torch.Tensor,
    exchange: torch.Tensor | None = None,
    exchange_index: tuple[int, ...] | None = None,
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
    """Run the loop over repetitions.

    Parameters
    ----------
    plan
        The execution plan.
    init_re, init_im
        Initial value of ``Z(0, 0)``, `(voxels,)`.
    coefficient_re, coefficient_im
        RF coefficients of every pulse, `(repetitions, 6, voxels)`.
    exponents
        Decay exponents of every state for (D, R1, R2), `(states, 3)`.
    rates
        D, R1 and R2 of the voxels, `(3, voxels)`.
    regrowth
        T1 regrowth of ``Z(0, 0)`` in the repetition before every pulse, `(repetitions, voxels)`.
    exchange
        Propagators of the exchange between pools, `(propagators, pools, pools, spatial voxels)`, or None.
    exchange_index
        Propagator of the repetition before every pulse; negative: none.

    Returns
    -------
        The values of all states right after their pulse `(states, voxels)` and those of the measured
        states `(measured states, voxels)`, real and imaginary each.
    """
    starts, longitudinal, measured = plan.layer_starts, plan.longitudinal_counts, plan.measured_counts
    x_re, x_im = init_re[None], init_im[None]
    # Collected without writing in place, for forward-mode autograd and `torch.vmap`.
    values_re, values_im = [x_re], [x_im]
    seen_re = [x_re.new_zeros((measured[0], len(init_re)))]
    seen_im = [x_im.new_zeros((measured[0], len(init_re)))]
    for r in range(len(plan.event_counts)):
        rows = slice(starts[r + 1], starts[r + 2])
        edges = slice(plan.edge_starts[r + 1], plan.edge_starts[r + 2])
        if exchange is not None and exchange_index is not None and exchange_index[r] >= 0:
            start = exchange_index[r]
            propagator = exchange[0, start : start + longitudinal[r]] if exchange.ndim == 5 else exchange[start]
            x_re = exchanged(x_re, propagator, longitudinal[r])
            x_im = exchanged(x_im, propagator, longitudinal[r])
        x_re, x_im = mix(
            x_re,
            x_im,
            exponents[starts[r] : starts[r + 1]],
            rates,
            regrowth[r],
            coefficient_re[r],
            coefficient_im[r],
            plan.edge_source[edges],
            plan.edge_target[edges],
            plan.edge_relation[edges],
            rows.stop - rows.start,
        )
        values_re.append(x_re)
        values_im.append(x_im)
        read = slice(longitudinal[r + 1], longitudinal[r + 1] + measured[r + 1])
        seen_re.append(x_re[read])
        seen_im.append(x_im[read])
    return torch.cat(values_re), torch.cat(values_im), torch.cat(seen_re), torch.cat(seen_im)


def backward(
    plan: ExecutionPlan,
    values_re: torch.Tensor,
    values_im: torch.Tensor,
    seed_re: torch.Tensor,
    seed_im: torch.Tensor,
    coefficient_re: torch.Tensor,
    coefficient_im: torch.Tensor,
    exponents: torch.Tensor,
    rates: torch.Tensor,
    regrowth: torch.Tensor,
    exchange: torch.Tensor | None = None,
    exchange_index: tuple[int, ...] | None = None,
) -> tuple[torch.Tensor, ...]:
    """Run the adjoint of the loop over repetitions.

    Parameters
    ----------
    plan
        The execution plan.
    values_re, values_im
        Values of all states from `forward`, `(states, voxels)`.
    seed_re, seed_im
        Gradient of the values of the measured states, `(measured states, voxels)`.
    coefficient_re, coefficient_im, exponents, rates, regrowth, exchange, exchange_index
        As in `forward`.

    Returns
    -------
        The gradients of ``init_re``, ``init_im``, ``coefficient_re``, ``coefficient_im``, ``exponents``,
        ``rates`` and ``regrowth`` of `forward`, and that of ``exchange`` if it is given.
    """
    starts, longitudinal, measured = plan.layer_starts, plan.longitudinal_counts, plan.measured_counts
    repetitions = len(plan.event_counts)
    coefficient_re_gradient = torch.zeros_like(coefficient_re)
    coefficient_im_gradient = torch.zeros_like(coefficient_im)
    exponents_gradient = torch.zeros_like(exponents)
    rates_gradient = torch.zeros_like(rates)
    regrowth_gradient = torch.zeros_like(regrowth)
    exchange_gradient = None if exchange is None else torch.zeros_like(exchange)
    adjoint_re = torch.zeros((starts[-1] - starts[-2], values_re.shape[1]), dtype=rates.dtype, device=rates.device)
    adjoint_im = torch.zeros_like(adjoint_re)
    for layer in range(repetitions, -1, -1):
        rows = slice(starts[layer], starts[layer + 1])
        if layer < repetitions:
            edges = slice(plan.edge_starts[layer + 1], plan.edge_starts[layer + 2])
            x_re, x_im = values_re[rows], values_im[rows]
            propagator = None
            if exchange is not None and exchange_index is not None and exchange_index[layer] >= 0:
                start = exchange_index[layer]
                propagator = exchange[0, start : start + longitudinal[layer]] if exchange.ndim == 5 else exchange[start]
                before_re, before_im = x_re[: longitudinal[layer]], x_im[: longitudinal[layer]]
                x_re = exchanged(x_re, propagator, longitudinal[layer])
                x_im = exchanged(x_im, propagator, longitudinal[layer])
            (
                adjoint_re,
                adjoint_im,
                exponent_gradient,
                regrowth_gradient[layer],
                coefficient_re_gradient[layer],
                coefficient_im_gradient[layer],
            ) = adjoint(
                x_re,
                x_im,
                exponents[rows],
                rates,
                regrowth[layer],
                coefficient_re[layer],
                coefficient_im[layer],
                plan.edge_source[edges],
                plan.edge_target[edges],
                plan.edge_relation[edges],
                adjoint_re,
                adjoint_im,
            )
            exponents_gradient[rows] = exponent_gradient @ rates.T
            rates_gradient += exponents[rows].T @ exponent_gradient
            if propagator is not None and exchange_gradient is not None and exchange_index is not None:
                pools = propagator.shape[-3]
                pulled_re = adjoint_re[: longitudinal[layer]].unflatten(1, (pools, -1))
                pulled_im = adjoint_im[: longitudinal[layer]].unflatten(1, (pools, -1))
                gradient = (
                    exchange_gradient[exchange_index[layer]]
                    if propagator.ndim == 3
                    else (exchange_gradient[0, start : start + longitudinal[layer]])
                )
                equation = 'nps,nqs->pqs' if propagator.ndim == 3 else 'nps,nqs->npqs'
                gradient += torch.einsum(equation, pulled_re, before_re.unflatten(1, (pools, -1)))
                gradient += torch.einsum(equation, pulled_im, before_im.unflatten(1, (pools, -1)))
                adjoint_re = exchanged(adjoint_re, propagator, longitudinal[layer], transpose=True)
                adjoint_im = exchanged(adjoint_im, propagator, longitudinal[layer], transpose=True)
        if measured[layer]:
            read = slice(longitudinal[layer], longitudinal[layer] + measured[layer])
            seen = slice(plan.measured_starts[layer], plan.measured_starts[layer] + measured[layer])
            adjoint_re[read] += seed_re[seen]
            adjoint_im[read] += seed_im[seen]
    return (
        adjoint_re[0],
        adjoint_im[0],
        coefficient_re_gradient,
        coefficient_im_gradient,
        exponents_gradient,
        rates_gradient,
        regrowth_gradient,
        *(() if exchange_gradient is None else (exchange_gradient,)),
    )


def capture(run: Callable[[], None], device: torch.device) -> torch.cuda.CUDAGraph:
    """Record the CUDA work of ``run`` on ``device`` as a CUDA graph.

    ``run`` is called once before, so that its kernels are compiled, and once for the capture; its
    results are only valid after a replay. Both run outside inference mode, so that the results can be
    written in place by later replays. Garbage collection is paused: it could destroy another CUDA
    graph, which is not allowed while a stream is capturing.
    """
    with torch.inference_mode(False), torch.cuda.device(device):
        run()
        graph = torch.cuda.CUDAGraph()
        collecting = gc.isenabled()
        gc.disable()
        try:
            with torch.cuda.graph(graph):
                run()
        finally:
            if collecting:
                gc.enable()
    return graph


class CudaLoop:
    """`forward` and `backward` of one plan as CUDA graphs, for one number of voxels and dtype.

    Owned by the plan. The forward loop is captured on the first forward call and the backward loop on
    the first backward call; later calls copy their arguments into the static buffers of the graphs,
    replay them and return copies of the results.
    """

    def __init__(self, plan: ExecutionPlan, voxel_count: int, dtype: torch.dtype, rate_count: int = 3) -> None:
        """Allocate the static buffers for the arguments of `forward` and `backward`.

        Parameters
        ----------
        plan
            The execution plan.
        voxel_count
            Number of voxels.
        dtype
            Real dtype of the simulation.
        rate_count
            Number of diffusion and relaxation rate components.
        """
        self.voxel_count = voxel_count
        self.dtype = dtype
        self.rate_count = rate_count
        repetitions = len(plan.event_counts)

        def zeros(*shape: int) -> torch.Tensor:
            with torch.inference_mode(False):  # the buffers are written in place by later calls
                return torch.zeros(shape, dtype=dtype, device=plan.device)

        self.initial = (zeros(voxel_count), zeros(voxel_count))
        self.inputs = (
            zeros(repetitions, 6, voxel_count),
            zeros(repetitions, 6, voxel_count),
            zeros(plan.state_count, rate_count),
            zeros(rate_count, voxel_count),
            zeros(repetitions, voxel_count),
        )
        self.values = (zeros(plan.state_count, voxel_count), zeros(plan.state_count, voxel_count))
        self.seeds = (zeros(plan.measured_count, voxel_count), zeros(plan.measured_count, voxel_count))
        self.outputs: tuple[torch.Tensor, ...] = ()
        self.gradients: tuple[torch.Tensor, ...] = ()
        self.forward_graph: torch.cuda.CUDAGraph | None = None
        self.backward_graph: torch.cuda.CUDAGraph | None = None

    def forward(self, plan: ExecutionPlan, *arguments: torch.Tensor) -> tuple[torch.Tensor, ...]:
        """Replay `forward` with these arguments."""
        for buffer, value in zip((*self.initial, *self.inputs), arguments, strict=True):
            buffer.copy_(value)
        if self.forward_graph is None:

            def run() -> None:
                self.outputs = forward(plan, *self.initial, *self.inputs)

            self.forward_graph = capture(run, plan.device)
        self.forward_graph.replay()
        return tuple(output.clone() for output in self.outputs)

    def backward(self, plan: ExecutionPlan, *arguments: torch.Tensor) -> tuple[torch.Tensor, ...]:
        """Replay `backward` with these arguments."""
        for buffer, value in zip((*self.values, *self.seeds, *self.inputs), arguments, strict=True):
            buffer.copy_(value)
        if self.backward_graph is None:

            def run() -> None:
                self.gradients = backward(plan, *self.values, *self.seeds, *self.inputs)

            self.backward_graph = capture(run, plan.device)
        self.backward_graph.replay()
        return tuple(gradient.clone() for gradient in self.gradients)


def cuda_loop(
    plan: ExecutionPlan, voxel_count: int, dtype: torch.dtype, exchange: torch.Tensor | None, rate_count: int
) -> CudaLoop | None:
    """Get the CUDA graphs of the plan for this number of voxels and dtype, or None if the loop runs without.

    Without voxels there is nothing to capture; the exchange runs without CUDA graphs.
    """
    if plan.device.type != 'cuda' or not voxel_count or exchange is not None:
        return None
    if plan.cuda_loop is None or (plan.cuda_loop.voxel_count, plan.cuda_loop.dtype, plan.cuda_loop.rate_count) != (
        voxel_count,
        dtype,
        rate_count,
    ):
        plan.cuda_loop = CudaLoop(plan, voxel_count, dtype, rate_count)
    return plan.cuda_loop


class Loop(torch.autograd.Function):
    """The loop over repetitions with its hand-written adjoint.

    Only the values of the states right after their pulses are kept for the backward pass.

    Works with `torch.func`. The backward pass runs once per sample for batched gradients
    (`torch.func.jacrev`) and cannot be differentiated again. Forward mode (`torch.func.jvp`)
    differentiates `forward`, to any order.
    """

    @staticmethod
    def forward(
        plan: ExecutionPlan,
        initial_re: torch.Tensor,
        initial_im: torch.Tensor,
        coefficient_re: torch.Tensor,
        coefficient_im: torch.Tensor,
        exponents: torch.Tensor,
        rates: torch.Tensor,
        regrowth: torch.Tensor,
        exchange: torch.Tensor | None = None,
        exchange_index: tuple[int, ...] | None = None,
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        """Get the values of the measured states and of all states right after their pulse.

        Parameters
        ----------
        plan
            The execution plan.
        initial_re, initial_im
            Initial value of ``Z(0, 0)``, `(voxels,)`.
        coefficient_re, coefficient_im
            RF coefficients of the six relations for every pulse, `(repetitions, 6, voxels)`.
        exponents, rates, regrowth, exchange, exchange_index
            As in `forward`.

        Returns
        -------
            The values of the measured states `(measured states, voxels)` and, for the backward pass,
            those of all states `(states, voxels)`, real and imaginary each.
        """
        if (exchange is None) != (exchange_index is None):
            raise ValueError('exchange and exchange_index must be given together')
        if exchange_index is not None and len(exchange_index) != len(plan.event_counts):
            raise ValueError('exchange_index needs one entry per repetition')
        # The kernels must not see tensors that require gradients.
        tensors = (initial_re, initial_im, coefficient_re, coefficient_im, exponents, rates, regrowth)
        arguments = tuple(x.detach() for x in tensors)
        graphs = cuda_loop(plan, len(initial_re), rates.dtype, exchange, rates.shape[0])
        if graphs is None:
            propagators = None if exchange is None else exchange.detach()
            values_re, values_im, measured_re, measured_im = forward(plan, *arguments, propagators, exchange_index)
        else:
            values_re, values_im, measured_re, measured_im = graphs.forward(plan, *arguments)
        return measured_re, measured_im, values_re, values_im

    @staticmethod
    def setup_context(ctx: Any, inputs: tuple[Any, ...], output: tuple[torch.Tensor, ...]) -> None:
        """Keep what the backward and the forward-mode pass need."""
        ctx.plan, *tensors, ctx.exchange_index = inputs
        _, _, values_re, values_im = output
        ctx.mark_non_differentiable(values_re, values_im)
        ctx.save_for_forward(*tensors)
        if any(ctx.needs_input_grad):
            ctx.save_for_backward(*tensors, values_re, values_im)

    @staticmethod
    def backward(ctx: Any, *seeds: Any) -> tuple[torch.Tensor | None, ...]:
        """Get the gradients of the arguments of `forward` from those of the measured values."""
        plan, exchange_index = ctx.plan, ctx.exchange_index
        *tensors, exchange, values_re, values_im = ctx.saved_tensors

        def gradients(*arguments: Any) -> tuple[torch.Tensor, ...]:
            # The kernels must not see tensors that require gradients; the initial value is not needed.
            detached: list[Any] = [None if x is None else x.detach() for x in arguments]
            seed_re, seed_im, values_re, values_im, _, _, *inputs, propagators = detached
            graphs = cuda_loop(plan, values_re.shape[1], values_re.dtype, propagators, inputs[3].shape[0])
            if graphs is None:
                return backward(plan, values_re, values_im, seed_re, seed_im, *inputs, propagators, exchange_index)
            return graphs.backward(plan, values_re, values_im, seed_re, seed_im, *inputs)

        result = PerSample.apply(gradients, *seeds[:2], values_re, values_im, *tensors, exchange)
        return (None, *result[:7], result[7] if exchange is not None else None, None)

    @staticmethod
    def vmap(info: Any, in_dims: tuple[int | None, ...], *arguments: Any) -> Any:
        """Run the loop once per sample."""
        return per_sample(Loop.apply, info.batch_size, in_dims, *arguments)

    @staticmethod
    def jvp(ctx: Any, *_: Any) -> tuple[torch.Tensor | None, ...]:
        """Get the tangents of the measured values by forward-mode autograd through `forward`."""

        def measured(*tensors: torch.Tensor | None) -> tuple[torch.Tensor, ...]:
            return forward(ctx.plan, *tensors, ctx.exchange_index)[2:]  # ty: ignore[invalid-argument-type]

        return (*jvp(measured, ctx.saved_tensors), None, None)
