"""Support for forward-mode autograd and `torch.func` transforms."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import Any

import torch
from torch._C import _functorch as functorch  # there is no public way to look at the wrappers
from torch.autograd import forward_ad


def differentiated(*tensors: torch.Tensor) -> bool:
    """Check whether autograd may differentiate with respect to any of the tensors.

    In reverse mode they require gradients; in forward mode (`torch.func.jvp`,
    `torch.autograd.forward_ad`) they carry a tangent instead. Nested `torch.func` transforms wrap a
    tensor once per transform, and each wrapper shows only what its own transform differentiates.
    The tangent of an outer forward-mode transform shows on no wrapper: inside nested forward mode,
    every wrapped tensor counts. Tensors batched by `torch.vmap` count as well.
    """
    stack = functorch.get_interpreter_stack() or ()
    nested_forward = any(transform.key() == functorch.TransformType.Jvp for transform in stack[:-1])
    for x in tensors:
        while True:
            if x.requires_grad or forward_ad.unpack_dual(x).tangent is not None or functorch.is_batchedtensor(x):
                return True
            if not functorch.is_functorch_wrapped_tensor(x):
                break
            if nested_forward:
                return True
            x = functorch.get_unwrapped(x)
    return False


def unwrapped(x: torch.Tensor) -> torch.Tensor:
    """Get a constant created inside `torch.func` transforms without their wrappers, to use it in any transform."""
    while functorch.is_functorch_wrapped_tensor(x):
        x = functorch.get_unwrapped(x)
    return x


def jvp(
    function: Callable[..., tuple[torch.Tensor, ...]], primals: Sequence[torch.Tensor | None]
) -> tuple[torch.Tensor, ...]:
    """Tangents of ``function(*primals)``, for the ``jvp`` of a `torch.autograd.Function` with a plain implementation.

    Inside ``jvp``, the saved inputs still carry their tangents, but forward-mode autograd is switched off.
    Switching it on differentiates the plain implementation at the level of the caller, with `torch.func`
    and with `torch.autograd.forward_ad`, also when forward mode is nested.

    Parameters
    ----------
    function
        Plain differentiable implementation of the function; returns a tuple of tensors.
    primals
        The saved inputs of the function.
    """
    with forward_ad._set_fwd_grad_enabled(True):  # as torch does to call ``jvp``; there is no public way
        results = function(*primals)
        tangents = [forward_ad.unpack_dual(result).tangent for result in results]
    return tuple(
        torch.zeros_like(result) if tangent is None else tangent
        for result, tangent in zip(results, tangents, strict=True)
    )


def per_sample(
    function: Callable[..., tuple[torch.Tensor, ...]], batch_size: int, in_dims: Sequence[int | None], *args: Any
) -> tuple[tuple[torch.Tensor, ...], tuple[int, ...]]:
    """Apply ``function`` to each sample of batched arguments, for the ``vmap`` of a `torch.autograd.Function`.

    Parameters
    ----------
    function
        Function of ``args`` that returns a tuple of tensors.
    batch_size
        Number of samples.
    in_dims
        Batch dimension of each argument, None if it is not batched.
    args
        The arguments.

    Returns
    -------
        The stacked outputs and their batch dimensions.
    """
    samples = [
        function(*(x if dim is None else x.select(dim, i) for x, dim in zip(args, in_dims, strict=True)))
        for i in range(batch_size)
    ]
    outputs = tuple(torch.stack(output) for output in zip(*samples, strict=True))
    return outputs, (0,) * len(outputs)


class PerSample(torch.autograd.Function):
    """Apply a function of tensors that returns a tuple of tensors; under `torch.vmap`, sample by sample.

    A backward pass that is not made of batchable operations (compiled kernels, CUDA graphs, in-place
    updates) calls its implementation through this function. Batched cotangents, as from
    `torch.func.jacrev`, then run it once per sample. It has no derivative, so differentiating such a
    backward pass again raises instead of returning a wrong result.
    """

    @staticmethod
    def forward(function: Callable[..., tuple[torch.Tensor, ...]], *tensors: torch.Tensor | None) -> Any:
        return function(*tensors)

    @staticmethod
    def setup_context(ctx: Any, inputs: Any, output: Any) -> None:
        pass

    @staticmethod
    def vmap(info: Any, in_dims: tuple[int | None, ...], *arguments: Any) -> Any:
        # Each sample is again a call of this Function: an outer transform that differentiates it raises.
        return per_sample(PerSample.apply, info.batch_size, in_dims, *arguments)


class Checkpoint(torch.autograd.Function):
    """Apply a function of tensors without keeping its graph; the backward pass computes it again.

    As `torch.utils.checkpoint.checkpoint`, which `torch.func` does not support. Works with all
    `torch.func` transforms and can be differentiated to any order.
    """

    generate_vmap_rule = True

    @staticmethod
    def forward(function: Callable[..., tuple[torch.Tensor, ...]], *tensors: torch.Tensor) -> Any:
        return function(*tensors)

    @staticmethod
    def setup_context(ctx: Any, inputs: tuple[Any, ...], output: Any) -> None:  # noqa: ARG004
        ctx.function, *tensors = inputs
        ctx.save_for_backward(*tensors)
        ctx.save_for_forward(*tensors)

    @staticmethod
    def backward(ctx: Any, *gradients: torch.Tensor) -> Any:
        return None, *torch.func.vjp(ctx.function, *ctx.saved_tensors)[1](gradients)

    @staticmethod
    def jvp(ctx: Any, *_: Any) -> Any:
        return jvp(ctx.function, ctx.saved_tensors)
