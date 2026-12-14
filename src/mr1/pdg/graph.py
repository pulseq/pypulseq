"""The execution plan: which states of the phase distribution graph are simulated.

`build_plan` runs the prepass (Rust, `mr1.pdg._core.build_graph`) on representative tissues and
turns the selected states into the index tensors of an `ExecutionPlan`.

States are numbered layer by layer: layer ``r + 1`` holds the states after pulse ``r``, layer 0 only
the initial longitudinal state. Inside a layer the order is `[Z(0, 0), other Z, measured F, other F]`.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
import torch

from mr1._func import unwrapped
from mr1.pdg._core import build_graph
from mr1.pdg.data import VoxelMotion, Voxels
from mr1.pdg.lowering import EventSequence
from mr1.pdg.pulses import PulseModel, pool_pulses

if TYPE_CHECKING:
    from mr1.pdg._core import GraphArrays
    from mr1.pdg.loop import CudaLoop

B1_QUANTILES = (0.0, 0.5, 1.0)
"""The prepass runs at these quantiles of the |B1| distribution of the voxels, weighted by |m0|."""

SHIM_VOXELS = 8
"""With RF shims that give the pulses different transmit fields, the prepass runs at up to this many voxels."""

SHIM_TOLERANCE = 1e-3
"""Fields closer than this, relative to the largest, count as the same in the choice of `SHIM_VOXELS`."""


def b1_quantiles(magnitude: torch.Tensor, m0: torch.Tensor) -> torch.Tensor:
    """Get the voxels at `B1_QUANTILES` of the transmit field magnitude, weighted by ``m0`` (nonnegative, not all 0).

    Voxels without m0 do not count.
    """
    voxel = (m0 > 0).nonzero().flatten()
    magnitude, order = magnitude[voxel].sort()
    weight = m0[voxel][order].cumsum(0)
    quantiles = torch.tensor(B1_QUANTILES, dtype=weight.dtype, device=weight.device) * weight[-1]
    return voxel[order[torch.searchsorted(weight, quantiles).clamp(max=len(weight) - 1)]]


def shim_voxels(fields: torch.Tensor, m0: torch.Tensor) -> torch.Tensor:
    """Get up to `SHIM_VOXELS` voxels whose transmit fields `(shims, voxels)` together cover those of all voxels.

    Farthest-point sampling of the voxels with m0, from the strongest field, in the space of the fields of all
    shims at once: the combinations matter, an excitation by one shim and a refocusing by another need a voxel
    with both. Each voxel's fields are rotated so that the strongest is real: a phase common to all pulses does
    not change the magnitude of any state.
    """
    voxel = (m0 > 0).nonzero().flatten()
    field = fields[:, voxel].T
    field = field * torch.sgn(field.gather(1, field.abs().argmax(1, keepdim=True))).conj()
    norm = torch.linalg.vector_norm(field, dim=1)
    chosen = [int(norm.argmax())]
    distance = torch.linalg.vector_norm(field - field[chosen[0]], dim=1)
    while len(chosen) < SHIM_VOXELS:
        far = int(distance.argmax())
        if not bool(distance[far] > SHIM_TOLERANCE * norm.max()):
            break
        chosen.append(far)
        distance = torch.minimum(distance, torch.linalg.vector_norm(field - field[far], dim=1))
    return voxel[torch.tensor(chosen, device=voxel.device)]


def readout_pairs(
    measured_counts: np.ndarray, adc_counts: np.ndarray
) -> tuple[np.ndarray, np.ndarray, tuple[tuple[int, int, int, int], ...]]:
    """List the readout pairs (measured state, ADC sample of its repetition), grouped by state.

    Parameters
    ----------
    measured_counts
        Number of measured states of every layer, `(repetitions + 1,)`.
    adc_counts
        Number of ADC samples of every repetition, `(repetitions,)`.

    Returns
    -------
        The measured state (its row among all measured states) and the ADC sample of every pair, and the
        runs of measured states with the same number of ADC samples: first row, rows, first pair, samples.
    """
    row_layer = np.repeat(np.arange(len(measured_counts)), measured_counts)
    row_samples = adc_counts[np.maximum(row_layer - 1, 0)]
    first_pair = np.cumsum(row_samples) - row_samples
    pair_row = np.repeat(np.arange(len(row_layer)), row_samples)
    within = np.arange(len(pair_row)) - first_pair[pair_row]
    pair_sample = (np.cumsum(adc_counts) - adc_counts)[row_layer[pair_row] - 1] + within
    changes = np.flatnonzero(np.diff(row_samples)) + 1
    runs = tuple(
        (int(first), int(end - first), int(first_pair[first]), int(row_samples[first]))
        for first, end in zip([0, *changes], [*changes, len(row_layer)], strict=True)
        if end > first
    )
    return pair_row, pair_sample, runs


@dataclass(frozen=True)
class Tissue:
    """A representative tissue for the prepass, SI units."""

    t1: float
    """Longitudinal relaxation time [s]."""
    t2: float
    """Transverse relaxation time [s]."""
    t2dash: float = math.inf
    """Reversible dephasing time T2' [s]."""
    adc: float = 0.0
    """Apparent diffusion coefficient [m²/s]."""


@dataclass(frozen=True)
class Pruning:
    """Which states of the phase distribution graph a plan keeps.

    Signals are estimated by the prepass for a representative voxel, relative to the largest
    estimate of the sequence; magnetization is relative to the equilibrium magnetization.
    """

    min_emitted_signal: float = 1e-2
    """Read out states that emit at least this fraction of the strongest emitted signal."""
    min_latent_signal: float = 1e-2
    """Simulate states that can still cause at least this fraction of the strongest signal."""
    max_state_count: int | None = 200
    """The prepass follows at most this many states per repetition, the strongest ones. None: all."""
    min_state_mag: float = 1e-4
    """The prepass drops states with less magnetization."""
    merge_tolerance: float | None = None
    """Phase error [cycles] allowed over the whole sequence, anywhere in the phantom, from treating small net
    steps of k and of the dephasing time τ of a repetition as noise and merging the states they separate,
    see `merge_grid`. The plan then simulates them as one state. This keeps the graph small when gradients do
    not repeat exactly, e.g. the rounded shapes of a Pulseq file. None: merge on a small fraction of the
    largest k and time reached within a repetition, whatever the phantom."""

    @classmethod
    def none(cls) -> Pruning:
        """Keep every state: exact, but only feasible for short sequences."""
        return cls(0.0, 0.0, None, 0.0)


def merge_grid(seq: EventSequence, voxels: Voxels, tolerance: float) -> tuple[float, float, float, float]:
    """Get the grid of k (z, y, x) [cycles/m] and τ [s] on which the prepass merges states.

    The net step of k or τ over a repetition is noise if, repeated in every repetition of the sequence, its phase
    stays below ``tolerance`` cycles everywhere in the phantom: for k by the distance of the voxels from the
    origin and by their size, for τ by the off-resonance (B0, not the chemical shift, which does not act on τ)
    and by T2'. The grid is the step of that phase, but at most half the smallest step that is not noise: states
    that a real step separates must not share a cell, or a state would never leave the cell of the freshly
    excited one. An axis on which no phase depends and, for k, without diffusion gets an infinite step.

    Parameters
    ----------
    seq
        The sequence.
    voxels
        The voxels.
    tolerance
        Phase error [cycles] allowed over the whole sequence, positive.
    """
    if not tolerance > 0:
        raise ValueError('The merge tolerance must be positive')
    pos = voxels.pos.detach()
    reach = pos.abs().amax(0) if len(pos) else pos.new_zeros(3)
    if voxels.voxel_shape != 'point':
        reach = reach + torch.where(torch.isfinite(voxels.nyquist), 1 / (2 * voxels.nyquist), 0)
    rate = 0.0
    if len(pos):
        rate = max(float(voxels.b0.detach().abs().max()), float(voxels.r2dash.detach().max()) / (2 * math.pi))
    counts = torch.tensor(seq.event_counts)
    repetition = torch.repeat_interleave(torch.arange(len(counts)), counts)
    events = torch.cat((seq.gradm.detach().double().cpu(), seq.event_time.detach().double().cpu()[:, None]), 1)
    net = torch.zeros(len(counts), 4, dtype=torch.float64).index_add(0, repetition, events).abs()
    diffusion = bool(len(pos)) and (voxels.diffusion_tensor is not None or bool((voxels.d.detach() != 0).any()))
    grid = []
    for axis, length in enumerate((*reach.tolist(), rate)):
        bound = tolerance / length if length > 0 else math.inf
        if math.isinf(bound) and not (diffusion and axis < 3):
            grid.append(math.inf)
            continue
        real = net[:, axis][net[:, axis] > (0.0 if math.isinf(bound) else bound / len(counts))]
        grid.append(min(bound, float(real.min()) / 2) if len(real) else bound)
    return grid[0], grid[1], grid[2], grid[3]


class ExecutionPlan:
    """Index tensors of the states to simulate, for one event layout.

    Built by `build_plan`. A plan fixes the event layout (``event_counts`` and ``adc``) and which
    states are simulated; everything else is taken from the sequence and voxels at execution.
    """

    def __init__(
        self, graph: GraphArrays, event_counts: tuple[int, ...], adc: np.ndarray, device: torch.device | str
    ) -> None:
        """Derive the plan tensors from the graph arrays of `mr1.pdg._core.build_graph`.

        Parameters
        ----------
        graph
            The states and RF edges, with the prepass estimates ``emitted``, ``latent`` and ``kt`` of every state.
        event_counts
            Number of events of each repetition.
        adc
            ADC sample at the end of each event, bool `(events,)`.
        device
            Device of the plan tensors.
        """
        device = torch.empty(0, device=device).device  # with the index, e.g. cuda:0 for cuda
        self.graph = graph
        self.event_counts = event_counts
        self.device = device
        self.cuda_loop: CudaLoop | None = None
        """CUDA graphs of the loop for the number of voxels of the last execution, see `mr1.pdg.loop.CudaLoop`."""

        def tensor(values: np.ndarray, dtype: torch.dtype = torch.int64) -> torch.Tensor:
            # A plan built in inference mode or inside a `torch.func` transform must work anywhere later.
            with torch.inference_mode(False):
                return unwrapped(torch.as_tensor(values).to(device=device, dtype=dtype))

        # States: layer r + 1 holds the states after pulse r.
        repetitions = len(event_counts)
        sizes = graph['layer_sizes']
        starts = np.concatenate(([0], np.cumsum(sizes)))
        layer = np.repeat(np.arange(repetitions + 1), sizes)
        transverse = graph['transverse']
        longitudinal_counts = np.bincount(layer[~transverse], minlength=repetitions + 1)
        measured_counts = graph['measured_counts']
        self.state_count = int(starts[-1])
        self.layer_starts = tuple(int(x) for x in starts)
        """First state of every layer, and the number of states."""
        self.longitudinal_counts = tuple(int(x) for x in longitudinal_counts)
        """Number of longitudinal states of every layer; its measured states follow them."""
        self.measured_counts = tuple(int(x) for x in measured_counts)
        """Number of measured states of every layer."""
        self.measured_starts = tuple(int(x) for x in np.cumsum(measured_counts) - measured_counts)
        """Row of the first measured state of every layer among all measured states."""
        self.measured_count = int(measured_counts.sum())
        self.parent = tensor(graph['parent'])
        self.sign = tensor(np.where(graph['mirrored'], -1.0, 1.0), torch.float64)
        self.transverse = tensor(transverse, torch.bool)
        self.evolves = tensor(layer > 0, torch.bool)
        self.state_repetition = tensor(np.maximum(layer - 1, 0))
        self.doubling_steps = repetitions.bit_length()

        # RF edges, sorted by target, with indices local to the layer of the source or target.
        source, target, relation = graph['edge_source'], graph['edge_target'], graph['edge_relation']
        self.edge_source = tensor(source - starts[layer[source]])
        self.edge_target = tensor(target - starts[layer[target]])
        self.edge_relation = tensor(relation)
        """RF relation of every edge: ``++, +z, z+, zz, -+, -z`` (target, source) are 0 to 5."""
        self.edge_starts = tuple(int(x) for x in np.searchsorted(target, starts))
        """First edge into every layer, and the number of edges."""

        # Events and ADC samples.
        counts = np.asarray(event_counts, dtype=np.int64)
        event_repetition = np.repeat(np.arange(repetitions), counts)
        first_event = np.cumsum(counts) - counts
        adc_event = np.flatnonzero(adc)
        self.adc = tensor(adc, torch.bool)
        self.adc_event = tensor(adc_event)
        self.event_repetition = tensor(event_repetition)
        self.first_event = tensor(first_event)
        self.last_event = tensor(first_event + counts - 1)

        # Readout pairs.
        adc_counts = np.bincount(event_repetition[adc_event], minlength=repetitions)
        pair_row, pair_sample, self.readout_runs = readout_pairs(measured_counts, adc_counts)
        first_measured = (starts[:-1] + longitudinal_counts)[np.repeat(np.arange(repetitions + 1), measured_counts)]
        row_state = first_measured + np.arange(self.measured_count) - np.repeat(self.measured_starts, measured_counts)
        self.pair_row = tensor(pair_row)
        self.pair_sample = tensor(pair_sample)
        self.pair_state = tensor(row_state[pair_row])
        self.pair_event = tensor(adc_event[pair_sample])

    def to(self, device: torch.device | str) -> ExecutionPlan:
        """Get the plan on ``device``; CUDA graphs are not carried over."""
        if torch.empty(0, device=device).device == self.device:
            return self
        return ExecutionPlan(self.graph, self.event_counts, np.asarray(self.adc.tolist()), device)

    def __repr__(self) -> str:
        """Summarize the size of the plan."""
        return (
            f'ExecutionPlan({self.state_count} states in {len(self.event_counts)} repetitions, '
            f'{len(self.edge_relation)} edges, {self.measured_count} measured states, '
            f'{len(self.pair_row)} readout pairs, device={self.device})'
        )


def build_plan(
    seq: EventSequence,
    tissues: Sequence[Tissue],
    voxels: Voxels | None = None,
    pruning: Pruning = Pruning(),
    pulses: PulseModel = 'shaped',
    voxel_motion: VoxelMotion | None = None,
) -> ExecutionPlan:
    """Choose the states to simulate with a prepass on representative tissues.

    Parameters
    ----------
    seq
        The sequence. The plan only works for sequences with its event layout.
    tissues
        Representative tissues. A state is kept if it matters for any of them.
    voxels
        Voxels whose B1 distribution (quantiles weighted by ``|m0|``), Nyquist frequency, voxel shape
        and chemical shifts the prepass uses: with chemical shifts, every tissue gets one prepass per
        shift, with the flip angles that pool sees (`mr1.pdg.pulses.pool_pulses`). With RF shims that give
        the pulses different transmit fields (`mr1.pdg.Voxels.transmit_fields`), the prepass runs at a few
        voxels that cover the combinations of these fields (`shim_voxels`), each with the flip angle and phase
        that every pulse has there.
        None: homogeneous B1 without RF shims, no intra-voxel dephasing, one pool.
    pruning
        Which states to keep.
    pulses
        The pulse model of the simulation: with ``'instantaneous'``, every pool sees the nominal flip angles.
    voxel_motion
        Positions of moving voxels over time, as for `mr1.pdg.execute`: the flip angles each pool sees are those
        where its voxels are during the pulses.

    Returns
    -------
        The plan, on the device of the voxels (or of the sequence).
    """
    if not tissues:
        raise ValueError('The prepass needs at least one tissue')
    device = seq.device if voxels is None else voxels.device
    # A negative angle rotates about the opposite axis.
    angle = seq.angle.detach().double()[None]
    phase = seq.phase.detach().double()[None]
    if voxels is not None and pulses == 'shaped':
        with torch.no_grad():
            pools = pool_pulses(seq, voxels, voxel_motion)
        if pools is not None:
            angle, phase = (x.double().to(angle.device) for x in pools)
    if voxels is not None and voxels.residence is not None:
        # Include a fully recovered spin at every pulse. Otherwise a saturated stationary
        # representative can cause the prepass to discard the signal from fresh arrivals.
        # Also without motion: the plan is kept when only the velocity changes.
        tissues = [*tissues, Tissue(1e-9, max(t.t2 for t in tissues))]
    b1 = [1.0]
    if voxels is not None and bool(voxels.m0.detach().abs().sum() > 0):
        m0 = voxels.m0.detach().abs().double()
        with torch.no_grad():
            fields, shim_of = voxels.transmit_fields(seq.rf_shims, seq.rf_shim_index)
        # Only the fields that pulses see count: a hand-built table can hold unused rows.
        used = sorted(set(shim_of)) or [0]
        if len(used) == 1:
            magnitude = fields[used[0]].abs().double()
            b1 = sorted(set(magnitude[b1_quantiles(magnitude, m0)].tolist()))
        else:  # one pulse set per pool and voxel, with the field of every pulse at that voxel
            voxel = shim_voxels(fields[used].to(torch.complex128), m0)
            # Pick the voxels before the pulses: no `(repetitions, voxels)` intermediate.
            field = fields[:, voxel][torch.as_tensor(shim_of, device=fields.device)].T.to(angle.device)
            angle = (angle[:, None] * field.abs().double()).flatten(0, 1)
            phase = (phase[:, None] + field.angle().double()).flatten(0, 1)
    phase = phase + math.pi * (angle < 0)
    kt_grid = None
    if pruning.merge_tolerance is not None:
        if voxels is None:
            raise ValueError('Pruning.merge_tolerance needs the voxels: their extent and off-resonance')
        kt_grid = list(merge_grid(seq, voxels, pruning.merge_tolerance))
    nyquist = [math.inf] * 3 if voxels is None else [float(x) for x in voxels.nyquist]
    # Values are read with `tolist`: inside `torch.func` transforms, tensors have no storage for `Tensor.numpy`.
    adc = np.asarray(seq.adc.tolist())
    graph = build_graph(
        angle=np.asarray(angle.abs().tolist()),
        phase=np.asarray(phase.tolist()),
        b1=b1,
        event_counts=list(seq.event_counts),
        event_time=np.asarray(seq.event_time.detach().tolist(), dtype=np.float64),
        gradm=np.asarray(seq.gradm.detach().tolist(), dtype=np.float64),
        adc=adc,
        tissues=np.array([[t.t1, t.t2, t.t2dash, t.adc] for t in tissues], dtype=np.float64),
        min_emitted_signal=pruning.min_emitted_signal,
        min_latent_signal=pruning.min_latent_signal,
        max_state_count=pruning.max_state_count,
        min_state_mag=pruning.min_state_mag,
        nyquist=nyquist,
        voxel_shape='sinc' if voxels is None else voxels.voxel_shape,
        kt_grid=kt_grid,
    )
    return ExecutionPlan(graph, seq.event_counts, adc, device)
