"""Through-plane flow: spin packets that move along z through the fixed slab of the maps.

- The velocity [m/s] is constant in time, a scalar or a map `(y, x)`, positive towards +z. Times count from the
  center of the first pulse.
- Every voxel is ``samples`` packets along z, as `mr1.model.make_voxels` with ``slice_samples``.
- An unlimited reservoir supplies fresh packets with the upstream edge voxel's properties and initial magnetization.
- Packets see RF and readout from entry (inclusive) to exit (exclusive). Packets retain the transmit field
  and off-resonance of their starting voxel. Receive sensitivities `(coils, 1, y, x)` are constant along z.
- Memory grows with the distance traveled during the sequence.
"""

from __future__ import annotations

import dataclasses
import math
from collections.abc import Mapping

import torch
from mr2.data import CsmData, SpatialDimension

from mr1.model.phantom import MAP_NAMES, make_voxels, maps_shape
from mr1.pdg.data import VoxelMotion, Voxels, VoxelShape


@dataclasses.dataclass(frozen=True, eq=False)
class ThroughPlaneFlow:
    """Flow along z through the slices of a sequence, see `mr1.model.flow` for the conventions."""

    velocity: torch.Tensor | float
    """Velocity along z [m/s], a scalar or a map `(y, x)`; positive towards +z. May require gradients."""


@dataclasses.dataclass(frozen=True, eq=False)
class FlowVoxels:
    """The spin packets of a flow, ready for `mr1.pdg.execute`."""

    voxels: Voxels
    """The packets, at their positions at the center of the first pulse."""
    motion: VoxelMotion
    """Positions of the packets over time."""
    window: tuple[float, float]
    """The window, from the lower to the upper edge of the field of view along z [m]."""


def flow_voxels(
    maps: Mapping[str, torch.Tensor | None],
    fov: SpatialDimension[float],
    flow: ThroughPlaneFlow,
    duration: float,
    csm: CsmData | torch.Tensor | None = None,
    voxel_shape: VoxelShape = 'sinc',
    m0_threshold: float | None = 1e-6,
    samples: int = 1,
    *,
    start_time: float = 0.0,
) -> FlowVoxels:
    """Get the spin packets of maps in which spins flow along z, see `mr1.model.flow` for the conventions.

    Parameters
    ----------
    maps
        Parameter maps by name as for `mr1.model.make_voxels`, broadcastable to `(*tissues, z, y, x)`; without
        exchange.
    fov
        Field of view [m]: the window is ``fov.z`` thick.
    flow
        The flow.
    duration
        Duration of the sequence from the center of the first pulse [s]: the column extends upstream by the
        distance the fluid moves in this time.
    csm
        Coil sensitivities `(coils, 1, y, x)` or `CsmData`, constant along z. None: one homogeneous coil.
    voxel_shape
        Intra-voxel dephasing model of the packets, see `mr1.pdg.data.Voxels.dephasing`.
    m0_threshold
        Drop voxels with ``|m0|`` (and ``|initial|``) at or below this value, see `mr1.model.make_voxels`.
    samples
        Packets per voxel along z.
    start_time
        Start of the first pulse [s] relative to its center, zero for instantaneous pulses.

    Returns
    -------
        The packets, their motion and the bounds of the window.
    """
    if maps.get('exchange') is not None:
        raise ValueError('Flow does not support exchange between pools')
    shape = maps_shape(maps)
    tissues, (nz, ny, nx) = math.prod(shape[:-3]), shape[-3:]
    device = maps['m0'].device  # ty: ignore[missing-union-attribute]
    velocity = torch.as_tensor(flow.velocity, device=device, dtype=torch.float64)
    if velocity.ndim not in (0, 2):
        raise ValueError(f'The velocity must be a scalar or a map (y, x), got shape {tuple(velocity.shape)}')
    velocity = velocity.expand(ny, nx)
    thickness = fov.z / nz
    window = ((-(nz // 2) - 0.5) * thickness, (nz - nz // 2 - 0.5) * thickness)

    # The column extends beyond both edges by whole voxels with the properties of the edge voxels. Keep the voxels
    # whose packets cross the window during the sequence: an interval of rows per column, before materializing any.
    speed = velocity.detach().flatten()
    start, end = speed * start_time, speed * duration
    extent = thickness / 2 * (samples - 1) / samples  # from the center of a voxel to its outer packets
    first = torch.ceil((window[0] - extent - torch.maximum(start, end)) / thickness).long() + nz // 2
    last = torch.floor((window[1] + extent - torch.minimum(start, end)) / thickness).long() + nz // 2
    rows_per_column = (last - first + 1).clamp(min=0)
    column = torch.repeat_interleave(torch.arange(ny * nx, device=device), rows_per_column)
    start = torch.cumsum(rows_per_column, 0) - rows_per_column
    row = first[column] + torch.arange(len(column), device=device) - start[column]  # rows of the maps, any integer
    y, x = column // nx, column % nx
    gathered = {
        name: value.to(device).expand(shape).reshape(tissues, nz, ny, nx)[:, row.clamp(0, nz - 1), y, x]
        for name in MAP_NAMES
        if name != 'exchange' and (value := maps.get(name)) is not None
    }  # (tissues, voxels)
    magnetization = gathered['m0'].detach().abs()
    if 'initial' in gathered:
        magnetization = torch.maximum(magnetization, gathered['initial'].detach().abs())
    threshold = -1.0 if m0_threshold is None else m0_threshold
    tissue, index = (magnetization > threshold).nonzero().unbind(1)
    flat = {name: value[tissue, index] for name, value in gathered.items()}
    row, y, x = row[index], y[index], x[index]

    # The parameters of the voxels as a column along z; their positions and voxel size are those of the maps.
    voxels = make_voxels(
        {name: value[:, None, None] for name, value in flat.items()},
        SpatialDimension(thickness * len(index), fov.y, fov.x),
        voxel_shape=voxel_shape,
        m0_threshold=None,
        slice_samples=samples,
    )
    dtype = voxels.dtype
    subrow = torch.arange(samples, device=device, dtype=torch.float64) + 0.5
    within = (subrow / samples - 0.5) * thickness
    center = torch.stack((row - nz // 2, y - ny // 2, x - nx // 2), -1).double()
    center = center * center.new_tensor((thickness, fov.y / ny, fov.x / nx))
    pos = center.repeat_interleave(samples, 0)
    pos[:, 0] += within.repeat(len(index))
    # Each packet crosses the slab once. Use the same half-open interval for RF and readout.
    speed = velocity[y, x].repeat_interleave(samples)
    # Count half-packet offsets so that simultaneous entries and exits use identical times.
    offset = (row[:, None] * samples + subrow).flatten()
    upstream = torch.where(speed > 0, offset, nz * samples - offset)
    moving = speed != 0
    magnitude = torch.where(moving, speed.abs(), 1.0) * samples / thickness
    entry = torch.where(moving, -upstream / magnitude, -torch.inf)
    exit_time = torch.where(moving, (nz * samples - upstream) / magnitude, torch.inf)
    speed = speed.to(dtype)
    pos = pos.to(dtype)
    nyquist = torch.tensor((samples * nz, ny, nx), dtype=dtype, device=device) / (
        2 * torch.tensor(fov.zyx, dtype=dtype, device=device)
    )
    coil = voxels.coil
    if csm is not None:
        data = csm.data if isinstance(csm, CsmData) else csm
        if data.ndim < 4 or math.prod(data.shape[:-4]) != 1 or data.shape[-3] != 1:
            raise ValueError(
                f'Through-plane flow requires coil sensitivities shaped (coils, 1, y, x), got {tuple(data.shape)}'
            )
        planar = data.reshape(data.shape[-4], *data.shape[-2:]).to(device=device, dtype=voxels.complex_dtype)
        coil = planar.expand(-1, ny, nx)[:, y, x].repeat_interleave(samples, 1)
    component = None if tissues == 1 else tissue.repeat_interleave(samples)
    voxels = dataclasses.replace(
        voxels, pos=pos, nyquist=nyquist, coil=coil, component=component, residence=torch.stack((entry, exit_time))
    )
    axis = torch.tensor((1.0, 0.0, 0.0), dtype=dtype, device=device)
    reference = voxels.pos

    def motion(time: torch.Tensor) -> torch.Tensor:
        return reference + time.to(dtype)[:, None, None] * (speed[:, None] * axis)

    return FlowVoxels(voxels, motion, window)
