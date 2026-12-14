# mr1

Build [Pulseq](https://pulseq.github.io/) sequences in PyTorch, simulate the MR signal and
differentiate it with respect to the sequence or the tissue. The simulation runs on CPU and CUDA
and returns k-space tensors or [mr2](https://github.com/fzimmermann89/mr2) data for reconstruction.

## Installation

Install from the repository root with a Rust toolchain available to build the phase graph extension.

```bash
uv pip install -e .
```

Use `uv pip install -e '.[pypulseq]'` to import pypulseq objects or
`uv pip install -e '.[dev]'` for tests, notebooks and linters.

## Differentiate a radial FLASH acquisition

How does the signal energy change with repetition time? Pass a tensor for TR and differentiate
through sequence construction and simulation.

```python
import torch

import mr1
from mr1.library import radial_flash

tr = torch.tensor(0.012, requires_grad=True)  # seconds
seq = radial_flash(tr=tr, n_spokes=4, n_readout=16, n_dummy_excitations=0)
model = mr1.PDGSignalModel(seq)

m0 = torch.ones(1, 1, 16, 16)
t1, t2 = torch.tensor(1.0), torch.tensor(0.1)  # seconds
(kspace,) = model(m0, t1, t2)
energy = kspace.abs().square().sum()
energy.backward()
print(tr.grad)
```

The sequence includes a noise scan before the first RF pulse. The simulator reports that it
skips this readout because there is no excited signal yet.

For a complete simulation and reconstruction, see [quickstart.py](examples/quickstart.py).
[optimize_flip_angles.py](examples/optimize_flip_angles.py) uses gradients to optimize an echo train.

## Build or import a sequence

The [sequence library](docs/library.md) includes radial, spiral, EPI and mapping sequences
adapted from [mrseq](https://github.com/PTB-MR/mrseq). Its reusable parts are sequences too.
Combine them with `+` or build individual blocks with `import mr1.seq as pp`.

- Read a Pulseq file with `pp.Sequence.read('scan.seq')` or convert a pypulseq object with
  `pp.Sequence.from_pypulseq(seq)`. See the [migration guide](docs/migrating_from_pypulseq.md).
- Edit event tensors directly. A block lasts until its last event ends, subject to
  `min_duration`. The duration and the times returned by `seq.rf_times()` and `seq.adc_times()`
  follow those edits.
- Check timing, gradient limits and Siemens interpreter rules with `seq.check()` before
  writing the sequence with `seq.write('scan.seq')`.

Library sequences round times to the scanner raster and pass gradients straight through rounding.
For continuous timing, build your own sequence with `pp.Opts.continuous()`, give sampled pulses
and gradients an explicit `dwell`, then use `seq.snap(system)` to put it on the scanner rasters.

For RF design, use `pp.rf.slr`, `pp.rf.small_tip` or `pp.rf.spsp`. Check the resulting rotation
with `pp.rf.profile`. See the [pulse design examples](examples/README.md).

## Simulate tissue maps

`PDGSignalModel` uses phase distribution graphs
([Endres et al., 2024](https://doi.org/10.1002/mrm.30055)), introduced by
[MRzero](https://github.com/MRsources/MRzero-Core). The Rust prepass builds the graph and
PyTorch evaluates it. Alongside M0, T1 and T2, the model accepts T2′, diffusion, B0, B1
and coil sensitivity maps.

By default the model samples each voxel at its center. To resolve the slice profile, set
`slice_samples` to sample along z and choose a field of view that extends beyond the slice.

Use `mr1.SimPhantom.from_pools` for multiple chemical species. Each pool starts at `initial`
and relaxes toward `m0`. Exchange transfers longitudinal magnetization between pools.
The model evaluates shaped pulses at each pool's off-resonance. Set `max_pulse_segment`
to include relaxation and exchange within long pulses.

For reconstruction, `model.kdata(...)` and `mr1.simulate(seq, phantom)` return mr2 `KData`
with the trajectory, readout start times and dwell times.

## Differentiation

Use `backward()` for a scalar objective. For many samples and a few parameters, use
`torch.func.jvp` or `jacfwd`. For second derivatives, differentiate a forward derivative,
for example with `jacrev(jacfwd(f))`. The adjoint itself cannot be differentiated again,
so double backward and `torch.func.hessian` are unsupported.
See [cramer_rao.py](examples/cramer_rao.py) for a forward-mode Jacobian of a complex signal.

The trajectory in `model.kdata(...)` stays attached to the sequence. For mr2
`DirectReconstruction`, compute density compensation from a detached trajectory with
`DcfData.from_traj_voronoi(kdata.traj.detach())`.

## Phase conventions

Pulseq multiplies the RF shape by `exp(i (phase + 2π f t))`. The receiver demodulates with
`exp(−i (phase + 2π f t))`. Time starts at the beginning of the RF shape or ADC respectively.
The phase of `relative_b1` adds to the RF phase.

Scanner spins precess as `exp(+2πi (f t + k·r))`. The simulation returns the conjugate,
`exp(−2πi (f t + k·r))`, matching mr2's convention when reading scanner data.
With a receiver phase of π/2, a pulse about x gives a positive real signal.

## License

BSD-3-Clause, see [LICENSE](LICENSE). Parts follow pypulseq ([LICENSES/MIT.txt](LICENSES/MIT.txt))
and mrseq ([LICENSES/Apache-2.0.txt](LICENSES/Apache-2.0.txt)).
