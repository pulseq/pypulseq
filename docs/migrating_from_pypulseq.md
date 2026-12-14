# Migrating pypulseq scripts to `mr1.seq`

A checklist for porting a pypulseq script (e.g. from mrseq) to `mr1.seq`. Every item is a
small, local edit.

## How `mr1.seq` differs

- **Tensors.** Event fields are torch tensors: times in float64 seconds, amplitudes in Hz/m,
  phases in rad. `event.end`, `block.duration` and `seq.duration` are 0-d tensors. They work
  in ordinary arithmetic, `np.` functions, `round()` and f-strings. Use `float(x)` where a
  plain number is needed, e.g. a value returned to a caller.
- **Durations are live properties, not a stored table:**
  - `event.duration`: the duration without the delay;
  - `event.end`: delay + duration + RF ringdown or ADC dead time;
  - `block.duration` and `seq.duration`.

  `seq.duration` sums every block, so call it once, not once per TR. To measure what you
  just added, remember `len(seq)` and use `seq[first:].duration`, which is a slice.
- **Block durations.** A block lasts until its last event ends, at least `block.min_duration`.
  `make_delay(t)` among the events of `add_block` sets the minimum duration, as in pypulseq, or write
  `Block(gx=g, min_duration=t)`; `add_block(..., min_duration=t)` is the same. `block.duration` follows the
  current events, so a block grows when an event gets longer. A file's block durations are read as minimum
  durations; a file whose events do not fit its blocks is refused.
- **Differentiable times.** The makers keep tensor arguments as tensors: times, areas and flip angles,
  e.g. `make_trapezoid('x', area=a, duration=d)` or `make_sinc_pulse(..., duration=d)`. Rounding to a raster
  (`mr1.seq.round_to_raster`, shortest ramps, slice-select delays) passes gradients straight through; only
  counts such as the number of samples stay numbers, and the sample spacing of a pulse follows its duration.
- **Continuous rasters.** A raster time of None is continuous: `Opts.continuous()` has no rasters, so
  times are not rounded while they are optimized. Pulses and arbitrary gradients then need an explicit `dwell`.
  `seq.snap(system)` puts all times on the rasters of `system` (gradients pass straight through), keeping the
  events that already are; the writer needs rasters.
- **Sample spacing.** RF pulses and arbitrary gradients keep their sample spacing as `dwell`, a tensor
  independent of the rasters, so `n · dwell` is a differentiable duration; an oversampled gradient's dwell is
  half the gradient raster. An RF pulse at explicit times (`rf.time`) ends at its last sample, not on the
  RF raster. The writer needs a gradient dwell on the file raster.
- **A sequence is a list of blocks.** `seq.add_block(*events)` is `seq.append(Block.from_events(*events))`.
  `Block.from_events` copies its events, as pypulseq's event library does: changing an event afterwards
  (`rf.phase_offset = ...`, `gy.amplitude = -gy.amplitude`) affects only blocks built later.
  `Block(rf=..., gx=...)` holds the given events themselves. List operations (`append`, `extend`, `+=`,
  slicing) never copy blocks.
- **System defaults.** `Opts()` has the dead times of a typical Siemens scanner: RF dead time 100 µs,
  RF ringdown 30 µs, ADC dead time 10 µs. pypulseq's are 0; a script that relies on them passes
  `rf_dead_time=0, rf_ringdown_time=0, adc_dead_time=0`.
- **Keyword-only arguments.** Makers take their defining arguments positionally and
  everything else by keyword:
  - `make_trapezoid(channel, ...)`, `make_adc(num_samples, ...)`;
  - `make_block_pulse`, `make_sinc_pulse` and `make_gauss_pulse` take `flip_angle`;
  - `make_arbitrary_grad(channel, waveform, ...)`, `make_arbitrary_rf(signal, flip_angle, ...)`;
  - `make_extended_trapezoid(channel, amplitudes, times, ...)`,
    `make_extended_trapezoid_area(channel, ...)`, `make_adiabatic_pulse(pulse_type, ...)`;
  - `make_label(label, value, operation)`, `make_delay(duration)`, `make_trigger(channel, ...)`,
    `make_soft_delay(hint, ...)`;
  - `scale_grad(grad, scale, ...)`, `split_gradient_at(grad, time, ...)`,
    `split_gradient(grad, ...)`, `add_gradients(grads, ...)`.

  For limits and dwell times, `None` means "the system's value"; `0` is no longer that sentinel.

## Edits, one per pattern

| pypulseq | `mr1.seq` |
|---|---|
| `import pypulseq as pp` | `import mr1.seq as pp` |
| `from pypulseq.opts import Opts` | `from mr1.seq import Opts` |
| `from pypulseq.rotate import rotate` | `from mr1.seq import rotate` |
| `pp.Sequence(system)` | `pp.Sequence(system=system)` (arguments after `blocks` are keyword-only) |
| `pp.calc_duration(a)` | `a.end` |
| `pp.calc_duration(a, b, ...)` | `max(a.end, b.end, ...)` (a plain number stays a number) |
| `sum(seq.block_durations.values())` | `seq.duration` |
| `seq.duration()[0]` | `seq.duration` |
| `start = sum(seq.block_durations.values())` … `sum(seq.block_durations.values()) - start` | `first = len(seq)` … `seq[first:].duration` |
| `for i in prep.block_events: seq.add_block(prep.get_block(i))` | `seq += prep` |
| `(seq.get_block(i) for i in seq.block_events)` | `seq` (a sequence is a list of blocks; `seq[i]` is 0-based) |
| `ok, report = seq.check_timing()`; `if ok:` | `report = seq.check_timing()`; `if not report:`; `seq.check()` also checks the gradients and the Siemens interpreter's rules |
| `seq.set_definition('TE', te)`, also `set_definition(key=..., value=...)` | `seq.definitions['TE'] = te` |
| `seq.get_definition('FOV')` | `seq.definitions.get('FOV')` |
| `pp.make_label(label='LIN', type='SET', value=i)` | `pp.make_label('LIN', i)` |
| `pp.make_label(label='LIN', type='INC', value=1)` | `pp.make_label('LIN', 1, 'INC')` |
| `pp.make_delay(d=t)` | `pp.make_delay(t)` |
| `rf.shape_dur`, `grad.shape_dur` | `rf.duration`, `grad.duration` |
| `rf.t`, `grad.tt` | `rf.sample_times`, `grad.sample_times` (after the delay) |
| `system.B0`; `system.gamma * system.B0` | `system.b0`; `system.larmor_frequency` |
| `pp.split_gradient_at(grad=g, time_point=t, ...)` | `pp.split_gradient_at(g, t, ...)` or `time=t` |
| `pp.make_extended_trapezoid_area(area=a, channel=c, grad_start=g0, grad_end=g1, ...)` | `pp.make_extended_trapezoid_area(c, area=a, first=g0, last=g1, ...)` |
| `g, times, amps = pp.make_extended_trapezoid_area(...)` | `g = pp.make_extended_trapezoid_area(...)`; `times, amps = g.sample_times, g.waveform` |
| `make_extended_trapezoid(..., convert_to_arbitrary=True)` or `make_extended_trapezoid_area(..., convert_to_arbitrary=True)` | drop the flag; to join waveforms on the raster, use `g.resample(system.grad_raster_time)` |
| `np.concatenate([g.waveform for g in grads])` with extended trapezoids among `grads` | `np.concatenate([g.resample(system.grad_raster_time) for g in grads])` |
| `pp.make_digital_output_pulse('osc0', ...)` | `pp.make_trigger('osc0', ...)` (input or output is decided by the channel) |
| `pp.make_soft_delay(..., numID=n)` | `pp.make_soft_delay(..., num_id=n)` |
| `pp.calc_rf_center(rf)[0]` | `rf.center` |
| `pp.rotate_3d(*events, rotation=r)` | `pp.rotate(*events, rotation=pp.make_rotation(...))`; or add the rotation to the block for an exact rotation (note `pp.rotate(..., axis='y')` follows pypulseq's left-handed sign, opposite to `make_rotation(axis=[0, 1, 0], ...)`) |
| `pp.traj_to_grad(k, raster)` | `pp.traj_to_grad(k, raster)` (unchanged; also accepts `mr2.data.KTrajectory`) |
| `pp.points_to_waveform(...)` | `make_extended_trapezoid(...).resample(system.grad_raster_time)` |
| `make_arbitrary_rf(..., no_signal_scaling=True)` | not supported; `make_arbitrary_rf` always scales to the flip angle (build an `RF` directly for a raw signal) |
| `make_extended_trapezoid(..., skip_check=True)` | drop the flag; `make_extended_trapezoid` accepts a nonzero start amplitude after a delay |
| `rf, gz = pp.make_arbitrary_rf(..., return_gz=True)` | `rf, gz, gzr = ...`; every pulse maker returns `(rf, gz, gzr)` with `return_gz=True` |
| `seq.apply_soft_delay(TE=...)` | `seq.apply_soft_delay(TE=...)` (unchanged; `seq.soft_delays()` reads current inputs; soft-delay blocks cannot contain RF/gradients/ADCs/delays) |
| `write_sequence(seq, path, create_signature=..., v141_compatibility=...)` | `seq.write(path)`; always Pulseq 1.5 with a signature |
| `x.copy()` on a waveform (numpy-only method) | `x * 1` or `np.array(x)` |
| `(np.arange(n) + 0.5) * adc.dwell` | `adc.dwell * (np.arange(n) + 0.5)`: put the tensor first, so numpy does not build an object array |
| `seq.plot(...)`, `seq.test_report()` | not available; drop them or keep them behind the script's plotting and report flags |

`return_gz=True` stays as in pypulseq for sinc, Gaussian, adiabatic and arbitrary pulses.
`slice_thickness`, `bandwidth` and `time_bw_product` default to `None`.

## Verify a port

1. Build the sequence with the ported script and write it with `seq.write(path)`.
2. If a pypulseq-built `.seq` file exists, compare everything but the comment lines:
   `diff <(grep -v '^#' old.seq) <(grep -v '^#' new.seq)`. In mrseq, all 14 sequences match
   byte for byte.
3. Run `seq.check()`; it should return an empty list. It checks the timing (`seq.check_timing()`), the played
   gradients (continuity, amplitude and slew rate, after rotations) and the rules of the Siemens interpreter.
4. Optionally, simulate the sequence: `mr1.PDGSignalModel(seq)`.

## Building sequences from parts

A `Sequence` is a list of blocks, so parts compose: `seq += preparation`, `seq += readout * n_echoes`,
`seq[first:]`. A helper can return a `Sequence` (a preparation, a readout train) for the caller
to add, instead of taking `seq` and adding blocks to it. Its duration is then `part.duration`.

| pypulseq-style helper | part |
|---|---|
| `seq, duration, t = add_t1_inv_prep(seq, system)` | `prep, t = inversion_prep(system)`, then `seq += prep`; `prep.duration` |
| `seq, times = readout.add_to_seq(seq, n)` | `train, times = echo_train(readout, n, system)`, then `seq += train` |
| a dummy sequence, built only to measure a readout | `pp.Block(min_duration=train.duration)` |

Build a part once and add it as often as needed: the repeats share their blocks, and the
writer stores each event once. `Block.from_events` and `add_block` also take a block among loose events, e.g. to label
one block of a part: `seq.add_block(arms[i], adc, pp.make_label('LIN', i))`.

The sequences in `mr1.library` follow the 14 mrseq sequences this way, with the building blocks in
`mr1.library.parts` (see [library.md](library.md)). With the default parameters, 8 of them write the same
`.seq` files as the ported mrseq scripts; the intentional differences are listed in
[library.md](library.md#differences-from-mrseq).

## Rotations

`pp.rotate` rotates gradients into new gradient events, as pypulseq does; this works with any interpreter.
A rotation in a block (`Block(rotation=pp.make_rotation(...))`) is Pulseq 1.5.1's rotation extension, written
as quaternions like MATLAB's `mr.makeRotation`: the scanner rotates the block's gradients. The Siemens
interpreter build of 2025-04-11 reads rotation matrices instead of quaternions and keeps a rotation active
after its block; with it, use `pp.rotate`.

## RF shims

`pp.make_rf_shim(weights)` is MATLAB Pulseq's `mr.makeRfShim`, which pypulseq does not have: complex transmit
weights for the RF pulse of the block, written as Pulseq 1.5.1's RF_SHIMS extension. pypulseq 1.5.0 cannot read
files with RF shims (nor with rotations).
