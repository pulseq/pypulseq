"""Tests for RF shims: the Pulseq RF_SHIMS extension and multichannel transmit in the simulation."""

import cmath
import dataclasses
import math
from pathlib import Path

import pytest
import torch

import mr1
import mr1.seq as ms
from mr1.model import make_voxels
from mr1.pdg import Pruning, Tissue, build_plan, execute, lower
from mr1.seq import Block, Sequence
from mr1.seq.pulseq import PulseqError, format_sequence, parse
from tests import bloch
from tests.helper import N, disk, maps, pulse
from tests.sequences import flash
from tests.test_pulses import column, point_voxels, pulseq_conventions, relative_error, spin_echo


def transmit_maps(n: int = N) -> torch.Tensor:
    """Two transmit channels `(2, 1, n, n)`: homogeneous, and a phase ramp with a magnitude gradient."""
    x = torch.linspace(-1, 1, n)
    second = (0.8 + 0.3 * x) * torch.exp(2j * x)
    return torch.stack((torch.ones(1, n, n, dtype=torch.complex64), second.expand(1, n, n).to(torch.complex64)))


def shimmed(seq: Sequence, weights: list[list[complex]]) -> Sequence:
    """Give the RF blocks of a sequence shims, cycling through the weights; each distinct weight one object."""
    shims = [ms.make_rf_shim(w) for w in weights]
    rf_blocks = [k for k, b in enumerate(seq) if b.rf is not None]
    blocks = list(seq.blocks)
    for count, k in enumerate(rf_blocks):
        blocks[k] = blocks[k].replace(rf_shim=shims[count % len(shims)])
    return Sequence(blocks, definitions=seq.definitions, system=seq.system)


def test_make_rf_shim_and_blocks() -> None:
    shim = ms.make_rf_shim([1, 1j])
    assert shim.weights.dtype == torch.complex128 and shim.channels == 2
    assert ms.make_rf_shim(torch.tensor([0.5, 2.0])).weights.dtype == torch.float32  # a tensor stays as it is
    with pytest.raises(TypeError, match='real or complex'):
        ms.RFShim(torch.tensor([1, 2]))
    assert ms.make_rf_shim([1, 2]).weights.dtype == torch.complex128
    with pytest.raises(ValueError, match='channels'):
        ms.RFShim(torch.ones(2, 2, dtype=torch.complex128))
    with pytest.raises(ValueError, match='channels'):
        ms.make_rf_shim([[1.0, 0.0], [0.5, 1.57]])  # (channels, 2) magnitude and phase, as MRzero: not flattened
    with pytest.raises(ValueError, match='channels'):
        ms.make_rf_shim([])
    block = Block.from_events(pulse(0.3, 1e-4), shim)
    assert block.rf_shim is not None and block.rf_shim is not shim  # a snapshot, as all events
    assert 'rf_shim' in repr(block) and block.replace().rf_shim is block.rf_shim
    assert float(block.duration) == pytest.approx(1e-4)  # a shim does not last
    assert Block.from_events(block).rf_shim is not None  # a block among the events adds its shim
    with pytest.raises(ValueError, match='only one rf_shim'):
        Block.from_events(pulse(0.3, 1e-4), shim, shim)
    assert ms.align(left=[pulse(0.3, 1e-4), shim])[1] is shim
    weights = torch.tensor([1.0, 0.5j], dtype=torch.complex128, requires_grad=True)
    leaf = ms.RFShim(weights)
    seq = Sequence([Block(rf=pulse(0.3, 1e-4), rf_shim=leaf), Block(rf=pulse(0.3, 1e-4), rf_shim=leaf)])
    assert seq.parameters() == [weights]
    clone = seq.clone()
    assert clone[0].rf_shim is clone[1].rf_shim and clone[0].rf_shim is not leaf  # shared stays shared
    assert clone[0].rf_shim is not None and clone[0].rf_shim.weights.requires_grad
    converted = seq.to(torch.float32)[0].rf_shim
    assert converted is not None and converted.weights.dtype == torch.complex64


def test_roundtrip_keeps_shims(tmp_path: Path) -> None:
    first, second = ms.make_rf_shim([1, cmath.exp(2.1j)]), ms.make_rf_shim([0.7, 0.25 * cmath.exp(-2.5j), -1])
    seq = Sequence(system=ms.Opts())
    seq.add_block(pulse(0.3, 1e-4), first)
    seq.add_block(pulse(0.3, 1e-4), first)
    seq.add_block(pulse(0.5, 2e-4), second)
    seq.add_block(ms.make_delay(1e-3), second)  # no effect without RF, but kept
    seq.add_block(ms.make_adc(8, duration=1e-3))
    text = format_sequence(seq)
    assert 'revision 1' in text and 'extension RF_SHIMS' in text
    assert 'RequiredExtensions' not in text  # interpreters may ignore shims, as MATLAB Pulseq writes them
    assert '2 3 0.7 0 0.25 -2.5 1 3.14159265' in text  # id, channels, magnitude and phase pairs
    negated = Sequence([Block(rf=pulse(0.3, 1e-4), rf_shim=ms.RFShim(-torch.tensor([1.0, 0.0j])))])
    assert '1 2 1 3.14159265 0 0' in format_sequence(negated)  # -1 - 0j: phase π, as MATLAB's angle
    seq.write(tmp_path / 'shims.seq')
    loaded = Sequence.read(tmp_path / 'shims.seq')
    assert loaded[0].rf_shim is loaded[1].rf_shim and loaded[2].rf_shim is loaded[3].rf_shim  # one per ID
    assert loaded[4].rf_shim is None
    for ours, read in zip(seq, loaded, strict=True):
        if ours.rf_shim is not None:
            assert read.rf_shim is not None
            torch.testing.assert_close(read.rf_shim.weights, ours.rf_shim.weights, atol=1e-8, rtol=0)
    assert format_sequence(loaded) == text
    assert 'revision 0' in format_sequence(Sequence([Block(rf=pulse(0.3, 1e-4))]))


@pytest.mark.parametrize(
    ('row', 'match'),
    [('1 2 1 0 1', 'RF_SHIMS'), ('1 0', 'RF_SHIMS'), ('1 1.5 1 0 1 0', 'channel count'), ('1 2 1 0 1 x', 'numbers')],
)
def test_invalid_rf_shims(row: str, match: str) -> None:
    text = format_sequence(Sequence([Block(rf=pulse(0.3, 1e-4), rf_shim=ms.make_rf_shim([1, 1j]))]))
    with pytest.raises(PulseqError, match=match):
        parse(text.replace('1 2 1 0 1 1.57079633', row).split('\n[SIGNATURE]')[0])


def test_one_shim_per_block() -> None:
    text = format_sequence(Sequence([Block(rf=pulse(0.3, 1e-4), rf_shim=ms.make_rf_shim([1, 1j]))]))
    text = text.split('\n[SIGNATURE]')[0].replace('1 6 1 0', '1 6 1 2\n2 6 1 0')
    with pytest.raises(PulseqError, match='at most one RF_SHIMS'):
        parse(text)


def test_lowering_gives_the_shim_of_every_repetition() -> None:
    """The distinct weights in the engine's sense of rotation (conjugated), 1 for pulses without a shim."""
    blocks = [
        Block(rf=pulse(0.3, 4e-4), rf_shim=ms.make_rf_shim([0.5, 1j])),
        Block(rf=pulse(0.3, 1e-4)),
        Block(min_duration=1e-3, rf_shim=ms.make_rf_shim([3, 3])),  # no RF: no effect
        Block(rf=pulse(0.3, 1e-4), rf_shim=ms.make_rf_shim([2, -1])),
        Block(rf=pulse(0.3, 1e-4), rf_shim=ms.make_rf_shim([0.5, 1j])),  # equal values share a row
        Block(adc=ms.ADC(num_samples=4, dwell=1e-5)),
    ]
    events = lower(Sequence(blocks))
    expected = torch.tensor([[0.5, -1j], [1, 1], [2, -1]], dtype=torch.complex128)
    assert events.rf_shims is not None and events.rf_shim_index == (0, 1, 2, 0)
    torch.testing.assert_close(events.rf_shims, expected)
    segmented = lower(Sequence(blocks), max_segment=1e-4)  # the segments of the first pulse share its shim
    assert segmented.rf_shim_index == (0, 0, 0, 0, 1, 2, 0)
    assert lower(Sequence([Block(rf=pulse(0.3, 1e-4)), blocks[-1]])).rf_shims is None
    blocks[1] = Block(rf=pulse(0.3, 1e-4), rf_shim=ms.make_rf_shim([1, 1, 1]))
    with pytest.raises(ValueError, match='same number of channels'):
        lower(Sequence(blocks))
    with pytest.raises(ValueError, match='rf_shim_index'):
        dataclasses.replace(events, rf_shim_index=(0, 1))
    with pytest.raises(ValueError, match='rf_shims needs shape'):
        dataclasses.replace(events, rf_shims=torch.ones(3, 0, dtype=torch.complex128))


def test_shaped_pulses_with_shims_match_bloch() -> None:
    """Each pulse plays its own field Σ_c w_c B1_c; the unshimmed pulse plays all channels with weight 1."""
    t1 = t2 = math.inf
    pos, b0, b1 = column('cpu')
    pos, b0, b1 = pos.double(), b0.double(), b1.to(torch.complex128)
    z = pos[:, 0] / pos[:, 0].abs().max()
    transmit = torch.stack((torch.ones_like(b1), (0.7 + 0.2 * z) * torch.exp(1.5j * z)))  # engine's sense, as b1
    voxels = dataclasses.replace(point_voxels(pos, b0, b1, t1, t2), transmit=transmit)
    for weights in ([[0.6, 0.5j]], [[0.6, 0.5j], [1.2, -0.4]]):
        seq = shimmed(spin_echo(), weights)
        conjugated = torch.stack([b.rf_shim.weights.conj() for b in seq if b.rf_shim is not None])
        reference = bloch.simulate(seq, pos, b0, conjugated @ transmit * b1, t1, t2)
        for max_segment in (None, 5e-4):  # the segments of a pulse play its shim
            events = lower(seq, max_segment)
            plan = build_plan(events, [Tissue(t1, t2)], pruning=Pruning.none())
            with torch.no_grad():
                assert relative_error(execute(plan, events, voxels), reference) < 1e-10
    events = lower(spin_echo())
    reference = bloch.simulate(spin_echo(), pos, b0, transmit.sum(0) * b1, t1, t2)
    with torch.no_grad():
        signal = execute(build_plan(events, [Tissue(t1, t2)], pruning=Pruning.none()), events, voxels)
    assert relative_error(signal, reference) < 1e-10


def test_shims_follow_pulseq() -> None:
    """Against a reference that reads the events as Pulseq defines them.

    A weight multiplies the RF signal of its channel, so its phase adds to the pulse phase; the field of a channel
    is a map like a complex relative B1.
    """
    pos, b0, b1 = column('cpu')
    pos, b0, b1 = pos.double(), 20 * b0.double(), b1.to(torch.complex128)
    z = pos[:, 0] / pos[:, 0].abs().max()
    transmit = torch.stack((torch.ones_like(b1), (0.7 + 0.2 * z) * torch.exp(1.5j * z)))  # as Pulseq: phase adds
    weights = [[0.6 * cmath.exp(0.4j), 0.5j], [1.2, 0.4 * cmath.exp(-2j)]]
    seq = shimmed(pulseq_conventions(), weights)
    played = torch.tensor(weights, dtype=torch.complex128) @ transmit * b1
    reference = bloch.simulate_pulseq(seq, pos, b0, played)
    voxels = point_voxels(pos, b0, b1.conj(), math.inf, math.inf)  # the engine's sense of rotation
    voxels = dataclasses.replace(voxels, transmit=transmit.conj())
    events = lower(seq)
    with torch.no_grad():
        signal = execute(build_plan(events, [Tissue(math.inf, math.inf)], pruning=Pruning.none()), events, voxels)
    assert relative_error(signal, -1j * reference.conj()) < 1e-9
    # make_voxels takes the maps as Pulseq sees them
    from_maps = make_voxels(maps(), flash(N).fov, None, transmit=transmit_maps())  # type: ignore[arg-type]
    assert from_maps.transmit is not None
    torch.testing.assert_close(from_maps.transmit[1], transmit_maps()[1].flatten()[disk().flatten() > 0].conj())


@pytest.mark.parametrize('pulses', ['shaped', 'instantaneous'])
def test_a_constant_shim_is_a_relative_b1(pulses: str) -> None:
    weights = [0.8 * cmath.exp(0.3j), 0.4 * cmath.exp(-1j)]
    transmit = transmit_maps()
    field = (torch.tensor(weights, dtype=torch.complex64)[:, None, None, None] * transmit).sum(0)
    seq = shimmed(flash(N), [weights])
    shim = mr1.PDGSignalModel(seq, transmit=transmit, pulses=pulses)(**maps())[0]  # type: ignore[arg-type]
    reference = mr1.PDGSignalModel(flash(N), pulses=pulses)(**maps(relative_b1=field))[0]  # type: ignore[arg-type]
    torch.testing.assert_close(shim, reference, rtol=1e-4, atol=1e-4)
    without_shims = mr1.PDGSignalModel(flash(N), transmit=transmit, pulses=pulses)(**maps())[0]  # type: ignore[arg-type]
    reference = mr1.PDGSignalModel(flash(N), pulses=pulses)(**maps(relative_b1=transmit.sum(0)))[0]  # type: ignore[arg-type]
    torch.testing.assert_close(without_shims, reference, rtol=1e-4, atol=1e-4)


def test_the_phase_of_a_weight_is_a_phase_offset() -> None:
    """As in MATLAB Pulseq, a weight m·e^(iφ) multiplies the channel's RF signal: φ adds like the phase offset."""
    offset = flash(N)
    offset.blocks = [
        b if b.rf is None else b.replace(rf=b.rf.replace(phase_offset=b.rf.phase_offset + 0.9)) for b in offset
    ]
    expected = mr1.PDGSignalModel(offset)(**maps())[0]
    shim = mr1.PDGSignalModel(shimmed(flash(N), [[cmath.exp(0.9j)]]))(**maps())[0]
    torch.testing.assert_close(shim, expected, rtol=1e-4, atol=1e-4)


def test_prepass_follows_the_shims() -> None:
    """A shim that turns a pulse off leaves the graph as without that pulse."""
    voxels = make_voxels(maps(), flash(N).fov, None, transmit=transmit_maps())  # type: ignore[arg-type]
    blocks = [
        Block(rf=pulse(math.pi / 2, 1e-4), min_duration=2e-3),
        Block(gx=ms.make_trapezoid('x', area=1e3, duration=1e-3), min_duration=2e-3),
        Block(rf=pulse(math.pi / 2, 1e-4), rf_shim=ms.make_rf_shim([0, 0]), min_duration=2e-3),
        Block(adc=ms.ADC(num_samples=4, dwell=1e-5)),
    ]
    off = build_plan(lower(Sequence(blocks)), [Tissue(1.0, 0.1)], voxels)
    alone = build_plan(lower(Sequence([*blocks[:2], Block(min_duration=2e-3), blocks[3]])), [Tissue(1.0, 0.1)], voxels)
    on = Sequence([*blocks[:2], Block(rf=pulse(math.pi / 2, 1e-4), min_duration=2e-3), blocks[3]])
    assert off.state_count < build_plan(lower(on), [Tissue(1.0, 0.1)], voxels).state_count
    assert off.state_count - off.layer_starts[2] == alone.state_count - alone.layer_starts[1]  # the last layer


def test_prepass_with_shims_keeps_the_states_that_matter() -> None:
    """With different shims per pulse, the default pruning stays close to keeping every state."""
    transmit = transmit_maps()
    seq = shimmed(flash(N), [[0.8, 0.3j], [1, -0.5], [0.2, 1j]])
    exact = mr1.PDGSignalModel(seq, transmit=transmit, pruning=Pruning.none())(**maps())[0]
    pruned = mr1.PDGSignalModel(seq, transmit=transmit)(**maps())[0]
    assert relative_error(pruned, exact) < 1e-2


def test_the_prepass_sees_the_phase_of_a_shim() -> None:
    """Shims of opposite sign change the plan like pulse phases of π, also without transmit maps."""
    voxels = make_voxels(maps(), flash(N).fov, None)  # type: ignore[arg-type]
    seq = flash(N)
    flipped = Sequence(
        [
            b if b.rf is None or k % 8 else b.replace(rf=b.rf.replace(phase_offset=b.rf.phase_offset + math.pi))
            for k, b in enumerate(seq)
        ]
    )
    shims = Sequence(
        [b if b.rf is None or k % 8 else b.replace(rf_shim=ms.make_rf_shim([-1])) for k, b in enumerate(seq)]
    )
    tissues = [Tissue(1.0, 0.1)]
    expected = build_plan(lower(flipped), tissues, voxels).graph
    plan = build_plan(lower(shims), tissues, voxels).graph
    for name in ('layer_sizes', 'parent', 'edge_source', 'edge_target', 'measured_counts'):
        assert (plan[name] == expected[name]).all(), name


def test_compatibility_without_transmit_maps() -> None:
    """One channel without transmit maps: one-channel shims scale the pulse, other shims are ignored with a warning."""
    reference = mr1.PDGSignalModel(flash(N))(**maps())[0]
    with pytest.warns(UserWarning, match='shims of 2 channels are ignored'):
        ignored = mr1.PDGSignalModel(shimmed(flash(N), [[1, 1j]]))(**maps())[0]
    torch.testing.assert_close(ignored, reference)
    scaled = mr1.PDGSignalModel(shimmed(flash(N), [[0.5j]]))(**maps())[0]
    expected = mr1.PDGSignalModel(flash(N))(**maps(relative_b1=torch.tensor(0.5j)))[0]
    torch.testing.assert_close(scaled, expected)
    with pytest.raises(ValueError, match='2 channels, the transmit field 3'):
        mr1.PDGSignalModel(shimmed(flash(N), [[1, 1j]]), transmit=torch.ones(3, 1, N, N))(**maps())
    with pytest.raises(ValueError, match='channels, z, y, x'):
        mr1.PDGSignalModel(flash(N), transmit=torch.ones(1, N, N))(**maps())
    assert make_voxels(maps(m0=disk()), flash(N).fov, None).transmit is None  # type: ignore[arg-type]


def test_multiple_tissues_with_transmit_maps() -> None:
    """Tissue components, slice samples and the m0 threshold keep each voxel's transmit field."""
    transmit = transmit_maps()
    seq = shimmed(flash(N), [[0.8, 0.3j], [1, -0.5]])
    fat = maps(m0=0.7 * disk(), t1=torch.tensor(0.3), t2=torch.tensor(0.08))
    water = maps(m0=0.5 * disk().flip(-1))
    both = {
        'm0': torch.stack((fat['m0'], water['m0'])),
        't1': torch.tensor([0.3, 1.0])[:, None, None, None],
        't2': torch.tensor([0.08, 0.1])[:, None, None, None],
        't2dash': torch.tensor(0.05),
    }
    for slice_samples in (1, 3):
        model = mr1.PDGSignalModel(seq, transmit=transmit, pruning=Pruning.none(), slice_samples=slice_samples)
        torch.testing.assert_close(model(**both)[0], model(**fat)[0] + model(**water)[0], rtol=1e-4, atol=1e-4)
    phantom = mr1.SimPhantom(**both, fov=flash(N).fov)  # type: ignore[arg-type]
    voxels = phantom.voxels(transmit=transmit)
    assert voxels.transmit is not None and voxels.transmit.shape == (2, len(voxels))


def test_voxels_accept_any_shim_tensor() -> None:
    """Shims on another dtype or lazily conjugated, real B1 and real transmit maps in hand-built voxels."""
    voxels = make_voxels(maps(), flash(N).fov, None)  # type: ignore[arg-type]
    real = dataclasses.replace(voxels, b1=voxels.b1.real)
    shim = torch.tensor([[0.5 + 0.5j], [1.0]], dtype=torch.complex128)
    torch.testing.assert_close(real.transmit_fields(shim.conj())[0], shim.conj().to(torch.complex64) * voxels.b1)
    with_transmit = dataclasses.replace(voxels, transmit=torch.ones(2, len(voxels)))
    torch.testing.assert_close(with_transmit.transmit_fields(None)[0], 2 * voxels.b1[None])
    with pytest.raises(ValueError, match='at least one channel'):
        dataclasses.replace(voxels, transmit=torch.ones(0, len(voxels)))
    with pytest.raises(ValueError, match='channels, z, y, x'):
        make_voxels(maps(), flash(N).fov, None, transmit=torch.ones(0, 1, N, N))  # type: ignore[arg-type]


def test_unshimmed_plans_are_unchanged() -> None:
    """Shims of 1 (one channel, no transmit maps) give the plan of the sequence without shims."""
    voxels = make_voxels(maps(relative_b1=0.8 + 0.3 * disk()), flash(N).fov, None)  # type: ignore[arg-type]
    tissues = [Tissue(1.0, 0.1)]
    expected = build_plan(lower(flash(N)), tissues, voxels).graph
    for weights in ([[1]], [[1], [1.0 + 0j]]):
        plan = build_plan(lower(shimmed(flash(N), weights)), tissues, voxels).graph
        assert expected.keys() == plan.keys()
        assert all((plan[name] == expected[name]).all() for name in expected)


def two_coil_voxels(transmit: torch.Tensor) -> mr1.pdg.Voxels:
    """Point voxels at the isocenter, homogeneous B1 and the given transmit fields `(channels, voxels)`."""
    n = transmit.shape[1]
    pos = torch.zeros(n, 3, dtype=torch.float64)
    b1 = torch.ones(n, dtype=torch.complex128)
    voxels = point_voxels(pos, torch.zeros(n, dtype=torch.float64), b1, 1.0, 0.1)
    return dataclasses.replace(voxels, transmit=transmit.to(torch.complex128))


def pruned_and_exact(seq: Sequence, voxels: mr1.pdg.Voxels) -> tuple[torch.Tensor, torch.Tensor]:
    events = lower(seq)
    tissues = [Tissue(1.0, 0.1)]
    with torch.no_grad():
        pruned = execute(build_plan(events, tissues, voxels), events, voxels)
        exact = execute(build_plan(events, tissues, voxels, Pruning.none()), events, voxels)
    return pruned, exact


def hard_pulse_sequence(*pulses: tuple[float, list[complex]]) -> Sequence:
    """Hard pulses with shims, each followed by a crusher, then a readout."""
    crusher = ms.make_trapezoid('z', area=1e3, duration=1e-3)
    blocks = []
    for angle, weights in pulses:
        blocks += [Block(rf=pulse(angle, 1e-4), rf_shim=ms.make_rf_shim(weights)), Block(gz=crusher)]
    return Sequence([*blocks[:-1], Block(adc=ms.ADC(num_samples=4, dwell=1e-5))])


def test_prepass_covers_overlapping_coils() -> None:
    """An excitation by one coil and a refocusing by another: only where both reach is there an echo."""
    transmit = torch.zeros(2, 12)
    transmit[0, :5] = torch.tensor([1.4, 1.3, 1.2, 1.1, 1.0])
    transmit[1, 4:] = torch.tensor([1.0, 0, 0, 1.1, 1.2, 1.3, 1.4, 1.5])
    seq = hard_pulse_sequence((math.pi / 2, [1, 0]), (math.pi, [0, 1]))
    pruned, exact = pruned_and_exact(seq, two_coil_voxels(transmit))
    assert float(exact.abs().max()) > 0.5
    assert relative_error(pruned, exact) < 1e-2


def test_prepass_covers_relative_phases() -> None:
    """Coils of the same magnitude: the relative phase decides whether echoes add up or cancel."""
    n = 12
    relative = torch.zeros(n)
    relative[[0, n // 2, n - 1]] = math.pi
    transmit = torch.stack((torch.ones(n, dtype=torch.complex128), torch.polar(torch.ones(n), relative)))
    seq = hard_pulse_sequence((math.pi / 4, [1, 0]), (math.pi / 2, [0, 1]), (math.pi / 2, [0, 1]))
    pruned, exact = pruned_and_exact(seq, two_coil_voxels(transmit))
    assert relative_error(pruned, exact) < 1e-2


def test_no_shim_and_a_shim_of_ones_share_a_row() -> None:
    """Constant ones of any dtype share the row of pulses without a shim; trainable ones of equal value do not."""
    trainable = torch.ones(2, requires_grad=True)
    shims = [ms.make_rf_shim([1, 1]), ms.make_rf_shim(torch.ones(2)), ms.make_rf_shim(trainable)]
    seq = Sequence([Block(rf=pulse(0.3, 1e-4)), *(Block(rf=pulse(0.3, 1e-4), rf_shim=s) for s in shims)])
    events = lower(seq)
    assert events.rf_shims is not None and len(events.rf_shims) == 2 and events.rf_shim_index == (0, 0, 0, 1)


def test_ignored_shims_share_one_field() -> None:
    voxels = make_voxels(maps(), flash(N).fov, None)  # type: ignore[arg-type]
    events = lower(shimmed(flash(N), [[1, 1j], [0.5, -1]]))
    with pytest.warns(UserWarning, match='ignored'):
        fields, shim_of = voxels.transmit_fields(events.rf_shims, events.rf_shim_index)
    assert len(fields) == 1 and shim_of == ()


def test_unused_shim_rows_do_not_change_the_plan() -> None:
    """A table with an extra unused row of extreme weights gives the plan of the compact table."""
    voxels = make_voxels(maps(), flash(N).fov, None, transmit=transmit_maps())  # type: ignore[arg-type]
    extreme = torch.tensor([[50.0, -50j]], dtype=torch.complex128)
    tissues = [Tissue(1.0, 0.1)]
    for weights in ([[0.8, 0.3j]], [[0.8, 0.3j], [1, -0.5], [0.2, 1j]]):
        events = lower(shimmed(flash(N), weights))
        assert events.rf_shims is not None
        padded = dataclasses.replace(
            events,
            rf_shims=torch.cat((extreme, events.rf_shims)),
            rf_shim_index=tuple(i + 1 for i in events.rf_shim_index),
        )
        expected = build_plan(events, tissues, voxels).graph
        plan = build_plan(padded, tissues, voxels).graph
        assert all((plan[name] == expected[name]).all() for name in expected), weights


@pytest.mark.parametrize(('pulses', 'max_segment'), [('shaped', 2e-5), ('instantaneous', None)])
def test_gradients_of_shims_and_transmit_maps(pulses: str, max_segment: float | None) -> None:
    """Numerical gradients through the model with a fixed plan: a complex and a real shim, and transmit maps."""
    n = 4
    first = torch.tensor([0.8 + 0.1j, 0.3 - 0.4j], dtype=torch.complex128, requires_grad=True)
    second = torch.tensor([0.5, 0.9], dtype=torch.float64, requires_grad=True)
    transmit = transmit_maps(n).to(torch.complex128).requires_grad_()
    shims = [ms.make_rf_shim(first), ms.make_rf_shim(second)]
    seq = flash(n)
    rf_blocks = [k for k, b in enumerate(seq) if b.rf is not None]
    seq.blocks = [
        b if k not in rf_blocks else b.replace(rf_shim=shims[rf_blocks.index(k) % 2]) for k, b in enumerate(seq)
    ]
    assert seq.parameters() == [first, second]  # a real leaf stays a parameter
    m0 = torch.ones(1, n, n, dtype=torch.float64)
    t1, t2 = torch.tensor(1.0, dtype=torch.float64), torch.tensor(0.1, dtype=torch.float64)
    model = mr1.PDGSignalModel(
        seq,
        voxel_shape='point',
        pulses=pulses,  # type: ignore[arg-type]
        max_pulse_segment=max_segment,
        rebuild='never',
        m0_threshold=None,
        transmit=transmit.detach(),
    )
    model.build_plan(m0, t1, t2)

    def signal(first: torch.Tensor, second: torch.Tensor, transmit: torch.Tensor) -> torch.Tensor:
        shims[0].weights, shims[1].weights = first, second
        model.transmit = transmit
        return torch.view_as_real(model(m0, t1, t2)[0])

    assert torch.autograd.gradcheck(signal, (first, second, transmit), eps=1e-7, atol=1e-6, fast_mode=True)


def test_prepass_voxels_are_bounded() -> None:
    """Many distinct fields: `SHIM_VOXELS` voxels. Voxels that all see the same fields: one."""
    m0 = torch.ones(30, dtype=torch.float64)
    phase = 0.1 * torch.arange(20.0)[:, None] + torch.linspace(0, 3, 30)
    fields = 1 + torch.polar(torch.ones_like(phase), phase).to(torch.complex128)
    assert len(mr1.pdg.graph.shim_voxels(fields, m0)) == mr1.pdg.graph.SHIM_VOXELS
    assert len(mr1.pdg.graph.shim_voxels(torch.ones(20, 30, dtype=torch.complex128), m0)) == 1
