import re
import warnings
from functools import partial
from pathlib import Path

import pytest
from pypulseq import Opts, Sequence, make_adc, make_sinc_pulse

MESSAGE = (
    'This function is using the factory default system (Opts.default). '
    'Pass an Opts instance as system or call Opts.set_as_default() to configure system limits.'
)
pytestmark = pytest.mark.filterwarnings(f'always:^{re.escape(MESSAGE)}$:UserWarning')

make_test_adc = partial(make_adc, num_samples=64, duration=1e-3, delay=100e-6)


@pytest.fixture
def factory_default(monkeypatch):
    monkeypatch.setattr(Opts, 'default', Opts.default)
    monkeypatch.setattr(Opts, '_default_is_explicit', Opts._default_is_explicit)
    Opts.reset_default()
    return Opts.default


@pytest.mark.parametrize(
    ('make_event', 'field', 'custom_value'),
    [
        pytest.param(make_test_adc, 'dead_time', 100e-6, id='adc'),
        pytest.param(Sequence, 'grad_raster_time', 20e-6, id='sequence'),
    ],
)
@pytest.mark.parametrize('kwargs', [{}, {'system': None}], ids=['omitted', 'none'])
@pytest.mark.usefixtures('factory_default')
def test_default_system_warning_transitions(make_event, field, custom_value, kwargs):
    with pytest.warns(UserWarning, match=re.escape(MESSAGE)) as caught:
        initial = make_event(**kwargs)
    assert len(caught) == 1
    assert Path(caught[0].filename).samefile(__file__)

    custom = Opts(adc_dead_time=100e-6, grad_raster_time=20e-6)
    custom.set_as_default()
    with warnings.catch_warnings(record=True) as caught:
        configured = make_event(**kwargs)
    assert not caught
    assert getattr(configured, field) == custom_value
    if isinstance(configured, Sequence):
        assert configured.system is not custom

    Opts.reset_default()
    with pytest.warns(UserWarning, match=re.escape(MESSAGE)) as caught:
        reset = make_event(**kwargs)
    assert len(caught) == 1
    assert getattr(reset, field) == getattr(initial, field)


@pytest.mark.parametrize('make_event', [make_test_adc, Sequence], ids=['adc', 'sequence'])
def test_explicit_system_does_not_warn(factory_default, make_event):
    with warnings.catch_warnings(record=True) as caught:
        make_event(system=Opts())
        make_event(system=factory_default)
    assert not caught


@pytest.mark.usefixtures('factory_default')
def test_nested_gradient_creation_warns_once():
    with pytest.warns(UserWarning, match=re.escape(MESSAGE)) as caught:
        make_sinc_pulse(flip_angle=1.0, duration=2e-3, slice_thickness=5e-3, return_gz=True)
    assert len(caught) == 1
