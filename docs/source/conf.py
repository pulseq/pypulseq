import importlib
import inspect
import pkgutil
import re
import shutil
from pathlib import Path

import pypulseq
from pypulseq import __version__
from sphinx.util import logging

project = 'PyPulseq'
copyright = '2019-2026, PyPulseq maintainers'
author = 'PyPulseq maintainers'
version = release = __version__

extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.autosummary',
    'sphinx.ext.napoleon',
    'sphinx.ext.intersphinx',
    'sphinx.ext.viewcode',
    'sphinx.ext.mathjax',
    'sphinx_autodoc_typehints',
    'sphinx_copybutton',
    'myst_nb',
]

autosummary_generate = True
autosummary_imported_members = True
autodoc_member_order = 'groupwise'
templates_path = ['_templates']

napoleon_use_param = True
napoleon_use_rtype = False

intersphinx_mapping = {
    'python': ('https://docs.python.org/3', None),
    'numpy': ('https://numpy.org/doc/stable/', None),
    'scipy': ('https://docs.scipy.org/doc/scipy/', None),
    'matplotlib': ('https://matplotlib.org/stable/', None),
}

nb_execution_mode = 'force'
nb_execution_raise_on_error = True
nb_execution_timeout = 300
myst_enable_extensions = ['amsmath', 'dollarmath']

html_theme = 'furo'
html_logo = '_static/logo_transparent.png'
html_title = f'PyPulseq {release}'
html_static_path = ['_static']

exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store']


def module_defined_members(module_name, names):
    module = importlib.import_module(module_name)
    top_level = importlib.import_module('pypulseq')
    filtered = []

    for name in names:
        try:
            obj = getattr(module, name)
        except AttributeError:
            continue
        if inspect.ismodule(obj):
            continue
        if getattr(obj, '__module__', module_name) != module_name:
            continue
        if getattr(top_level, name, None) is obj:
            continue
        filtered.append(name)
    return filtered


def _additional_module_names():
    package = importlib.import_module('pypulseq')
    for module_info in pkgutil.walk_packages(package.__path__, 'pypulseq.'):
        try:
            module = importlib.import_module(module_info.name)
        except Exception:
            continue
        if inspect.ismodule(module):
            yield module_info.name


def _defined_members_map():
    return {
        module_name: module_defined_members(module_name, dir(importlib.import_module(module_name)))
        for module_name in _additional_module_names()
    }


autosummary_context = {'defined_members': _defined_members_map()}

_TUTORIALS_TOCTREE = """.. toctree::
   :maxdepth: 1
   :glob:

   _tutorials/*
"""


def _sync_tutorials(app):
    repository = Path(app.srcdir).parents[1]
    source = repository / 'examples' / 'tutorials'
    destination = Path(app.srcdir) / '_tutorials'

    if destination.exists():
        shutil.rmtree(destination)
    if source.exists():
        shutil.copytree(
            source,
            destination,
            ignore=shutil.ignore_patterns('*.seq', '.ipynb_checkpoints'),
        )


def _remove_empty_tutorials_toctree(app, docname, source):
    if docname != 'tutorials':
        return

    tutorials = Path(app.srcdir) / '_tutorials'
    tutorial_sources = (
        path.is_file() and path.suffix in {'.ipynb', '.rst', '.md'}
        for path in tutorials.iterdir()
    ) if tutorials.exists() else ()
    if not any(tutorial_sources):
        source[0] = source[0].replace(_TUTORIALS_TOCTREE, '')


def _check_api_completeness(app):
    api = (Path(app.srcdir) / 'api.rst').read_text(encoding='utf-8')
    documented = set(re.findall(r'^\s+(pypulseq\.[\w.]+)\s*$', api, re.MULTILINE))
    for name, obj in vars(pypulseq).items():
        if name.startswith('_') or not (inspect.isfunction(obj) or inspect.isclass(obj)):
            continue
        if f'pypulseq.{name}' not in documented:
            logging.getLogger(__name__).warning('Public name pypulseq.%s is missing from docs/source/api.rst', name)


def setup(app):
    _sync_tutorials(app)
    app.connect('builder-inited', _check_api_completeness)
    app.connect('source-read', _remove_empty_tutorials_toctree)
