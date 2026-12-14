"""Constants of the Pulseq file format."""

from mr1.seq.system import RASTERS

USE_LETTERS = {
    'e': 'excitation',
    'r': 'refocusing',
    'i': 'inversion',
    's': 'saturation',
    'p': 'preparation',
    'o': 'other',
    'u': 'undefined',
}
"""Pulseq RF use letters."""

EXTENSIONS = {
    'LABELSET': '# id value label',
    'LABELINC': '# id value label',
    'TRIGGERS': '# id type channel delay (us) duration (us)',
    'DELAYS': '# id num offset (us) factor hint',
    'ROTATIONS': '# id RotQuat0 RotQuatX RotQuatY RotQuatZ',
    'RF_SHIMS': '# id num_chan magn_c1 phase_c1 magn_c2 phase_c2 ...',
}
"""Extensions mr1 reads and writes, with the comment the writer puts above each table."""

__all__ = ['EXTENSIONS', 'RASTERS', 'USE_LETTERS']
