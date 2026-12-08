from __future__ import annotations

import re
import warnings
from collections.abc import Callable
from types import SimpleNamespace
from typing import TYPE_CHECKING, Any, Literal, TextIO, cast

import numpy as np

from pypulseq.calc_duration import calc_duration
from pypulseq.calc_rf_center import calc_rf_center
from pypulseq.compress_shape import compress_shape

if TYPE_CHECKING:
    from pypulseq.Sequence.sequence import Sequence
from pypulseq.decompress_shape import decompress_shape
from pypulseq.event_lib import EventLibrary
from pypulseq.supported_labels_rf_use import get_supported_labels

LineOrEof = str | Literal[-1]
DefinitionValue = str | float | np.ndarray


def read(self: Sequence, path: str, detect_rf_use: bool | None = None, remove_duplicates: bool = True) -> None:
    """
    Load sequence from file - read the given filename and load sequence data into sequence object.

    See also `pypulseq.Sequence.write_seq.write()`.

    Parameters
    ----------
    path : Path
        Path of sequence file to be read.
    detect_rf_use : bool, default=None
        Boolean flag to let the function infer the currently missing flags concerning the intended use of the RF pulses
        (excitation, refocusing, etc). These are important for the k-space trajectory calculation.
        Default is True for versions prior 1.5.0.
    remove_duplicates: bool, default=True
        Remove duplicate events from the sequence after reading.

    Raises
    ------
    FileNotFoundError
        If no sequence file is found at `path`.
    RuntimeError
        If incompatible sequence files are attempted to be loaded.
    ValueError
        If unexpected sections are encountered when loading a sequence file.
    """
    try:
        input_file = open(path)
    except FileNotFoundError as e:
        raise FileNotFoundError(e) from e

    # Event libraries
    self.adc_library = EventLibrary()
    self.grad_library = EventLibrary()
    self.label_inc_library = EventLibrary()
    self.label_set_library = EventLibrary()
    self.rf_library = EventLibrary()
    self.rotation_library = EventLibrary()
    self.shape_library = EventLibrary()
    self.trigger_library = EventLibrary()
    self.rf_shim_library = EventLibrary()

    # Raster times
    self.grad_raster_time = self.system.grad_raster_time
    self.rf_raster_time = self.system.rf_raster_time
    self.adc_raster_time = self.system.adc_raster_time
    self.block_duration_raster = self.system.block_duration_raster
    self.block_events = {}
    self.definitions = {}
    self.extension_string_idx = []
    self.extension_numeric_idx = []

    file_version_combined = 0

    # Load data from file
    while True:
        section = __skip_comments(input_file)
        if section == -1:
            break
        if section == '[DEFINITIONS]':
            self.definitions = __read_definitions(input_file)

            # Gradient raster time
            if 'GradientRasterTime' in self.definitions:
                self.grad_raster_time = cast(float, self.definitions['GradientRasterTime'])

            # Radio frequency raster time
            if 'RadiofrequencyRasterTime' in self.definitions:
                self.rf_raster_time = cast(float, self.definitions['RadiofrequencyRasterTime'])

            # ADC raster time
            if 'AdcRasterTime' in self.definitions:
                self.adc_raster_time = cast(float, self.definitions['AdcRasterTime'])

            # Block duration raster
            if 'BlockDurationRaster' in self.definitions:
                self.block_duration_raster = cast(float, self.definitions['BlockDurationRaster'])
            else:
                warnings.warn(f'No BlockDurationRaster found in file. Using default of {self.block_duration_raster}.')

        elif section == '[SIGNATURE]':
            temp_sign_defs = __read_definitions(input_file)
            if 'Type' in temp_sign_defs:
                self.signature_type = str(temp_sign_defs['Type'])
            if 'Hash' in temp_sign_defs:
                self.signature_value = str(temp_sign_defs['Hash'])
                self.signature_file = 'text'
        elif section == '[VERSION]':
            file_version_major, file_version_minor, file_version_revision = __read_version(input_file)
            file_version_combined = 1000000 * file_version_major + 1000 * file_version_minor + file_version_revision

            # Check if file version is higher than version of the installed PyPulseq package
            package_version_combined = (
                1000000 * self.version_major + 1000 * self.version_minor + int(self.version_revision)
            )
            if file_version_combined > package_version_combined:
                warnings.warn(
                    f'File version {file_version_major}.{file_version_minor}.{file_version_revision} is higher than '
                    f'installed package version {self.version_major}.{self.version_minor}.{self.version_revision}. '
                    f'This may cause parsing errors.'
                )

            if file_version_combined < 1002000:
                raise RuntimeError(
                    f'Unsupported version {file_version_major}.{file_version_minor}.{file_version_revision}, only file '
                    f'format revision 1.2.0 and above are supported.'
                )

            if file_version_combined < 1004001:
                warnings.warn(
                    f'Loading older Pulseq format file (version '
                    f'{file_version_major}.{file_version_minor}.{file_version_revision}) some code may function not as '
                    f'expected'
                )

            if detect_rf_use is None:
                detect_rf_use = file_version_combined < 1005000

            if file_version_combined >= 1005000 and detect_rf_use:
                warnings.warn('Option detectRFuse is not supported for file format version 1.5.0 and above')
                detect_rf_use = False

        elif section == '[BLOCKS]':
            if file_version_major == 0:
                raise RuntimeError('Pulseq file MUST include [VERSION] section prior to [BLOCKS] section')
            result = __read_blocks(
                input_file,
                block_duration_raster=self.block_duration_raster,
                version_combined=file_version_combined,
            )
            self.block_events, self.block_durations, delay_ind_temp = result
        elif section == '[RF]':
            if file_version_combined >= 1005000:  # 1.5.x format
                self.rf_library = __read_events(
                    input_file,
                    (1, 1, 1, 1, 1e-6, 1e-6, 1, 1, 1, 1, np.nan),
                    event_library=self.rf_library,
                )
            elif file_version_combined >= 1004000:  # 1.4.x format
                self.rf_library = __read_events(
                    input_file,
                    (1, 1, 1, 1, 1e-6, 1, 1),
                    event_library=self.rf_library,
                )
            else:  # 1.3.x and below
                self.rf_library = __read_events(input_file, (1, 1, 1, 1e-6, 1, 1), event_library=self.rf_library)

        elif section == '[GRADIENTS]':
            if file_version_combined >= 1005000:  # 1.5.x format
                self.grad_library = __read_events(input_file, (1, 1, 1, 1, 1, 1e-6), 'g', self.grad_library)
            elif file_version_combined >= 1004000:  # 1.4.x format
                self.grad_library = __read_events(input_file, (1, 1, 1, 1e-6), 'g', self.grad_library)
            else:  # 1.3.x and below
                self.grad_library = __read_events(input_file, (1, 1, 1e-6), 'g', self.grad_library)
        elif section == '[TRAP]':
            self.grad_library = __read_events(input_file, (1, 1e-6, 1e-6, 1e-6, 1e-6), 't', self.grad_library)
        elif section == '[ADC]':
            if file_version_combined >= 1005000:  # 1.5.x format
                self.adc_library = __read_events(
                    input_file,
                    (1, 1e-9, 1e-6, 1, 1, 1, 1, 1),
                    event_library=self.adc_library,
                    append=self.system.adc_dead_time,
                )
            else:  # 1.4.x format and below
                self.adc_library = __read_events(
                    input_file, (1, 1e-9, 1e-6, 1, 1), event_library=self.adc_library, append=self.system.adc_dead_time
                )
        elif section == '[DELAYS]':
            if file_version_combined >= 1004000:
                raise RuntimeError('Pulseq file revision 1.4.0 and above MUST NOT contain [DELAYS] section')
            temp_delay_library = __read_events(input_file, (1e-6,))
        elif section == '[SHAPES]':
            self.shape_library = __read_shapes(input_file, file_version_major == 1 and file_version_minor < 4)
        elif section == '[EXTENSIONS]':
            self.extensions_library = __read_events(input_file)
        else:
            if section[:18] == 'extension TRIGGERS':
                extension_id = int(section[18:])
                self.set_extension_string_ID('TRIGGERS', extension_id)
                self.trigger_library = __read_events(input_file, (1, 1, 1e-6, 1e-6), event_library=self.trigger_library)
            elif section[:18] == 'extension LABELSET':
                extension_id = int(section[18:])
                self.set_extension_string_ID('LABELSET', extension_id)

                def l1(s: str) -> int:
                    return int(s)

                def l2(s: str) -> int:
                    labels = get_supported_labels()
                    if s not in labels:
                        input_file.close()
                        raise ValueError(
                            f'Unknown label {s!r} encountered while reading the file. '
                            'Register it first with pypulseq.add_supported_label().'
                        )
                    return labels.index(s) + 1

                self.label_set_library = __read_and_parse_events(input_file, l1, l2)
            elif section[:18] == 'extension LABELINC':
                extension_id = int(section[18:])
                self.set_extension_string_ID('LABELINC', extension_id)

                def l1(s: str) -> int:
                    return int(s)

                def l2(s: str) -> int:
                    labels = get_supported_labels()
                    if s not in labels:
                        input_file.close()
                        raise ValueError(
                            f'Unknown label {s!r} encountered while reading the file. '
                            'Register it first with pypulseq.add_supported_label().'
                        )
                    return labels.index(s) + 1

                self.label_inc_library = __read_and_parse_events(input_file, l1, l2)
            elif section[:16] == 'extension DELAYS':
                extension_id = int(section[16:])
                self.set_extension_string_ID('DELAYS', extension_id)
                self.soft_delay_library = __read_and_parse_events(
                    input_file, int, lambda ofs: 1e-6 * int(ofs), int, str
                )
                # Map numIDs to soft delay hints
                for d in self.soft_delay_library.data.values():
                    if d[3] not in self.soft_delay_hints:
                        self.soft_delay_hints[d[3]] = d[0]
            elif section[:18] == 'extension RF_SHIMS':
                extension_id = int(section[18:])
                self.set_extension_string_ID('RF_SHIMS', extension_id)
                try:
                    self.rf_shim_library = __read_and_parse_events(input_file, preproc=__preproc_rf_shim_data)
                except ValueError:
                    input_file.close()
                    raise
            elif section[:19] == 'extension ROTATIONS':
                extension_id = int(section[19:])
                self.set_extension_string_ID('ROTATIONS', extension_id)
                self.rotation_library = __read_events(input_file, (1, 1, 1, 1), event_library=self.rotation_library)
                # Normalize the rotation quaternions
                for k in self.rotation_library.data:
                    q = np.asarray(self.rotation_library.data[k], dtype=float)
                    norm = np.linalg.norm(q)
                    if norm == 0:
                        raise ValueError('Invalid rotation quaternion in the ROTATIONS extension data')
                    self.rotation_library.update(k, None, tuple(q / norm))
            else:
                raise ValueError(f'Unknown section code: {section}')

    input_file.close()  # Close file

    # Fix sequence data imported from older versions
    # a special case for ADCs as the format for them has only been updated once (in v1.5.0)
    # we have to do it first because seq.getBlock is used in the next version porting code section (version_combined < 1004000)
    if file_version_combined < 1005000:
        # scan though the ADCs and add empty phase shape IDs
        for i in self.adc_library.data:
            d = self.adc_library.data[i]
            self.adc_library.update(
                i,
                None,
                (*d[:3], np.float64(0), np.float64(0), *d[3:5], np.float64(0)),
            )  # add empty freqPPM, phasePPM and phase_id fields

    # Fix blocks, gradients and RF objects imported from older versions (< v1.4.0)
    if file_version_combined < 1004000:
        # Fix definitions which are be missing in older files
        if 'GradientRasterTime' not in self.definitions:
            warnings.warn(f'No GradientRasterTime found in file. Using default of {self.grad_raster_time}.')
            self.set_definition('GradientRasterTime', self.grad_raster_time)
        if 'RadiofrequencyRasterTime' not in self.definitions:
            warnings.warn(f'No RadiofrequencyRasterTime found in file. Using default of {self.rf_raster_time}.')
            self.set_definition('RadiofrequencyRasterTime', self.rf_raster_time)
        if 'AdcRasterTime' not in self.definitions:
            warnings.warn(f'No AdcRasterTime found in file. Using default of {self.adc_raster_time}.')
            self.set_definition('AdcRasterTime', self.adc_raster_time)
        if 'BlockDurationRaster' not in self.definitions:
            warnings.warn(f'No BlockDurationRaster found in file. Using default of {self.block_duration_raster}.')
            self.set_definition('BlockDurationRaster', self.block_duration_raster)

        # Scan through RF objects
        self.rf_library.type = dict.fromkeys(self.rf_library.type.keys(), 'u')
        for i in self.rf_library.data:
            d = self.rf_library.data[i]
            rf = self.rf_from_lib_data(
                (*d[:3], np.float64(0), np.float64(0), d[3], np.float64(0), np.float64(0), *d[4:6], 'u')
            )
            rf.__delattr__('center')
            center, _ = calc_rf_center(rf)
            self.rf_library.update(
                i,
                None,
                (*d[:3], np.float64(0), center, d[3], np.float64(0), np.float64(0), *d[4:6], 'u'),
            )  # 0 between [3] and [4:6] are the freq_ppm and phase_ppm

        # Scan through the gradient objects and update 't'-s (trapezoids) und 'g'-s (free-shape gradients)
        for i in self.grad_library.data:
            if self.grad_library.type[i] == 't':
                if self.grad_library.data[i][1] == 0:  # noqa: SIM102
                    if abs(self.grad_library.data[i][0]) == 0 and self.grad_library.data[i][2] > 0:
                        d = self.grad_library.data[i]
                        self.grad_library.update(
                            i,
                            None,
                            (d[0], self.grad_raster_time, d[2] - self.grad_raster_time, *d[3:5]),
                            self.grad_library.type[i],
                        )

                if self.grad_library.data[i][3] == 0:  # noqa: SIM102
                    if abs(self.grad_library.data[i][0]) == 0 and self.grad_library.data[i][2] > 0:
                        d = self.grad_library.data[i]
                        self.grad_library.update(
                            i,
                            None,
                            (*d[:2], d[2] - self.grad_raster_time, self.grad_raster_time, d[4]),
                            self.grad_library.type[i],
                        )

            if self.grad_library.type[i] == 'g':
                d = self.grad_library.data[i]
                self.grad_library.update(
                    i,
                    None,
                    (d[0], None, None, d[1], np.float64(0), d[2]),
                    self.grad_library.type[i],
                )

        # For versions prior to 1.4.0 block_durations have not been initialized
        self.block_durations = {}
        # Scan through blocks and calculate durations
        for block_counter in self.block_events:
            # Insert delay as temporary block_duration
            self.block_durations[block_counter] = 0.0
            if delay_ind_temp[block_counter] > 0:
                self.block_durations[block_counter] = temp_delay_library.data[delay_ind_temp[block_counter]][0]

            block = self.get_block(block_counter)
            # Calculate actual block duration
            self.block_durations[block_counter] = calc_duration(block)

    elif file_version_combined < 1005000:
        # Port from v1.4.x : RF, ADC and GRAD objects need to be updated
        # this needs to be done on the level of the libraries, because get_block will fail

        # Scan though the RFs and add center, freq_ppm, phase_ppm and use fields
        self.rf_library.type = dict.fromkeys(self.rf_library.type.keys(), 'u')
        for i in self.rf_library.data:
            # Use goes into the type field, and this is done separately
            d = self.rf_library.data[i]
            rf = self.rf_from_lib_data((*d[:4], np.float64(0), d[4], np.float64(0), np.float64(0), *d[5:7]), 'u')
            rf.__delattr__('center')
            center, _ = calc_rf_center(rf)
            self.rf_library.update(
                i,
                None,
                (*d[:4], center, d[4], np.float64(0), np.float64(0), *d[5:7], 'u'),
            )  # 0 between [4] and [5:7] are the freqPPM and phasePPM

        # Scan through the gradient objects and update 'g'-s (free-shape gradients)
        for i in self.grad_library.data:
            if self.grad_library.type[i] == 'g':
                d = self.grad_library.data[i]
                self.grad_library.update(
                    i,
                    None,
                    (d[0], None, None, *d[1:4]),
                    self.grad_library.type[i],
                )  # We use None to label the non-initialized first/last fields. These will be restored in the code below

    # Another run through for all older versions
    if file_version_combined < 1005000:
        # TODO: Is it possible to avoid expensive get_block calls here?
        grad_channels = ['gx', 'gy', 'gz']
        grad_prev_last = np.zeros(len(grad_channels))
        for block_counter in self.block_events:
            block = self.get_block(block_counter)
            block_duration = block.block_duration
            # We also need to keep track of the event IDs because some PyPulseq files written by external software may contain
            # repeated entries so searching by content will fail
            event_idx = self.block_events[block_counter]
            processed_grad_ids = np.zeros(len(grad_channels))
            # Update the objects by filling in the 'first' and 'last' attributes not yet contained in the Pulseq file
            for j in range(len(grad_channels)):
                grad = getattr(block, grad_channels[j])
                if grad is None:
                    grad_prev_last[j] = 0.0
                    continue

                if grad.type == 'grad':
                    if grad.delay > 0:
                        grad_prev_last[j] = 0.0

                    # go to next channel, if grad.first is already set
                    if hasattr(grad, 'first') and grad.first is not None:
                        continue

                    # if grad.first is not set, set it to the last value of the previous gradient
                    grad.first = grad_prev_last[j]

                    # extended trapezoid: use last value of the gradient waveform as grad.last
                    if grad.time_id != 0:
                        grad.last = grad.waveform[-1]
                        grad_duration = grad.delay + grad.tt[-1]
                    # arbitrary gradients: interpolate grad.last from the gradient waveform
                    else:
                        # use a linear extrapolation identical to the one used in the make_arbitrary_grad.py file
                        grad.last = (3 * grad.waveform[-1] - grad.waveform[-2]) * 0.5
                        grad_duration = grad.delay + len(grad.waveform) * self.grad_raster_time

                    # Set grad_prev_last to 0 if gradient does not end at block boundary
                    eps = np.finfo(np.float64).eps
                    if grad_duration + eps < block_duration:
                        grad_prev_last[j] = 0.0
                    # Update grad_prev_last for the next iteration if gradient ends at block boundary
                    else:
                        grad_prev_last[j] = grad.last

                    # Recover amplitude from library data
                    amplitude_id = event_idx[j + 2]
                    if j > 0 and any(processed_grad_ids[: j + 1] == amplitude_id):
                        continue  # avoid repeated updates if the same gradient is applied on different gradient axes
                    processed_grad_ids[j] = amplitude_id
                    amplitude = self.grad_library.data[amplitude_id][0]

                    # Update the grad_library with the new grad.first and grad.last values
                    new_data = (
                        amplitude,
                        grad.first,
                        grad.last,
                        grad.shape_id,
                        grad.time_id,
                        grad.delay,
                    )
                    self.grad_library.update_data(amplitude_id, None, new_data, 'g')

                else:
                    grad_prev_last[j] = 0.0

    if detect_rf_use:
        # Find the RF pulses, list flip angles, and work around the current (rev 1.2.0) Pulseq file format limitation
        # that the RF pulse use is not stored in the file
        for k in self.rf_library.data:
            lib_data = self.rf_library.data[k]
            rf = self.rf_from_lib_data(lib_data)
            flip_deg = np.abs(np.sum(rf.signal[:-1] * (rf.t[1:] - rf.t[:-1]))) * 360
            offresonance_ppm = 1e6 * rf.freq_offset / self.system.B0 / self.system.gamma
            if flip_deg < 90.01:  # Add 0.01 degree to account for rounding errors encountered in very short RF pulses
                self.rf_library.type[k] = 'e'
            else:
                if rf.shape_dur > 6e-3 and -3.5 <= offresonance_ppm <= -3.4:  # Approx -3.45
                    self.rf_library.type[k] = 's'  # Saturation (fat-sat)
                else:
                    self.rf_library.type[k] = 'r'
            self.rf_library.data[k] = lib_data

            # Clear block cache for all blocks that contain the modified RF event
            for block_counter, events in self.block_events.items():
                if events[1] == k:
                    del self.block_cache[block_counter]

    # When removing duplicates, remove and remap events in the sequence without
    # creating a copy.
    if remove_duplicates:
        self.remove_duplicates(in_place=True)


def __read_definitions(input_file: TextIO) -> dict[str, float | int | list | np.ndarray | str | tuple]:
    """
    Read the [DEFINITIONS] section of a sequence fil and return a map of key/value entries.

    Parameters
    ----------
    input_file : file object
        Sequence file.

    Returns
    -------
    definitions : dict{str, str}
        Dict object containing key value pairs of definitions.
    """
    definitions: dict[str, float | int | list | np.ndarray | str | tuple] = {}
    line = __skip_comments(input_file)
    while line != -1 and not (line == '' or line[0] == '#'):
        tok = line.split(' ')
        try:  # Try converting every element into a float
            [float(x) for x in tok[1:]]
            value_array = np.array(tok[1:], dtype=float)
            value: DefinitionValue
            if len(value_array) == 1:  # Avoid array structure for single elements
                value = float(value_array[0])
            else:
                value = value_array
            definitions[tok[0]] = value
        except ValueError:  # Try clause did not work!
            definitions[tok[0]] = line[len(tok[0]) + 1 :].strip()
        line = __strip_line(input_file)

    return definitions


def __read_version(input_file: TextIO) -> tuple[int, int, int]:
    """
     Read the [VERSION] section of a sequence file.

    Parameters
    ----------
    input_file : file object
        Sequence file.

    Returns
    -------
    tuple
        Major, minor and revision number.
    """
    line = __strip_line(input_file)
    major, minor, revision = 0, 0, 0
    while isinstance(line, str) and line != '' and line[0] != '#':
        tok = line.split(' ')
        if tok[0] == 'major':
            major = int(tok[1])
        elif tok[0] == 'minor':
            minor = int(tok[1])
        elif tok[0] == 'revision':
            if len(tok[1]) != 1:  # Example: x.y.zpostN
                tok[1] = tok[1][0]
            revision = int(tok[1])
        else:
            raise RuntimeError(f'Incompatible version. Expected: {major}{minor}{revision}')
        line = __strip_line(input_file)

    return major, minor, revision


def __read_blocks(
    input_file: TextIO, block_duration_raster: float, version_combined: int
) -> tuple[dict[int, np.ndarray], dict[int, float], dict[int, int]]:
    """
    Read the [BLOCKS] section of a sequence file and return the event table.

    Parameters
    ----------
    input_file : file
        Sequence file

    Returns
    -------
    event_table : dict
        Dict object containing key value pairs of Pulseq block ID and block definition.
    block_durations : list
        Block durations.
    delay_idx : list
        Delay IDs.
    """
    event_table: dict[int, np.ndarray] = {}
    block_durations: dict[int, float] = {}
    delay_idx: dict[int, int] = {}
    line = __strip_line(input_file)

    while isinstance(line, str) and line != '' and line != '#':
        block_events = np.asarray(line.split(), dtype=int)

        block_id = int(block_events[0])
        if version_combined <= 1002001:
            event_table[block_id] = np.array([0, *block_events[2:], 0])
        else:
            event_table[block_id] = np.array([0, *block_events[2:]])

        delay_id = block_id
        if version_combined >= 1004000:
            block_durations[delay_id] = block_events[1] * block_duration_raster
        else:
            delay_idx[delay_id] = block_events[1]

        line = __strip_line(input_file)

    return event_table, block_durations, delay_idx


def __read_events(
    input_file: TextIO,
    scale: tuple[float, ...] | None = None,
    event_type: str = '',
    event_library: EventLibrary | None = None,
    append: float | None = None,
) -> EventLibrary:
    """
    Read an event section of a sequence file and return a library of events.

    Parameters
    ----------
    input_file : file object
        Sequence file.
    scale : list, default=(1,)
        Scale elements according to column vector scale.
    event_type : str, default=str()
        Attach the type string to elements of the library.
    event_library : EventLibrary, default=EventLibrary()
        Append new events to the given library.

    Returns
    -------
    event_library : EventLibrary
        Event library containing Pulseq events.
    """
    if event_library is None:
        event_library = EventLibrary()

    # New in v1.5.0 : generate format string; NaN labels character param(s) for 'use' attribute
    line, scale_array, format_spec = __read_format(input_file, scale)
    data_mask: np.ndarray | None = np.isfinite(scale_array)
    type_idx_array = np.where(np.logical_not(data_mask))[0]

    type_idx: int | None
    if len(type_idx_array) > 1:
        raise ValueError('Only one type field (marked as NaN) can be provided in scale.')
    if len(type_idx_array) == 0:
        type_idx = None
        data_mask = None
    else:
        type_idx = type_idx_array.item()

    while isinstance(line, str) and line != '' and line != '#':
        parsed_data = __fromstring(line, format_spec)
        event_id = int(parsed_data[0])

        if type_idx is not None:
            event_type = str(parsed_data[type_idx + 1])  # Need +1 because of the event_id in the first position

        data_values = parsed_data[1:]
        data: tuple[Any, ...] = tuple(
            data_values[n] * scale_array[n] if not isinstance(data_values[n], str) else data_values[n]
            for n in range(len(data_values))
        )

        if append is not None:
            data = (*data, append)

        if data_mask is not None:
            data = tuple(np.asarray(data, dtype=object)[data_mask])

        if event_type == '' and type_idx is None:
            event_library.insert(key_id=event_id, new_data=data)
        else:
            event_library.insert(key_id=event_id, new_data=data, data_type=event_type)

        line = __strip_line(input_file)

    return event_library


def __read_and_parse_events(input_file: TextIO, *args: Callable, preproc: Callable | None = None) -> EventLibrary:
    """
    Read an event section of a sequence file and return a library of events.

    Event data elements are converted using the provided parser(s). Default parser is `__str2num()`.

    Parameters
    ----------
    input_file : file
    args : Callable
        Event parsers.
    preproc : Callable, optional
        Event data pre-processor, applied to the parsed data of each event.

    Returns
    -------
    EventLibrary
        Library of events parsed from the events section of a sequence file.
    """
    event_library = EventLibrary()
    line = __strip_line(input_file)

    while isinstance(line, str) and line != '' and line != '#':
        list_of_data_str = re.split(r'(\s+)', line)
        list_of_data_str = [d for d in list_of_data_str if d != ' ']
        data = []  # np.zeros(len(list_of_data_str) - 1, dtype=np.int32)
        event_id = int(list_of_data_str[0])
        for i in range(1, len(list_of_data_str)):
            if i > len(args):
                data.append(__str2num(list_of_data_str[i]))
            else:
                data.append(args[i - 1](list_of_data_str[i]))

        if preproc is not None:
            data = preproc(data)

        event_library.insert(key_id=event_id, new_data=data)
        line = __strip_line(input_file)

    return event_library


def __read_shapes(input_file: TextIO, force_convert_uncompressed: bool) -> EventLibrary:
    """
    Read the [SHAPES] section of a sequence file and return a library of shapes.

    Parameters
    ----------
    input_file : file

    Returns
    -------
    shape_library : EventLibrary
        `EventLibrary` object containing shape definitions.
    """
    shape_library = EventLibrary(numpy_data=True)

    line = __skip_comments(input_file)

    while line != -1 and (line != '' or line[0:8] == 'shape_id'):
        tok = line.split(' ')
        shape_id = int(tok[1])
        line = __skip_comments(input_file)
        if line == -1:
            break
        tok = line.split(' ')
        num_samples = int(tok[1])
        shape_values: list[float] = []
        line = __skip_comments(input_file)
        while line != -1 and line != '' and line != '#':
            shape_values.append(float(line))
            line = __strip_line(input_file)

        eof_reached = line == -1
        if not eof_reached:
            line = __skip_comments(input_file, stop_before_section=True)

        # Check if conversion is needed: in v1.4.x we use length(data)==num_samples
        # As a marker for the uncompressed (stored) data. In older versions this condition could occur by chance
        shape_data: np.ndarray
        if force_convert_uncompressed and len(shape_values) == num_samples:
            shape = SimpleNamespace()
            shape.data = shape_values
            shape.num_samples = num_samples
            shape = compress_shape(decompress_shape(shape, force_decompression=True))
            shape_data = np.array([shape.num_samples, *shape.data])
        else:
            shape_values.insert(0, num_samples)
            shape_data = np.asarray(shape_values)
        shape_library.insert(key_id=shape_id, new_data=shape_data)

        if eof_reached:
            break
    return shape_library


def __skip_comments(input_file: TextIO, stop_before_section: bool = False) -> LineOrEof:
    """
    Read lines of skipping blank lines and comments and return the next non-comment line.

    Parameters
    ----------
    input_file : file

    Returns
    -------
    line : str
        First line in `input_file` after skipping one '#' comment block. Note: File pointer is remembered, so
        successive calls work as expected.
    """
    temp_pos = input_file.tell()
    line = __strip_line(input_file)
    while line != -1 and (line == '' or line[0] == '#'):
        temp_pos = input_file.tell()
        line = __strip_line(input_file)

    next_line: LineOrEof
    if line != -1:
        if stop_before_section and line[0] == '[':
            input_file.seek(temp_pos, 0)
            next_line = ''
        else:
            next_line = line
    else:
        next_line = -1

    return next_line


def __strip_line(input_file: TextIO) -> LineOrEof:
    """
    Removes spaces and newline whitespaces.

    Parameters
    ----------
    input_file : file

    Returns
    -------
    line : str
        First line in input_file after spaces and newline whitespaces have been removed. Note: File pointer is
        remembered, and hence successive calls work as expected. Returns -1 for eof.
    """
    line = input_file.readline()  # If line is an empty string, end of the file has been reached
    return line.strip() if line != '' else -1


def __read_format(input_file: TextIO, scale: tuple[float, ...] | None) -> tuple[LineOrEof, np.ndarray, list[str]]:
    """
    Generate a format specifier list based on the scale vector.

    '%f' for numeric values, '%s' for string (NaN in scale).

    Parameters
    ----------
    input_file: file
        Input text
    scale : list, default=(1,)
        Scale elements according to column vector scale.

    Returns
    -------
    line : str
        First line in input_file after spaces and newline whitespaces have been removed. Note: File pointer is
        remembered, and hence successive calls work as expected. Returns -1 for eof.
    scale : tuple[float]
        Scaling factor for each element in input line.
        Defaults to one for each numeric element.
    format : list[str]
        List of format tokens for each field (excluding the event ID).

    """
    line = __strip_line(input_file)

    if scale is None:
        if not isinstance(line, str):
            raise ValueError('Unexpected end of file while reading event format')
        tok = line.strip().split()
        scale = (len(tok) - 1) * (1.0,)

    scale_array = np.array(scale, dtype=float)
    is_num = np.isfinite(scale_array)
    format_spec = ['%f' if value else '%s' for value in is_num]

    return line, scale_array, format_spec


def __fromstring(line: str, format_spec: list) -> list:
    """
    Parse a line of text using a dynamic format specification.

    Parameters
    ----------
    line : str
        Input line (e.g., ['23', '1.0', '2.0', '3.0', 'u'])
    format_spec : list[str]
        Format list like ['%f', '%f', '%f', '%f', '%s']

    Returns
    -------
    data : list
        Parsed data.

    """
    tok = line.strip().split()
    if len(tok) != len(format_spec) + 1:
        raise ValueError('Mismatch between number of tokens and format spec')

    format_spec = ['%f', *format_spec]
    data: list[float | str] = []

    for i, fmt in enumerate(format_spec):
        if fmt == '%f':
            data.append(float(tok[i]))
        elif fmt == '%s':
            data.append(tok[i])
        else:
            raise ValueError(f'Unsupported format: {fmt}')

    return data


def __preproc_rf_shim_data(data: list) -> tuple[float, ...]:
    if len(data) != 2 * int(data[0]) + 1:
        raise ValueError('Error reading RF shim extension data')
    return tuple(float(d) for d in data[1:])


def __str2num(value: str) -> int | float:
    try:
        return int(value)
    except ValueError:
        return float(value)
