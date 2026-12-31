# fcsfiles.py

# Copyright (c) 2012-2027, Christoph Gohlke
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# 1. Redistributions of source code must retain the above copyright notice,
#    this list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright notice,
#    this list of conditions and the following disclaimer in the documentation
#    and/or other materials provided with the distribution.
#
# 3. Neither the name of the copyright holder nor the names of its
#    contributors may be used to endorse or promote products derived from
#    this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.

# Any code or documentation derived from this source or its documentation,
# including ports, translations, and reimplementations, whether produced by
# humans or AI, MUST retain the above copyright notice and the license text.

"""Read fluorescence correlation spectroscopy (FCS) data files.

Fcsfiles is a Python library to read Carl Zeiss(r) ConfoCor(r) RAW and ASCII
measurement data files.

:Author: `Christoph Gohlke <https://www.cgohlke.com>`_
:License: BSD-3-Clause
:Version: 2027.1.1
:DOI: `10.5281/zenodo.17905094 <https://doi.org/10.5281/zenodo.17905094>`_

Quickstart
----------

Install the fcsfiles package and all dependencies from the
`Python Package Index <https://pypi.org/project/fcsfiles/>`_::

    python -m pip install -U fcsfiles

See `Examples`_ and `Documentation <https://www.cgohlke.com/docs/fcsfiles/>`_
for using the programming interface.

Source code and support are available on
`GitHub <https://github.com/cgohlke/fcsfiles>`_.

Requirements
------------

This revision was tested with the following requirements and dependencies
(other versions may work):

- `CPython <https://www.python.org>`_ 3.12.10, 3.13.17, 3.14.11, 3.15.3 64-bit
- `Numpy <https://pypi.org/project/numpy>`_ 2.6.0

Revisions
---------

2027.1.1

- Fix parsing negative, mixed integer/float, and 1D arrays in ConfoCor3Fcs.
- Fix parsing blank lines and indices greater than 99 in ConfoCor3Fcs.
- Fix reading ConfoCor2Raw files with incomplete last data word.
- Raise ValueError if bin size is less than one clock unit.
- Raise TypeError if fcs_bincount data is not tuple or list.
- Drop support for Python 3.11 and numpy < 2.3.

2026.1.8

- …

Refer to the CHANGES file for older revisions.

Notes
-----

"Carl Zeiss" and "ConfoCor" are registered trademarks of Carl Zeiss, Inc.

The use of this implementation may be subject to patent or license
restrictions.

This module does *not* read flow cytometry standard FCS files.

Examples
--------

Read the CountRateArray from a ConfoCor3 ASCII file as a NumPy array:

>>> fcs = ConfoCor3Fcs('ConfoCor3.fcs')
>>> fcs['FcsData']['FcsEntry'][0]['FcsDataSet']['CountRateArray'].shape
(60000, 2)
>>> print(fcs)  # doctest: +ELLIPSIS, +NORMALIZE_WHITESPACE
Carl Zeiss ConfoCor3 - measurement data file - version 3.0 ANSI
BEGIN FcsData 30000
        Name = Fluorescein
        Comment =
        AverageFlags = Repeat|Position|Average_Fit_Results
        SortOrder = Channel-Repeat-Position-Kinetics
        BEGIN FcsEntry1 10000
...

Read data and metadata from a ConfoCor3 RAW file:

>>> fcs = ConfoCor3Raw('ConfoCor3.raw')
>>> fcs.filename
'f5ee4f36488fca2f89cb6b8626111006_R1_P1_K1_Ch1.raw'
>>> fcs.frequency
20000000
>>> times = fcs.asarray()
>>> int(times[10858])
1199925494
>>> times, bincounts = fcs.asarray(bins=1000)
>>> times.shape
(1000,)
>>> int(bincounts[618])
23
>>> fcs.close()

Read data and metadata from a ConfoCor2 RAW file:

>>> fcs = ConfoCor2Raw('ConfoCor2.raw')
>>> fcs.frequency
20000000
>>> ch0, ch1 = fcs.asarray()
>>> int(ch1[4812432])
999999833
>>> times, ch0, ch1 = fcs.asarray(bins=1000)
>>> times.shape
(1000,)
>>> int(ch1[428])
10095
>>> fcs.close()

"""

from __future__ import annotations

__version__ = '2027.1.1'

__all__ = [
    'ConfoCor2Raw',
    'ConfoCor3Fcs',
    'ConfoCor3Raw',
    '__version__',
    'fcs_bincount',
]

import os
import struct
from typing import TYPE_CHECKING, Any, override

import numpy

if TYPE_CHECKING:
    from collections.abc import Sequence
    from types import TracebackType
    from typing import BinaryIO, Self

    from numpy.typing import NDArray


class ConfoCor3Fcs(dict[str, Any]):
    """Carl Zeiss ConfoCor3 ASCII data file.

    No specification is available. The encoding is 'Windows-1252'.

    Parameters:
        filename:
            Name of file to open.

    """

    HEADER = 'Carl Zeiss ConfoCor3 - measurement data file - version 3.0 ANSI'

    _filepath: str
    _filename: str

    def __init__(self, filename: os.PathLike[Any] | str, /) -> None:
        # read file content and parse into dictionary
        value: Any
        dict.__init__(self)
        filename = os.path.abspath(os.fspath(filename))
        self._filepath, self._filename = os.path.split(filename)
        with open(filename, encoding='Windows-1252') as fh:
            header = fh.read(63)
            if header != ConfoCor3Fcs.HEADER:
                msg = 'not a ConfoCor3 measurement data file'
                raise ValueError(msg)
            fh.readline()
            current = self
            stack = []
            array: list[str] | None = []
            key: str | None = None
            for line in fh:
                line = line.lstrip()  # noqa: PLW2901
                if not line:
                    continue
                if line[0].isdigit() or (array != [] and line[0] in '+-.'):
                    if array is None:
                        array = [line]
                    else:
                        array.append(line)
                    continue
                if array:
                    assert key is not None
                    shape = tuple(int(s) for s in str(current[key]).split())
                    text = ''.join(array)
                    dtype = 'f8' if any(c in text for c in '.eE') else 'i8'
                    ndarray = numpy.fromstring(
                        text, dtype=dtype, sep=' '
                    ).reshape(shape)
                    current[key] = ndarray
                    del ndarray
                    array = []
                elif array is None:
                    # work around https://github.com/numpy/numpy/issues/1714
                    assert key is not None
                    shape = tuple(int(s) for s in str(current[key]).split())
                    current[key] = numpy.zeros(shape)
                    array = []
                if line.startswith('BEGIN'):
                    stack.append(current)
                    _, key, valstr = line.split()
                    key = key.strip()
                    val = {'_value': int(valstr.strip())}
                    if key[-1].isdigit():
                        key = key.rstrip('0123456789')
                        if key in current:
                            current[key].append(val)
                        else:
                            current[key] = [val]
                        current = current[key][-1]
                    else:
                        current[key] = val
                        current = current[key]
                elif line.startswith('END'):
                    current = stack.pop()
                elif '=' in line:
                    key, value = line.split('=', 1)
                    key = key.strip()
                    if key.endswith('ArraySize'):
                        continue
                    if key.endswith('Array'):
                        array = None
                    value = value.strip()
                    if value:
                        for type_t in (int, float, str):
                            try:
                                value = type_t(value)
                                break
                            except (ValueError, TypeError):
                                pass
                    if key[-1].isdigit():
                        key = key.rstrip('0123456789')
                        if key in current:
                            current[key].append(value)
                        else:
                            current[key] = [value]
                    else:
                        current[key] = value

    @override
    def __str__(self) -> str:
        result = [ConfoCor3Fcs.HEADER]

        def append(
            key: str, value: Any, indent: str = '', index: int = -1
        ) -> None:
            # recursively append formatted keys and values to result
            idxstr = str(index + 1) if index >= 0 else ''
            if isinstance(value, dict):
                result.append(f'{indent}BEGIN {key}{idxstr} {value["_value"]}')
                for k, v in value.items():  # sorted(..., key=sortkey) ?
                    append(k, v, indent + '\t')
                result.append(f'{indent}END')
            elif isinstance(value, (list, tuple)):
                for i, val in enumerate(value):
                    append(key, val, indent, i)
            elif isinstance(value, numpy.ndarray):
                size = value.shape[0]
                if size != 1:
                    result.append(f'{indent}{key}Size = {size}')
                result.append(
                    '{}{} = {}'.format(
                        indent, key, ' '.join(str(i) for i in value.shape)
                    )
                )
                fmt = '{}' if value.dtype.kind in 'iu' else '{:.8f}'
                sep = '\t '
                rows = value[:, None] if value.ndim == 1 else value
                result.extend(
                    f'{indent}{sep.join(fmt.format(v) for v in row)}'
                    for row in rows
                )
            elif key != '_value':
                result.append(f'{indent}{key}{idxstr} = {value}')

        def sortkey(item: tuple[str, Any]) -> str:
            # sort dictionary items by key string and value type
            key, value = item
            key = key.lower()
            if isinstance(value, (list, tuple)):
                return '~' + key
            if isinstance(value, numpy.ndarray):
                return '~~' + key
            if isinstance(value, dict):
                return '~~~' + key
            return key

        for key, val in self.items():  # sorted(..., key=sortkey) ?
            append(key, val)
        return '\n'.join(result)

    def close(self) -> None:
        """Do nothing. The file is closed after parsing."""

    def __enter__(self) -> Self:
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_value: BaseException | None,
        traceback: TracebackType | None,
    ) -> None:
        pass


class ConfoCor3Raw:
    """Carl Zeiss ConfoCor3 raw data file.

    Based on "Confocor3 Raw Data Specification. 2 May 2007.
    by efg, Stowers Institute for Medical Research."

    Parameters:
        filename:
            Name of file to open.

    """

    HEADER = b'Carl Zeiss ConfoCor3 - raw data file - version 3.000 - '

    file_identifier: bytes
    """ConfoCor3 file header."""

    channel: int
    """Zero based channel index."""

    measurement_position: int
    """Zero based measurement position."""

    kinetic_index: int
    """Zero based kinetic index."""

    repetition_number: int
    """Zero based repetition number."""

    frequency: int
    """Sampling frequency in Hz."""

    measurement_identifier: str
    """Hex form of four 32-bit little-endian integers without leading zeros.

    It is the same for all channels of the same repetition.
    """

    _fh: BinaryIO
    _filepath: str
    _filename: str

    def __init__(self, filename: os.PathLike[Any] | str) -> None:
        # read file header
        filename = os.path.abspath(filename)
        self._filepath, self._filename = os.path.split(filename)
        self._fh = open(filename, 'rb')  # noqa: SIM115
        header = self._fh.read(64)
        if not header.startswith(ConfoCor3Raw.HEADER):
            self._fh.close()
            msg = 'not a ConfoCor3 raw data file'
            raise ValueError(msg)
        self.file_identifier = header
        try:
            self.channel = int(header.strip().rsplit(b' ', 1)[-1]) - 1
            (
                measureid,
                self.measurement_position,
                self.kinetic_index,
                self.repetition_number,
                self.frequency,
                _,
            ) = struct.unpack('<16sIIII32s', self._fh.read(64))
        except Exception:
            self._fh.close()
            raise
        self.measurement_identifier = ''.join(
            f'{i:x}' for i in struct.unpack('<IIII', measureid)
        )

    @property
    def filename(self) -> str:
        """Normalized name of file from file content."""
        return (
            f'{self.measurement_identifier}'
            f'_R{self.repetition_number + 1}'
            f'_P{self.measurement_position + 1}'
            f'_K{self.kinetic_index + 1}'
            f'_Ch{self.channel + 1}.raw'
        )

    def asarray(
        self, count: int = -1, skip: int = 0, **kwargs: Any
    ) -> NDArray[Any] | tuple[NDArray[Any], NDArray[Any]]:
        """Return data from file, optionally binned.

        Parameters:
            count:
                Number of data words to process.
                By default, all data is processed.
            skip:
                Number of data words to skip at beginning of stream.
            **kwargs
                Optional arguments to :py:func:`fcs_bincount`,
                specifying size or number of bins.

        Returns:
            Event times in detector clock units, or if binning, lower bin
            edges in seconds and number of events in each bin.

        """
        self._fh.seek(128 + skip * 4)
        times = numpy.fromfile(self._fh, dtype='<u4', count=count)
        times = times.astype('u8')
        times = numpy.cumsum(times, out=times)
        if not kwargs:
            return times
        result = fcs_bincount((times,), self.frequency, **kwargs)
        return result[0], result[1][0]

    @override
    def __str__(self) -> str:
        return '\n '.join(
            (
                self.__class__.__name__,
                os.path.normpath(os.path.normcase(self.filename)),
                f'measurement identifier: {self.measurement_identifier}',
                f'sampling frequency: {self.frequency} Hz',
                f'repetition number {self.repetition_number}',
                f'measurement position: {self.measurement_position}',
                f'kinetic index: {self.kinetic_index}',
                f'channel number: {self.channel}',
            )
        )

    def close(self) -> None:
        """Close open file."""
        self._fh.close()

    def __enter__(self) -> Self:
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_value: BaseException | None,
        traceback: TracebackType | None,
    ) -> None:
        self.close()


class ConfoCor2Raw:
    """Carl Zeiss ConfoCor2 raw data file.

    The LSM 510 META - ConfoCor 2 system: an integrated imaging and
    spectroscopic platform for single-molecule detection.
    Weisshart K, Jungel V, and Briddon SJ.
    Curr Pharm Biotechnol. 2004 Apr;5(2):135-54.

    ConfoCor 2 - Description of the Raw Data Format. 03.05.01.
    www.zeiss.at/C12567BE00472A5C/EmbedTitelIntern/RawData/$File/RawData.pdf

    Carl Zeiss Advanced Imaging Microscopy claims a patent on the file format
    and data compression scheme.

    Parameters:
        filename:
            Name of file to open.

    """

    HEADER = b'ConfoCor 2 - Raw data file 1.0'

    file_identifier: bytes
    """ConfoCor2 file header."""

    channels: int
    """Number of channels (always 2)."""

    frequency: int
    """Sampling frequency in Hz."""

    _fh: BinaryIO
    _filepath: str
    _filename: str

    def __init__(self, filename: os.PathLike[Any] | str, /) -> None:
        # read file content and parse into a dictionary
        filename = os.path.abspath(filename)
        self._filepath, self._filename = os.path.split(filename)
        self._fh = open(filename, 'rb')  # noqa: SIM115
        header = self._fh.read(30)
        if not header.startswith(ConfoCor2Raw.HEADER):
            self._fh.close()
            msg = 'not a ConfoCor 2 raw data file'
            raise ValueError(msg)
        self.file_identifier = header
        self.channels = 2
        self.frequency = 20000000

    def asarray(
        self, count: int = -1, skip: int = 0, **kwargs: Any
    ) -> tuple[NDArray[Any], ...]:
        """Return data from file, optionally binned.

        Parameters:
            count:
                Number of data words to process.
                By default, all data is processed.
            skip:
                Number of data words to skip at beginning of stream.
            **kwargs
                Optional arguments to :py:func:`fcs_bincount`,
                specifying size or number of bins.

        Returns:
            Two or three arrays.

            2. Times of events in detector clock units for both channels.
            3. If binning, lower range of bins in units of seconds and
               number of events in each bin for both channels.

        """
        self._fh.seek(30 + skip * 2)
        data = numpy.fromfile(
            self._fh, dtype='u1', count=count * 2 if count >= 0 else -1
        )
        # truncated files may end with an incomplete data word
        data = data[: len(data) // 2 * 2]
        # accumulate clock time
        times: NDArray[Any] = numpy.empty((len(data) // 2, 4), dtype='u8')
        times[:, 0] = data[::2]
        times[:, 1:] = 1
        times = times.flatten()
        numpy.cumsum(times, out=times)
        # extract events for each channel
        data = numpy.repeat(data[1::2], 8).reshape((-1, 8))
        data &= numpy.array([1, 2, 4, 8, 16, 32, 64, 128], dtype='u1')
        ch0 = numpy.take(times, numpy.where(data[:, 0::2].flatten() != 0)[0])
        ch1 = numpy.take(times, numpy.where(data[:, 1::2].flatten() != 0)[0])
        if not kwargs:
            return ch0, ch1
        del data
        del times
        result = fcs_bincount((ch0, ch1), self.frequency, **kwargs)
        return result[0], result[1][0], result[1][1]

    @override
    def __str__(self) -> str:
        return '\n '.join(
            (
                self.__class__.__name__,
                os.path.normpath(os.path.normcase(self._filename)),
                f'sampling frequency: {self.frequency} Hz',
            )
        )

    def close(self) -> None:
        """Close open file."""
        self._fh.close()

    def __enter__(self) -> Self:
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_value: BaseException | None,
        traceback: TracebackType | None,
    ) -> None:
        self.close()


def fcs_bincount(
    data: Sequence[NDArray[Any]],
    frequency: float,
    binsize: int | None = None,
    bins: int | None = None,
    binspm: int | None = None,
) -> tuple[NDArray[Any], tuple[NDArray[Any], ...]]:
    """Count events in bins.

    Parameters:
        data:
            Times of events in detector clock units for each channel.
        frequency:
            Sampling frequency in Hz.
        binsize:
            Bin width in detector clock units.
        bins:
            Maximum number of bins if ``binsize`` is ``None``.
        binspm:
            Number of bins per minute if ``binsize`` and ``bins`` are ``None``.

    Returns:
        Tuple of lower range of bins and number of events.

        - Lower range of bins in units of seconds.
        - Number of events in each bin for each channel.

    """
    if not isinstance(data, (tuple, list)):
        msg = f'data must be a tuple or list, not {type(data).__name__}'
        raise TypeError(msg)
    if binsize is None:
        if bins is None:
            if binspm is None:
                msg = 'missing parameter binsize, bins, or binspm'
                raise ValueError(msg)
            binsize = int(60 * frequency) // binspm
        else:
            size = int(
                max(((ch[-1] if ch.size else 0) for ch in data), default=0)
            )
            binsize = size // bins + 1
    if binsize < 1:
        msg = f'{binsize=} is less than one clock unit'
        raise ValueError(msg)
    binned_data = tuple(ch // int(binsize) for ch in data)
    del data
    size = int(
        max(((ch[-1] if ch.size else 0) for ch in binned_data), default=0) + 1
    )
    times = numpy.linspace(
        0, size * binsize / float(frequency), size, endpoint=False
    )
    bincounts = tuple(numpy.bincount(ch, minlength=size) for ch in binned_data)
    return times, bincounts
