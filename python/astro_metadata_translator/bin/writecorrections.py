# This file is part of astro_metadata_translator.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (http://www.lsst.org).
# See the LICENSE file at the top-level directory of this distribution
# for details of code ownership.
#
# Use of this source code is governed by a 3-clause BSD-style
# license that can be found in the LICENSE file.

from __future__ import annotations

__all__ = ["calculate_corrections", "write_corrections_files"]

import copy
import logging
import sys
import traceback
from collections.abc import MutableMapping, Sequence
from typing import IO, Any

import yaml
from lsst.resources import ResourcePath

from ..file_helpers import find_files, read_basic_metadata_from_file
from ..headers import is_undefined, merge_headers
from ..observationInfo import ObservationInfo

log = logging.getLogger(__name__)

_IGNORED_KEYS = frozenset({"COMMENT", "HISTORY", "", "__CONTENT__"})
"""Header keys that are never written to a corrections file."""


def calculate_corrections(headers: Sequence[MutableMapping[str, Any]]) -> dict[str, Any]:
    """Determine the header corrections needed to make headers consistent.

    Parameters
    ----------
    headers : `~collections.abc.Sequence` of `~collections.abc.MutableMapping`
        The headers from a single observation.

    Returns
    -------
    corrections : `dict` [`str`, `typing.Any`]
        The headers that have an undefined value in some of the supplied
        headers and a single distinct defined value in all the others.
        Can be empty.

    Notes
    -----
    A header that has more than one distinct defined value is never
    returned.
    """
    if not headers:
        return {}
    defined = merge_headers(headers, mode="defined")
    consistent = merge_headers(headers, mode="drop")
    return {
        key: defined[key]
        for key in defined
        if key not in consistent and key not in _IGNORED_KEYS and not is_undefined(defined[key])
    }


def write_corrections_files(
    files: Sequence[str],
    regex: str,
    hdrnum: int,
    print_trace: bool,
    outdir: str | None = None,
    outstream: IO | None = None,
) -> tuple[list[str], list[str]]:
    """Process each file and write a header corrections file for each
    observation that needs one.

    A corrections file contains the headers that are undefined in some files
    from an observation but have a single defined value in the other files
    from that observation.

    Parameters
    ----------
    files : iterable of `str`
        The files or directories from which the headers are to be read.
    regex : `str`
        Regular expression string used to filter files when a directory is
        scanned.
    hdrnum : `int`
        The HDU number to read. The primary header is always read and merged
        with the specified header.
    print_trace : `bool`
        If there is an error reading the file and this parameter is `True`,
        a full traceback of the exception will be reported. If `False` prints
        a one line summary of the error condition. These are written to
        standard error.
    outdir : `str`, optional
        Directory to write the corrections files. The files are named
        ``<instrument>-<observation_id>.yaml``. If `None`, the default, the
        corrections are written to the output stream.
    outstream : `io.StringIO`, optional
        Output stream to use for the corrections if no output directory is
        given. Defaults to `None` which uses the default output stream.

    Returns
    -------
    okay : `list` of `str`
        All the files that were processed successfully.
    failed : `list` of `str`
        All the files that could not be processed.

    Notes
    -----
    The headers are read without applying any existing header corrections.
    """
    found_files = find_files(files, regex)

    failed: list[str] = []
    okay: list[str] = []

    # Group the headers by instrument and observation ID.
    headers_per_observation: dict[tuple[str, str], list[MutableMapping[str, Any]]] = {}
    for path in found_files:
        try:
            md = read_basic_metadata_from_file(path, hdrnum, can_raise=True)
            if md is None:
                raise RuntimeError(f"Unable to read header from {path}")
            # Translation can modify the header so use a copy.
            obs_info = ObservationInfo(
                copy.deepcopy(md),
                subset={"instrument", "observation_id"},
                pedantic=True,
                filename=str(path),
            )
            instrument = obs_info.instrument
            observation_id = obs_info.observation_id
            if instrument is None or observation_id is None:
                raise RuntimeError(f"Unable to determine instrument and observation ID from {path}")
        except Exception as e:
            # The output stream can contain the corrections so failures are
            # always reported to standard error.
            if print_trace:
                traceback.print_exc(file=sys.stderr)
            else:
                print(repr(e), file=sys.stderr)
            failed.append(str(path))
            continue
        headers_per_observation.setdefault((instrument, observation_id), []).append(md)
        okay.append(str(path))

    for (instrument, observation_id), headers in headers_per_observation.items():
        name = f"{instrument}-{observation_id}.yaml"
        if len(headers) == 1:
            log.info("Only one header found for %s so corrections can not be determined", name)
            continue
        corrections = calculate_corrections(headers)
        if not corrections:
            log.info("No corrections needed for %s", name)
            continue
        try:
            content = yaml.safe_dump(corrections, sort_keys=True)
        except yaml.YAMLError as e:
            log.error("Unable to convert corrections for %s to YAML: %s", name, e)
            continue
        if outdir is None:
            print(f"# {name}", file=outstream)
            print(content, file=outstream, end="")
        else:
            corrections_file = ResourcePath(outdir, forceDirectory=True).join(name)
            corrections_file.write(content.encode())
            log.info("Wrote %d corrections to %s", len(corrections), corrections_file)

    return okay, failed
