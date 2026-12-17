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

import json
import logging
import os.path
import tempfile
import traceback
import unittest
import unittest.mock
from collections.abc import MutableMapping, Sequence
from typing import Any

import astropy.io.fits
import click.testing
import yaml

from astro_metadata_translator import ObservationGroup
from astro_metadata_translator.bin.writecorrections import calculate_corrections, write_corrections_files
from astro_metadata_translator.cli.astrometadata import main as astrometadata
from astro_metadata_translator.indexing import read_index, read_sidecar
from astro_metadata_translator.tests import read_test_file

TESTDIR = os.path.abspath(os.path.dirname(__file__))


def click_result_msg(result: click.testing.Result) -> str:
    """Get a standard assert message from a click result.

    Parameters
    ----------
    result : click.testing.Result
        The result object returned from `click.testing.CliRunner.invoke`.

    Returns
    -------
    msg : `str`
        The message string.
    """
    msg = f"""\noutput: {result.output}\nexception: {result.exception}"""
    if result.exception:
        msg += f"""\ntraceback: {"".join(traceback.format_tb(result.exception.__traceback__))}"""
    return msg


class TestCLI(unittest.TestCase):
    """Test astrometadata command line."""

    def setUp(self) -> None:
        self.runner = click.testing.CliRunner()

    def test_package_load(self) -> None:
        """Test that -p option fails properly."""
        # For unknown reasons the click runner does not capture the log
        # message from this so use the unittest capture instead.
        with self.assertLogs(level=logging.WARNING) as cm:
            result = self.runner.invoke(
                astrometadata,
                [
                    "--packages",
                    "lsst.not.found",
                    "dump",
                    os.path.join(TESTDIR, "data", "fitsheader-hsc-HSCA04090107.json"),
                ],
            )
        self.assertEqual(result.exit_code, 0, click_result_msg(result))
        self.assertIn("Failed to import translator module", cm.output[0], click_result_msg(result))

    def test_translate(self) -> None:
        """Test astrometadata translate."""
        result = self.runner.invoke(
            astrometadata, ["translate", os.path.join(TESTDIR, "data", "fitsheader-decam.yaml")]
        )
        self.assertEqual(result.exit_code, 0, click_result_msg(result))
        self.assertIn("instrument: DECam", result.output, click_result_msg(result))

        result = self.runner.invoke(
            astrometadata,
            ["--traceback", "translate", os.path.join(TESTDIR, "data", "bad-sidecar.json")],
        )
        self.assertEqual(result.exit_code, 1, click_result_msg(result))
        self.assertIn("ValueError", result.output, click_result_msg(result))

    def test_dump(self) -> None:
        """Test that YAML is dumped."""
        # Use warning log level to hide the INFO message.
        result = self.runner.invoke(
            astrometadata,
            [
                "--log-level",
                "WARNING",
                "dump",
                os.path.join(TESTDIR, "data", "fitsheader-hsc-HSCA04090107.json"),
            ],
        )
        self.assertEqual(result.exit_code, 0, click_result_msg(result))
        parsed = yaml.safe_load(result.output)
        self.assertEqual(parsed["T_EFMN32"], 50)

    def test_write_sidecar(self) -> None:
        """Write a simple sidecar file."""
        # Sidecar files are written next to file.
        with tempfile.TemporaryDirectory() as tmpdir:
            # Test that we set exit status to 1 if we find no files.
            result = self.runner.invoke(astrometadata, ["write-sidecar", "-c", "metadata", tmpdir])
            self.assertEqual(result.exit_code, 1, click_result_msg(result))
            self.assertIn("Found no files", result.output, click_result_msg(result))

            # Test that we can write a sidecar file.
            infile = "fitsheader-decam.yaml"
            os.symlink(os.path.join(TESTDIR, "data", infile), os.path.join(tmpdir, infile))
            result = self.runner.invoke(
                astrometadata, ["write-sidecar", "-c", "metadata", "--regex", r".*\.yaml", tmpdir]
            )
            self.assertEqual(result.exit_code, 0, click_result_msg(result))

            jfile = os.path.join(tmpdir, os.path.splitext(infile)[0] + ".json")
            content = read_sidecar(jfile)
            self.assertEqual(content["PROGRAM"], "supernova")

            # Test that we set bad status if a file can not be translated.
            os.symlink(os.path.join(TESTDIR, "data", "small.fits"), os.path.join(tmpdir, "bad.fits"))
            result = self.runner.invoke(astrometadata, ["write-sidecar", tmpdir])
            self.assertEqual(result.exit_code, 1, click_result_msg(result))
            self.assertIn("No files processed", result.output, click_result_msg(result))

    def test_write_index(self) -> None:
        """Write a simple index file."""
        with tempfile.NamedTemporaryFile(suffix=".json") as temp:
            temp.close()
            result = self.runner.invoke(
                astrometadata,
                [
                    "write-index",
                    "-o",
                    temp.name,
                    "--regex",
                    r"fitsheader.*\.yaml",
                    os.path.join(TESTDIR, "data"),
                ],
            )
            self.assertEqual(result.exit_code, 0, click_result_msg(result))
            self.assertNotIn("failed header extraction", result.output, msg="\n\n" + result.output)

            ind = read_index(temp.name)
            self.assertIsInstance(ind, ObservationGroup)
            self.assertGreaterEqual(len(ind), 10)

    def _write_decam_headers(
        self,
        directory: str,
        obsid: str | None = None,
        undefined: tuple[str, ...] = ("HUMIDITY", "PRESSURE", "WINDSPD"),
    ) -> None:
        """Write three JSON headers for one observation.

        Parameters
        ----------
        directory : `str`
            Directory to write the headers.
        obsid : `str` or `None`, optional
            Observation ID to use in place of the one in the test header.
            Also used as the file name prefix.
        undefined : `tuple` [`str`, ...], optional
            Keys to set to `None` in the third header.
        """
        hdr = dict(read_test_file("fitsheader-decam.yaml", dir=os.path.join(TESTDIR, "data")))
        prefix = "a"
        if obsid is not None:
            hdr["OBSID"] = obsid
            prefix = obsid
        for i in range(3):
            h = dict(hdr)
            h["CCDNUM"] = 25 + i
            if i == 2:
                for key in undefined:
                    h[key] = None
            with open(os.path.join(directory, f"{prefix}_{i}.json"), "w") as fh:
                json.dump(h, fh)

    def test_write_corrections(self) -> None:
        """Write a corrections file for headers with undefined values."""
        with tempfile.TemporaryDirectory() as datadir, tempfile.TemporaryDirectory() as outdir:
            self._write_decam_headers(datadir)
            result = self.runner.invoke(
                astrometadata, ["write-corrections", "--regex", r"\.json$", "--outdir", outdir, datadir]
            )
            self.assertEqual(result.exit_code, 0, click_result_msg(result))
            self.assertEqual(os.listdir(outdir), ["DECam-ct4m20130901t060255.yaml"])
            with open(os.path.join(outdir, "DECam-ct4m20130901t060255.yaml")) as fh:
                corrections = yaml.safe_load(fh)
            self.assertEqual(corrections, {"HUMIDITY": 23.0, "PRESSURE": 779.0, "WINDSPD": 10.139})

            # Without an output directory the corrections go to standard
            # output.
            result = self.runner.invoke(astrometadata, ["write-corrections", "--regex", r"\.json$", datadir])
            self.assertEqual(result.exit_code, 0, click_result_msg(result))
            self.assertIn("# DECam-ct4m20130901t060255.yaml", result.output)
            self.assertIn("HUMIDITY: 23.0", result.output)

    def test_write_corrections_multiple(self) -> None:
        """Process multiple observations and an untranslatable file."""
        with tempfile.TemporaryDirectory() as datadir, tempfile.TemporaryDirectory() as outdir:
            self._write_decam_headers(datadir)
            self._write_decam_headers(datadir, obsid="other", undefined=("AIRMASS",))
            # A file that can not be translated is reported but does not
            # stop the others.
            with open(os.path.join(datadir, "bad.json"), "w") as fh:
                json.dump({"fileType": "expectedSensors"}, fh)
            result = self.runner.invoke(
                astrometadata, ["write-corrections", "--regex", r"\.json$", "--outdir", outdir, datadir]
            )
            self.assertEqual(result.exit_code, 0, click_result_msg(result))
            self.assertIn("bad.json", result.output)
            self.assertEqual(
                sorted(os.listdir(outdir)), ["DECam-ct4m20130901t060255.yaml", "DECam-other.yaml"]
            )
            with open(os.path.join(outdir, "DECam-ct4m20130901t060255.yaml")) as fh:
                corrections = yaml.safe_load(fh)
            self.assertEqual(corrections, {"HUMIDITY": 23.0, "PRESSURE": 779.0, "WINDSPD": 10.139})
            with open(os.path.join(outdir, "DECam-other.yaml")) as fh:
                corrections = yaml.safe_load(fh)
            self.assertEqual(list(corrections), ["AIRMASS"])

            # Messages about failures must not be mixed in with the
            # corrections written to standard output.
            result = self.runner.invoke(astrometadata, ["write-corrections", "--regex", r"\.json$", datadir])
            self.assertEqual(result.exit_code, 0, click_result_msg(result))
            self.assertNotIn("ValueError", result.stdout)
            self.assertIn("ValueError", result.stderr)
            self.assertIsInstance(yaml.safe_load(result.stdout), dict)

    def test_write_corrections_none_needed(self) -> None:
        """Consistent headers do not result in a corrections file."""
        with tempfile.TemporaryDirectory() as datadir, tempfile.TemporaryDirectory() as outdir:
            self._write_decam_headers(datadir, undefined=())
            with self.assertLogs("astro_metadata_translator", level=logging.INFO) as cm:
                result = self.runner.invoke(
                    astrometadata, ["write-corrections", "--regex", r"\.json$", "--outdir", outdir, datadir]
                )
            self.assertEqual(result.exit_code, 0, click_result_msg(result))
            self.assertEqual(os.listdir(outdir), [])
            self.assertIn("No corrections needed", "\n".join(cm.output))

            # Corrections can not be determined from a single file.
            with self.assertLogs("astro_metadata_translator", level=logging.INFO) as cm:
                result = self.runner.invoke(
                    astrometadata,
                    ["write-corrections", "--outdir", outdir, os.path.join(datadir, "a_2.json")],
                )
            self.assertEqual(result.exit_code, 0, click_result_msg(result))
            self.assertEqual(os.listdir(outdir), [])
            self.assertIn("Only one header", "\n".join(cm.output))
            self.assertNotIn("No corrections needed", "\n".join(cm.output))

            # No files at all is an error.
            result = self.runner.invoke(
                astrometadata, ["write-corrections", "--regex", r"\.nothing$", datadir]
            )
            self.assertEqual(result.exit_code, 1, click_result_msg(result))

    def test_write_corrections_unserializable(self) -> None:
        """Corrections that can not be written as YAML do not stop other
        observations from being processed.
        """
        with tempfile.TemporaryDirectory() as datadir, tempfile.TemporaryDirectory() as outdir:
            self._write_decam_headers(datadir)
            self._write_decam_headers(datadir, obsid="other", undefined=("AIRMASS",))

            def corrections(headers: Sequence[MutableMapping[str, Any]]) -> dict[str, Any]:
                if headers[0]["OBSID"] == "other":
                    return {"AIRMASS": 1.57}
                return {"HUMIDITY": object()}

            with (
                unittest.mock.patch(
                    "astro_metadata_translator.bin.writecorrections.calculate_corrections", corrections
                ),
                self.assertLogs("astro_metadata_translator", level=logging.ERROR) as cm,
            ):
                okay, failed = write_corrections_files([datadir], r"\.json$", 0, False, outdir=outdir)
            self.assertEqual(len(okay), 6)
            self.assertEqual(failed, [])
            self.assertEqual(os.listdir(outdir), ["DECam-other.yaml"])
            self.assertIn("DECam-ct4m20130901t060255.yaml", "\n".join(cm.output))

    def test_calculate_corrections(self) -> None:
        """Test the calculation of corrections from headers."""
        undef = astropy.io.fits.card.Undefined()
        headers = [
            dict(A=1, B=None, D=None, DET="a", COMMENT=None),
            dict(A=1, B=2, D=undef, DET="b", COMMENT="text"),
        ]
        self.assertEqual(calculate_corrections(headers), {"B": 2})
        self.assertEqual(calculate_corrections(headers[:1]), {})

    def test_list_plugins(self) -> None:
        """Test that --list-plugins runs."""
        result = self.runner.invoke(astrometadata, ["--list-plugins"])
        self.assertEqual(result.exit_code, 0, click_result_msg(result))
        self.assertIn("Builtin translators", result.output)


if __name__ == "__main__":
    unittest.main()
