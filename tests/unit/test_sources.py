import json
import os
import unittest
from contextlib import chdir
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from pipeline.sources import CsvSource, ReinventSource


class SourceTests(unittest.TestCase):
    """Unit tests for the CsvSource and ReinventSource classes, focusing on CSV reading and Reinvent configuration."""

    def test_csv_requires_both_columns(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "wrong.csv"
            path.write_text("mol_id\nexample\n")
            with self.assertRaisesRegex(ValueError, "smiles"):
                CsvSource(str(path)).get_rows()

    def test_csv_with_extra_values_reports_line_number(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "malformed.csv"
            path.write_text("mol_id,smiles\na,CCO\nb,C,extra\n")
            with self.assertRaisesRegex(ValueError, "line 3"):
                CsvSource(str(path)).get_rows()

    def test_csv_collects_all_row_width_errors(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "mixed.csv"
            path.write_text("mol_id,smiles\na\nb,CCO,extra\nc,CCO\nd,\n")
            with self.assertRaises(ValueError) as error:
                CsvSource(str(path)).get_rows()
            self.assertIn("too few CSV fields at line 2", str(error.exception))
            self.assertIn("too many CSV fields at line 3", str(error.exception))
            self.assertNotIn("line 5", str(error.exception))

    def test_csv_without_header(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "empty.csv"
            path.touch()
            with self.assertRaisesRegex(ValueError, "empty CSV"):
                CsvSource(str(path)).get_rows()

    def test_reinvent_relative_executable(self):
        with TemporaryDirectory() as folder, chdir(folder):
            Path("bin").mkdir()
            Path("bin/reinvent").touch()
            Path("model.prior").touch()
            with patch.dict(
                os.environ,
                REINVENT_EXECUTABLE="./bin/reinvent",
                REINVENT_MODEL_FILE="model.prior",
            ):
                source = ReinventSource()
            self.assertEqual(source.executable, str(Path("bin/reinvent").resolve()))

    def test_reinvent_configuration_and_output(self):
        def sample(command, *, check, cwd):
            self.assertTrue(check)
            self.assertEqual(command[:3], ["reinvent", "-f", "json"])
            config = json.loads(Path(command[3]).read_text())
            self.assertEqual(config["run_type"], "sampling")
            self.assertEqual(config["parameters"]["num_smiles"], 2)
            self.assertEqual(Path(config["parameters"]["model_file"]), model.resolve())
            Path(config["parameters"]["output_file"]).write_text(
                "SMILES,NLL\nCCO,1\nCCN,2\n"
            )

        with TemporaryDirectory() as folder:
            model = Path(folder) / "model.prior"
            model.touch()
            with (
                patch.dict(
                    os.environ,
                    REINVENT_EXECUTABLE="reinvent",
                    REINVENT_MODEL_FILE=str(model),
                ),
                patch("pipeline.sources.reinvent.subprocess.run", side_effect=sample),
            ):
                rows = ReinventSource(2).get_rows()
        self.assertEqual(
            rows,
            [
                {"mol_id": "REINV_0", "smiles": "CCO"},
                {"mol_id": "REINV_1", "smiles": "CCN"},
            ],
        )

    def test_missing_reinvent_settings(self):
        with (
            patch.dict(os.environ, {}, clear=True),
            self.assertRaisesRegex(ValueError, "REINVENT_EXECUTABLE"),
        ):
            ReinventSource()
