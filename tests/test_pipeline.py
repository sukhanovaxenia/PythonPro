import csv
import json
import os
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from pipeline.clustering import clusterise
from pipeline.processing import calculate_properties
from pipeline.sources import CsvSource, ReinventSource

ROOT = Path(__file__).resolve().parents[1]
ROWS = [
    {"mol_id": "first", "smiles": "CCO"},
    {"mol_id": "blank", "smiles": ""},
    {"mol_id": "ring", "smiles": "c1ccccc1"},
    {"mol_id": "broken", "smiles": "C1"},
    {"mol_id": "repeat", "smiles": "CCO"},
]


class ProcessingTests(unittest.TestCase):
    def test_order_and_equivalence_between_workers(self):
        sequential, rejected = calculate_properties(ROWS)
        parallel, parallel_rejected = calculate_properties(ROWS, workers=2)
        self.assertEqual([m.mol_id for m in parallel], ["first", "ring", "repeat"])
        self.assertEqual(rejected, [ROWS[1], ROWS[3]])
        self.assertEqual(rejected, parallel_rejected)
        self.assertEqual(
            [m.to_report() for m in sequential], [m.to_report() for m in parallel]
        )
        self.assertEqual(
            [m.fingerprint.ToBitString() for m in sequential],
            [m.fingerprint.ToBitString() for m in parallel],
        )
        self.assertTrue(parallel[0].ro5_pass)
        self.assertAlmostEqual(parallel[0].MW, 46.069, places=2)
        labels = clusterise(parallel)
        self.assertEqual(labels, clusterise(sequential))
        self.assertEqual(labels[0], labels[2])
        self.assertNotEqual(labels[0], labels[1])

    def test_nonpositive_workers(self):
        with self.assertRaisesRegex(ValueError, "workers"):
            calculate_properties(ROWS, workers=0)


class SourceTests(unittest.TestCase):
    def test_csv_requires_both_columns(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "wrong.csv"
            path.write_text("mol_id\nexample\n")
            with self.assertRaisesRegex(ValueError, "smiles"):
                CsvSource(str(path)).get_rows()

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


class CommandLineTests(unittest.TestCase):
    def test_legacy_flags_and_mixed_input(self):
        with TemporaryDirectory() as folder:
            d = Path(folder)
            (d / "test.csv").write_text("mol_id,smiles,note\na,CCO,ok\nb,C1,broken\n")
            proc = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "reference_pipeline.py"),
                    "-d",
                    folder,
                    "-i",
                    "test.csv",
                    "-D",
                    folder,
                    "-o",
                    "valid.csv",
                    "-I",
                    "bad.csv",
                    "--workers",
                    "2",
                    "--log-file",
                    str(d / "logs/run.log"),
                ],
                capture_output=True,
                text=True,
                check=True,
            )
            self.assertIn("Valid molecules: 1 / 2", proc.stdout)
            self.assertIn("1 valid and 1 invalid", (d / "logs/run.log").read_text())
            self.assertEqual(CsvSource(d / "bad.csv").get_rows()[0]["note"], "broken")
            self.assertEqual(CsvSource(d / "valid.csv").get_rows()[0]["mol_id"], "a")
            self.assertFalse((d / "molecules.html").exists())

    def test_modular_cli_graph_and_csv(self):
        with TemporaryDirectory() as folder:
            d = Path(folder)
            (d / "data.csv").write_text("mol_id,smiles\na,CCO\nb,c1ccccc1\n")
            subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "main.py"),
                    "--output",
                    folder,
                    "csv",
                    str(d / "data.csv"),
                ],
                check=True,
                capture_output=True,
            )
            with (d / "molecules_processed.csv").open() as report:
                self.assertEqual(
                    [r["mol_id"] for r in csv.DictReader(report)], ["a", "b"]
                )
            for name in ("molecules.html", "molecules.js"):
                self.assertGreater((d / name).stat().st_size, 0)

    def test_all_invalid(self):
        with TemporaryDirectory() as folder:
            d = Path(folder)
            data = d / "input.csv"
            data.write_text("mol_id,smiles\na,\n")
            subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "main.py"),
                    "--output",
                    folder,
                    "csv",
                    str(data),
                ],
                check=True,
                capture_output=True,
            )
            self.assertEqual(
                CsvSource(d / "molecules_invalid.csv").get_rows(),
                [{"mol_id": "a", "smiles": ""}],
            )
            self.assertFalse((d / "molecules.html").exists())
            self.assertFalse((d / "molecules_processed.csv").exists())
