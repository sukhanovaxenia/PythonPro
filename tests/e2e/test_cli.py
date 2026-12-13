import csv
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from pipeline.sources import CsvSource

ROOT = Path(__file__).resolve().parents[2]


class CommandLineTests(unittest.TestCase):
    """Tests the command-line interface of the pipeline using subprocess calls."""

    def test_csv_with_valid_and_invalid_rows(self):
        """Write both reports and keep additional fields on invalid rows."""
        with TemporaryDirectory() as folder:
            d = Path(folder)
            (d / "test.csv").write_text("mol_id,smiles,note\na,CCO,ok\nb,C1,broken\n")
            proc = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "main.py"),
                    "--output",
                    folder,
                    "--workers",
                    "2",
                    "--log-file",
                    str(d / "logs/run.log"),
                    "csv",
                    str(d / "test.csv"),
                ],
                capture_output=True,
                text=True,
                check=True,
            )
            self.assertIn("Valid molecules: 1 / 2", proc.stderr)
            self.assertIn("1 valid and 1 invalid", (d / "logs/run.log").read_text())
            self.assertEqual(
                CsvSource(d / "molecules_invalid.csv").get_rows()[0]["note"], "broken"
            )
            self.assertEqual(
                CsvSource(d / "molecules_processed.csv").get_rows()[0]["mol_id"], "a"
            )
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

    def test_cli_failure_respects_log_level(self):
        """Keep DEBUG tracebacks and return code 1 silently at CRITICAL."""
        with TemporaryDirectory() as folder:
            output = Path(folder)
            missing = str(output / "absent.csv")
            for level in ("DEBUG", "CRITICAL"):
                with self.subTest(level=level):
                    logfile = output / f"{level}.log"
                    proc = subprocess.run(
                        [
                            sys.executable,
                            str(ROOT / "main.py"),
                            "--log-file",
                            str(logfile),
                            "--log-level",
                            level,
                            "--output",
                            folder,
                            "csv",
                            missing,
                        ],
                        check=False,
                        capture_output=True,
                        text=True,
                    )
                    self.assertEqual(proc.returncode, 1)
                    if level == "DEBUG":
                        self.assertIn("Pipeline failed", proc.stderr)
                        self.assertIn("FileNotFoundError", logfile.read_text())
                        self.assertNotIn("Run completed", logfile.read_text())
                    else:
                        self.assertEqual(proc.stderr, "")
                        self.assertEqual(logfile.read_text(), "")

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

    def test_input_cannot_be_removed_as_a_stale_report(self):
        with TemporaryDirectory() as folder:
            data = Path(folder) / "molecules_invalid.csv"
            original = "mol_id,smiles\na,CCO\n"
            data.write_text(original)
            proc = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "main.py"),
                    "--output",
                    folder,
                    "csv",
                    str(data),
                ],
                check=False,
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 1)
            self.assertIn("distinct paths", proc.stderr)
            self.assertEqual(data.read_text(), original)

    def test_reruns_replace_only_current_reports(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            data = root / "input.csv"
            keep = root / "notes.txt"
            keep.write_text("keep")
            command = [
                sys.executable,
                str(ROOT / "main.py"),
                "--output",
                folder,
                "csv",
                str(data),
            ]
            outputs = {
                "molecules_processed.csv",
                "molecules_invalid.csv",
                "molecules.html",
                "molecules.js",
            }
            for rows, expected in (
                ("a,CCO\nb,C\nc,\n", outputs),
                ("a,CCO\n", {"molecules_processed.csv"}),
                ("c,\n", {"molecules_invalid.csv"}),
                ("", set()),
            ):
                with self.subTest(rows=rows):
                    data.write_text("mol_id,smiles\n" + rows)
                    subprocess.run(command, check=True, capture_output=True)
                    self.assertEqual(
                        {name for name in outputs if (root / name).exists()}, expected
                    )
                    self.assertEqual(keep.read_text(), "keep")

    def test_workers_produce_identical_reports(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            data = root / "input.csv"
            data.write_text("mol_id,smiles\na,CCO\nb,C1\nc,c1ccccc1\nd,CCO\n")
            for workers in ("1", "2", "auto"):
                subprocess.run(
                    [
                        sys.executable,
                        str(ROOT / "main.py"),
                        "--output",
                        str(root / workers),
                        "--workers",
                        workers,
                        "csv",
                        str(data),
                    ],
                    check=True,
                    capture_output=True,
                )
            for report in ("molecules_processed.csv", "molecules_invalid.csv"):
                expected = (root / "1" / report).read_bytes()
                for workers in ("2", "auto"):
                    self.assertEqual(expected, (root / workers / report).read_bytes())
