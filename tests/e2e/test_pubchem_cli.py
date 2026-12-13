"""Run the CLI against an offline HTTP fixture with mixed PubChem responses."""

import csv
import json
import os
import subprocess
import sys
import unittest
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Thread

ROOT = Path(__file__).resolve().parents[2]


class PubChemCliTests(unittest.TestCase):
    """Tests the PubChem CLI using a local HTTP server to simulate PubChem responses."""

    def test_http_to_reports_and_graph(self):
        requests = []
        smiles = {"1": "CCO", "2": "C1", "4": "c1ccccc1"}

        class Handler(BaseHTTPRequestHandler):
            def do_GET(self):
                requests.append(self.path)
                cid = self.path.split("/")[1]
                if cid not in smiles:
                    self.send_error(HTTPStatus.NOT_FOUND)
                    return
                self.send_response(HTTPStatus.OK)
                self.end_headers()
                data = {
                    "PropertyTable": {
                        "Properties": [{"CID": int(cid), "SMILES": smiles[cid]}]
                    }
                }
                self.wfile.write(json.dumps(data).encode())

            def log_message(self, *args):
                pass

        with (
            HTTPServer(("127.0.0.1", 0), Handler) as server,
            TemporaryDirectory() as folder,
        ):
            thread = Thread(target=server.serve_forever)
            thread.start()
            try:
                # Override only the service address, then enter the normal CLI.
                url = f"http://127.0.0.1:{server.server_port}"
                proc = subprocess.run(
                    [
                        sys.executable,
                        str(ROOT / "main.py"),
                        "--output",
                        folder,
                        "--workers",
                        "2",
                        "pubchem",
                        "1",
                        "bad",
                        "2",
                        "3",
                        "4",
                        "1",
                    ],
                    cwd=ROOT,
                    env={**os.environ, "PUBCHEM_BASE_URL": url},
                    capture_output=True,
                    text=True,
                    timeout=90,
                    check=True,
                )
                flag_output = Path(folder) / "explicit"
                subprocess.run(
                    [
                        sys.executable,
                        str(ROOT / "main.py"),
                        "--output",
                        str(flag_output),
                        "pubchem",
                        "--compound-url",
                        url,
                        "1",
                    ],
                    cwd=ROOT,
                    env={**os.environ, "PUBCHEM_BASE_URL": f"{url}/different"},
                    capture_output=True,
                    text=True,
                    timeout=90,
                    check=True,
                )
            finally:
                server.shutdown()
                thread.join()

            self.assertEqual(
                requests, [f"/{n}/property/SMILES/JSON" for n in (1, 2, 3, 4, 1)]
            )
            self.assertIn("Skipping CID 3: HTTP 404", proc.stderr)
            self.assertIn("Valid molecules: 2 / 3", proc.stderr)
            path = Path(folder)
            with (path / "molecules_invalid.csv").open() as f:
                self.assertEqual(
                    list(csv.DictReader(f)), [{"mol_id": "2", "smiles": "C1"}]
                )
            with (path / "molecules_processed.csv").open() as f:
                self.assertEqual([r["mol_id"] for r in csv.DictReader(f)], ["1", "4"])
            for name in ("molecules.html", "molecules.js"):
                self.assertGreater((path / name).stat().st_size, 0)

            with (flag_output / "molecules_processed.csv").open() as f:
                self.assertEqual([r["mol_id"] for r in csv.DictReader(f)], ["1"])
