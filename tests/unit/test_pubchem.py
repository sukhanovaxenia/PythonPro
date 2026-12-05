import io
import json
import unittest
from unittest.mock import patch
from urllib.error import HTTPError, URLError

from pipeline.sources import PubChemSource
from pipeline.sources.pubchem import retry_after_seconds


def response(cid, smiles):
    return io.BytesIO(
        json.dumps(
            {"PropertyTable": {"Properties": [{"CID": cid, "SMILES": smiles}]}}
        ).encode()
    )


def http_error(status, headers=None):
    return HTTPError("https://example.invalid", status, "test", headers or {}, None)


class PubChemSourceTests(unittest.TestCase):
    def setUp(self):
        module = "pipeline.sources.pubchem"
        self.open = self.enterContext(patch(f"{module}.urlopen"))
        self.clock = 100.0
        self.enterContext(
            patch(f"{module}.time.monotonic", side_effect=lambda: self.clock)
        )
        self.sleep = self.enterContext(
            patch(f"{module}.time.sleep", side_effect=self.advance)
        )

    def advance(self, seconds):
        self.clock += seconds

    def test_bad_ids_duplicates_and_rate_limit(self):
        self.open.side_effect = [response(1, "CCO"), response(2, "CCN")]
        rows = PubChemSource(["bad", "0", "001", "1", "2"]).get_rows()
        self.assertEqual([r["mol_id"] for r in rows], ["1", "2"])
        self.assertEqual(self.open.call_count, 2)
        self.assertAlmostEqual(self.sleep.call_args.args[0], 0.3)
        self.assertEqual(self.open.call_args.kwargs["timeout"], 10)

    def test_rate_limit_and_timeout_retry_same_cid(self):
        self.open.side_effect = [
            http_error(429, {"Retry-After": "5"}),
            URLError("timeout"),
            response(7, "CCO"),
        ]
        rows = PubChemSource(["7"]).get_rows()
        self.assertEqual(rows, [{"mol_id": "7", "smiles": "CCO"}])
        self.assertEqual([c.args[0] for c in self.sleep.call_args_list], [5, 2])

    def test_final_backoff_applies_before_next_cid(self):
        self.open.side_effect = [
            http_error(503),
            http_error(503),
            http_error(503, {"Retry-After": "8"}),
            response(2, "CCO"),
        ]
        rows = PubChemSource(["1", "2"]).get_rows()
        self.assertEqual(rows[0]["mol_id"], "2")
        self.assertEqual([c.args[0] for c in self.sleep.call_args_list], [1, 2, 8])

    def test_skip_missing_and_broken_records(self):
        self.open.side_effect = [
            http_error(404),
            io.BytesIO(b"<html>busy</html>"),
            io.BytesIO(b"{}"),
            response(999, "CCO"),
            response(5, None),
        ]
        self.assertEqual(
            PubChemSource(["1", "2", "3", "4", "5"]).get_rows(),
            [{"mol_id": "5", "smiles": ""}],
        )
        self.assertEqual(self.open.call_count, 5)

    def test_no_records_is_an_explicit_failure(self):
        self.open.side_effect = TimeoutError("timed out")
        with self.assertRaisesRegex(ValueError, "No PubChem records"):
            PubChemSource(["7"]).get_rows()
        self.assertEqual(self.open.call_count, 3)

    def test_retry_after_formats(self):
        self.assertEqual(retry_after_seconds("invalid"), 0)
        self.assertEqual(retry_after_seconds("Sun, 06 Nov 1994 08:49:37 GMT"), 0)
        self.assertGreater(retry_after_seconds("Wed, 01 Jan 2098 00:00:00 GMT"), 0)
