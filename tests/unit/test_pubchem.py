import json
import os
import unittest
from http import HTTPStatus
from unittest.mock import patch

import requests

from pipeline.sources import PubChemSource
from pipeline.sources.pubchem import retry_after_seconds


def http_response(status=HTTPStatus.OK, body=b"", headers=None):
    result = requests.Response()
    result.status_code = status
    result.url = "https://example.invalid"
    result._content = body
    result._content_consumed = True
    result.headers.update(headers or {})
    return result


def response(cid, smiles):
    return http_response(
        body=json.dumps(
            {"PropertyTable": {"Properties": [{"CID": cid, "SMILES": smiles}]}}
        ).encode()
    )


class PubChemSourceTests(unittest.TestCase):
    """Unit tests for the PubChemSource class, focusing on fetching molecules by CID and handling various response scenarios."""

    def setUp(self):
        module = "pipeline.sources.pubchem"
        self.get = self.enterContext(patch(f"{module}.requests.Session.get"))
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
        self.get.side_effect = [response(1, "CCO"), response(2, "CCN")]
        rows = PubChemSource(["bad", "0", "001", "1", "2"]).get_rows()
        self.assertEqual([r["mol_id"] for r in rows], ["1", "2"])
        self.assertEqual(self.get.call_count, 2)
        self.assertAlmostEqual(self.sleep.call_args.args[0], 0.3)
        self.assertEqual(self.get.call_args.kwargs["timeout"], 10)

    def test_source_uses_constructor_url_and_ignores_environment(self):
        """Configure the source directly, without CLI environment lookup."""
        self.get.side_effect = [response(1, "CCO"), response(1, "CCO")]
        with patch.dict(os.environ, {"PUBCHEM_BASE_URL": "https://ignored.invalid"}):
            PubChemSource(["1"]).get_rows()
            PubChemSource(["1"], compound_url="https://mirror.invalid/cid/").get_rows()
        self.assertEqual(
            [call.args[0] for call in self.get.call_args_list],
            [
                f"{PubChemSource.COMPOUND_URL}/1/property/SMILES/JSON",
                "https://mirror.invalid/cid/1/property/SMILES/JSON",
            ],
        )

    def test_rate_limit_and_timeout_retry_same_cid(self):
        self.get.side_effect = [
            http_response(HTTPStatus.TOO_MANY_REQUESTS, headers={"Retry-After": "5"}),
            requests.ConnectionError("timeout"),
            response(7, "CCO"),
        ]
        rows = PubChemSource(["7"]).get_rows()
        self.assertEqual(rows, [{"mol_id": "7", "smiles": "CCO"}])
        self.assertEqual([c.args[0] for c in self.sleep.call_args_list], [5, 2])

    def test_final_backoff_applies_before_next_cid(self):
        self.get.side_effect = [
            http_response(HTTPStatus.SERVICE_UNAVAILABLE),
            http_response(HTTPStatus.SERVICE_UNAVAILABLE),
            http_response(HTTPStatus.SERVICE_UNAVAILABLE, headers={"Retry-After": "8"}),
            response(2, "CCO"),
        ]
        rows = PubChemSource(["1", "2"]).get_rows()
        self.assertEqual(rows[0]["mol_id"], "2")
        self.assertEqual([c.args[0] for c in self.sleep.call_args_list], [1, 2, 8])

    def test_skip_missing_and_broken_records(self):
        self.get.side_effect = [
            http_response(HTTPStatus.NOT_FOUND),
            http_response(body=b"<html>busy</html>"),
            http_response(body=b"{}"),
            response(999, "CCO"),
            response(5, None),
        ]
        self.assertEqual(
            PubChemSource(["1", "2", "3", "4", "5"]).get_rows(),
            [{"mol_id": "5", "smiles": ""}],
        )
        self.assertEqual(self.get.call_count, 5)

    def test_no_records_is_an_explicit_failure(self):
        self.get.side_effect = requests.Timeout("timed out")
        with self.assertRaisesRegex(ValueError, "No PubChem records"):
            PubChemSource(["7"]).get_rows()
        self.assertEqual(self.get.call_count, 3)

    def test_retry_after_formats(self):
        self.assertEqual(retry_after_seconds("invalid"), 0)
        self.assertEqual(retry_after_seconds("Sun, 06 Nov 1994 08:49:37 GMT"), 0)
        self.assertGreater(retry_after_seconds("Wed, 01 Jan 2098 00:00:00 GMT"), 0)
