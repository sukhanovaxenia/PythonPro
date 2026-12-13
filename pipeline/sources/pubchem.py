"""Read SMILES from PubChem PUG REST by compound ID (CID)."""

import logging
import time
from datetime import UTC, datetime
from email.utils import parsedate_to_datetime
from http import HTTPStatus

import requests

from pipeline.sources.base import Source

logger = logging.getLogger(__name__)


def retry_after_seconds(header: str | None) -> float:
    """Retry-After can contain a delay in seconds or an HTTP date."""
    if not header:
        return 0.0
    header = header.strip()
    if header.isascii() and header.isdigit():  # Retry-After is a number of seconds
        return float(header)
    try:
        retry_at = parsedate_to_datetime(header)
        return max(0.0, (retry_at - datetime.now(UTC)).total_seconds())
    except (TypeError, ValueError, OverflowError):
        logger.debug("Ignoring unreadable Retry-After header %r", header)
        return 0.0


class PubChemSource(Source):
    """Fetches molecules from PubChem by compound ID (CID) and returns them as a list of dictionaries.
    Each dictionary contains 'mol_id' and 'smiles' keys."""

    COMPOUND_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid"
    MIN_INTERVAL = 0.3
    MAX_ATTEMPTS = 3
    TRANSIENT_STATUS = (
        HTTPStatus.REQUEST_TIMEOUT,
        HTTPStatus.TOO_MANY_REQUESTS,
        HTTPStatus.INTERNAL_SERVER_ERROR,
        HTTPStatus.BAD_GATEWAY,
        HTTPStatus.SERVICE_UNAVAILABLE,
        HTTPStatus.GATEWAY_TIMEOUT,
    )

    def __init__(self, cids: list[str], compound_url: str = COMPOUND_URL) -> None:
        self.cids = cids
        self.compound_url = compound_url.rstrip("/")
        self.next_request_at = 0.0

    @staticmethod
    def _parse_response(response: requests.Response, cid: str) -> dict[str, str] | None:
        """Extract a mol_id/SMILES row or skip a malformed response."""
        try:
            record = response.json()["PropertyTable"]["Properties"][0]
            if str(record["CID"]) != cid:
                raise ValueError("unexpected CID in response")
            smiles = record.get("SMILES")
            if smiles is None:
                smiles = ""
            if not isinstance(smiles, str):
                raise TypeError("SMILES field must be a string")
        except (KeyError, IndexError, TypeError, ValueError) as error:
            logger.warning("Skipping CID %s: invalid PubChem response (%s)", cid, error)
            return None
        return {"mol_id": cid, "smiles": smiles}

    def _fetch_row(self, session: requests.Session, cid: str) -> dict[str, str] | None:
        """Return one molecule row, or None when the CID cannot be retrieved."""
        url = f"{self.compound_url}/{cid}/property/SMILES/JSON"
        for attempt in range(1, self.MAX_ATTEMPTS + 1):
            logger.debug("Fetching PubChem CID %s (attempt %d)", cid, attempt)
            wait = self.next_request_at - time.monotonic()
            if wait > 0:
                time.sleep(wait)
            delay = self.MIN_INTERVAL
            try:
                with session.get(url, timeout=10) as response:
                    response.raise_for_status()
            except requests.HTTPError as error:
                status = error.response.status_code
                if status not in self.TRANSIENT_STATUS:
                    logger.warning("Skipping CID %s: HTTP %s", cid, status)
                    return None
                delay = max(
                    2 ** (attempt - 1),
                    retry_after_seconds(error.response.headers.get("Retry-After")),
                )
                reason = f"HTTP {status}"
            except (
                requests.Timeout,
                requests.ConnectionError,
                requests.exceptions.ChunkedEncodingError,
            ) as error:
                delay = 2 ** (attempt - 1)
                reason = str(error)
            except requests.RequestException as error:
                logger.warning(
                    "Skipping CID %s: PubChem request failed (%s)", cid, error
                )
                return None
            else:
                return self._parse_response(response, cid)
            finally:
                # A server-requested pause also applies before moving to the next CID.
                self.next_request_at = time.monotonic() + delay

            logger.warning(
                "CID %s: attempt %d/%d failed (%s)",
                cid,
                attempt,
                self.MAX_ATTEMPTS,
                reason,
            )
        logger.warning("Skipping CID %s after %d attempts", cid, self.MAX_ATTEMPTS)
        return None

    def _normalized_cids(self) -> list[str]:
        cids = []
        for value in self.cids:
            cid = str(value).strip().lstrip("0")
            if cid.isascii() and cid.isdigit():
                cids.append(cid)
            else:
                logger.warning("Skipping invalid PubChem CID: %r", value)
        return list(dict.fromkeys(cids))

    def get_rows(self) -> list[dict]:
        """Retrieve distinct CIDs in input order. Fail if no records were retrieved."""
        cids = self._normalized_cids()
        rows = []
        with requests.Session() as session:
            for cid in cids:
                row = self._fetch_row(session, cid)
                if row is not None:
                    rows.append(row)
        logger.info(
            "PubChem returned %d of %d distinct valid CIDs", len(rows), len(cids)
        )
        if not rows:
            raise ValueError("No PubChem records retrieved; see preceding CID warnings")
        return rows
