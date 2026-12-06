"""Read SMILES from PubChem PUG REST by compound ID (CID)."""

import logging
import time
from datetime import UTC, datetime
from email.utils import parsedate_to_datetime  # for parsing HTTP date headers

import requests

from pipeline.sources.base import Source

logger = logging.getLogger(__name__)
COMPOUND_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid"
MIN_INTERVAL = 0.3
MAX_ATTEMPTS = 3
TRANSIENT_STATUS = {408, 429, 500, 502, 503, 504}


def retry_after_seconds(header: str | None) -> float:
    """Retry-After can contain a delay in seconds or an HTTP date."""
    if not header:
        return 0
    header = header.strip()
    if header.isascii() and header.isdigit():  # Retry-After is a number of seconds
        return int(header)
    try:
        retry_at = parsedate_to_datetime(header)
        return max(0, (retry_at - datetime.now(UTC)).total_seconds())
    except (TypeError, ValueError, OverflowError):
        return 0


class PubChemSource(Source):
    """Fetches molecules from PubChem by compound ID (CID) and returns them as a list of dictionaries.
    Each dictionary contains 'mol_id' and 'smiles' keys."""

    def __init__(self, cids: list[str]) -> None:
        self.cids = cids
        self.next_request = 0.0

    def _fetch(self, session: requests.Session, cid: str) -> dict | None:
        """Fetch a single CID from PubChem and return a row dict or None if not found."""
        url = f"{COMPOUND_URL}/{cid}/property/SMILES/JSON"
        for attempt in range(1, MAX_ATTEMPTS + 1):
            logger.debug("Fetching PubChem CID %s (attempt %d)", cid, attempt)
            wait = self.next_request - time.monotonic()
            if wait > 0:
                time.sleep(wait)
            delay = MIN_INTERVAL
            try:
                with session.get(url, timeout=10) as response:
                    response.raise_for_status()
                    data = response.json()
                record = data["PropertyTable"]["Properties"][0]
                if str(record["CID"]) != cid:
                    raise ValueError("unexpected CID in response")
                smiles = record.get("SMILES")
                if smiles is None:
                    smiles = ""
                if not isinstance(smiles, str):
                    raise TypeError("SMILES field must be a string")
                return {"mol_id": cid, "smiles": smiles}
            except requests.HTTPError as error:
                status = error.response.status_code
                if status not in TRANSIENT_STATUS:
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
            except (
                KeyError,
                IndexError,
                TypeError,
                ValueError,
                requests.RequestException,
            ) as error:
                logger.warning(
                    "Skipping CID %s: invalid PubChem response (%s)", cid, error
                )
                return None
            finally:
                # A server-requested pause also applies before moving to the next CID.
                self.next_request = time.monotonic() + delay

            logger.warning(
                "CID %s: attempt %d/%d failed (%s)", cid, attempt, MAX_ATTEMPTS, reason
            )
        logger.warning("Skipping CID %s after %d attempts", cid, MAX_ATTEMPTS)
        return None

    def get_rows(self) -> list[dict]:
        """Fetch all CIDs from PubChem and return a list of row dicts.
        Raises ValueError if no valid records are retrieved."""
        rows = []
        seen = set()
        with requests.Session() as session:
            for value in self.cids:
                cid = str(value).strip().lstrip("0")
                if not cid.isascii() or not cid.isdigit():  # skip invalid CID values
                    logger.warning("Skipping invalid PubChem CID: %r", value)
                    continue
                if cid in seen:  # skip duplicates
                    continue
                seen.add(cid)
                row = self._fetch(session, cid)
                if row is not None:
                    rows.append(row)
        logger.info(
            "PubChem returned %d of %d distinct valid CIDs", len(rows), len(seen)
        )
        if not rows:
            raise ValueError("No PubChem records retrieved; see preceding CID warnings")
        return rows
