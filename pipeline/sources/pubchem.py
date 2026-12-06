"""Read SMILES from PubChem PUG REST by compound ID (CID)."""

import json
import logging
import time
from datetime import UTC, datetime
from email.utils import parsedate_to_datetime
from http.client import HTTPException
from urllib.error import HTTPError, URLError
from urllib.request import urlopen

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
    if header.isascii() and header.isdigit():
        return int(header)
    try:
        retry_at = parsedate_to_datetime(header)
        return max(0, (retry_at - datetime.now(UTC)).total_seconds())
    except (TypeError, ValueError, OverflowError):
        return 0


class PubChemSource(Source):
    def __init__(self, cids: list[str]) -> None:
        self.cids = cids
        self.next_request = 0.0

    def _fetch(self, cid: str) -> dict | None:
        url = f"{COMPOUND_URL}/{cid}/property/SMILES/JSON"
        for attempt in range(1, MAX_ATTEMPTS + 1):
            wait = self.next_request - time.monotonic()
            if wait > 0:
                time.sleep(wait)
            delay = MIN_INTERVAL
            try:
                with urlopen(url, timeout=10) as response:
                    data = json.load(response)
                record = data["PropertyTable"]["Properties"][0]
                if str(record["CID"]) != cid:
                    raise ValueError("unexpected CID in response")
                smiles = record.get("SMILES")
                if smiles is None:
                    smiles = ""
                if not isinstance(smiles, str):
                    raise TypeError("SMILES field must be a string")
                return {"mol_id": cid, "smiles": smiles}
            except HTTPError as error:
                with error:
                    if error.code not in TRANSIENT_STATUS:
                        logger.warning("Skipping CID %s: HTTP %s", cid, error.code)
                        return None
                    delay = max(
                        2 ** (attempt - 1),
                        retry_after_seconds(error.headers.get("Retry-After")),
                    )
                    reason = f"HTTP {error.code}"
            except (URLError, OSError, HTTPException) as error:
                delay = 2 ** (attempt - 1)
                reason = str(error)
            except (KeyError, IndexError, TypeError, ValueError) as error:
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
        rows = []
        seen = set()
        for value in self.cids:
            cid = str(value).strip().lstrip("0")
            if not cid.isascii() or not cid.isdigit():
                logger.warning("Skipping invalid PubChem CID: %r", value)
                continue
            if cid in seen:
                continue
            seen.add(cid)
            row = self._fetch(cid)
            if row is not None:
                rows.append(row)
        logger.info(
            "PubChem returned %d of %d distinct valid CIDs", len(rows), len(seen)
        )
        if not rows:
            raise ValueError("No PubChem records retrieved; see preceding CID warnings")
        return rows
