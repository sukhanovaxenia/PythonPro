"""CSV reports and the console summary."""

import csv
import logging
from pathlib import Path

from pipeline.molecules import Molecule

logger = logging.getLogger(__name__)


def write_csv(file_path: str, values: list[dict]) -> None:
    """Writes a list of dictionaries to a CSV file at the specified path.
    Creates the parent directory if it does not exist. If the list is empty, no file is created."""
    if values:
        path = Path(file_path)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(file, fieldnames=list(values[0]))
            writer.writeheader()
            writer.writerows(values)
        logger.info("Wrote %d rows to %s", len(values), path)


def print_statistics(molecules: list[Molecule], invalid_count: int) -> None:
    """Prints statistics about the valid and invalid molecules to the console."""
    total = len(molecules) + invalid_count
    print(f"Valid molecules: {len(molecules)} / {total}")
    print(f"Ro5 pass: {sum(m.ro5_pass for m in molecules)} / {total}")
    if molecules:
        print(
            f"MW range: {min(m.MW for m in molecules):.1f} — {max(m.MW for m in molecules):.1f}"
        )
        for m in molecules[:10]:
            print(m.mol_id, m.MW, m.LogP, m.TPSA, m.QED, m.ro5_pass)
