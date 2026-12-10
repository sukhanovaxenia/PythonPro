"""CSV reports and logged molecule statistics."""

import csv
import logging
from pathlib import Path

from pipeline.molecules import Molecule

logger = logging.getLogger(__name__)


def write_csv(file_path: Path, values: list[dict]) -> None:
    """Replace the report or remove a previous report if this run has no rows."""
    path = Path(file_path)
    if not values:
        path.unlink(missing_ok=True)
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(values[0]))
        writer.writeheader()
        writer.writerows(values)
    logger.info("Wrote %d rows to %s", len(values), path)


def log_statistics(molecules: list[Molecule], invalid_count: int) -> None:
    """Log the counts, molecular weight range and first ten valid molecules."""
    total = len(molecules) + invalid_count
    logger.info("Valid molecules: %d / %d", len(molecules), total)
    logger.info("Ro5 pass: %d / %d", sum(m.ro5_pass for m in molecules), total)
    if molecules:
        logger.info(
            "MW range: %.1f — %.1f",
            min(m.MW for m in molecules),
            max(m.MW for m in molecules),
        )
        for m in molecules[:10]:
            logger.info(
                "%s %s %s %s %s %s", m.mol_id, m.MW, m.LogP, m.TPSA, m.QED, m.ro5_pass
            )
