"""Calculate descriptors in input order."""

import logging
import os
from collections.abc import Iterable
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from typing import Literal

from pipeline.molecules import Molecule

WorkerSetting = int | Literal["auto"]
# Conservative opt-in cutoff from the repeated-SMILES benchmark in README.
AUTO_POOL_MIN_ROWS = 11_200
logger = logging.getLogger(__name__)


def worker_count(rows: int, requested: WorkerSetting) -> int:
    """Choose one process for small auto runs and cap explicit counts at the row count."""
    if requested == "auto":
        if rows < AUTO_POOL_MIN_ROWS:
            return 1
        cpus = (
            len(os.sched_getaffinity(0))
            if hasattr(os, "sched_getaffinity")
            else os.cpu_count()
        )
        return min(4, cpus or 1)
    if requested < 1:
        raise ValueError("workers must be positive")
    return min(requested, max(1, rows))


def calculate_properties(
    rows: list[dict], workers: WorkerSetting = 1
) -> tuple[list[Molecule], list[dict]]:
    """Calculate descriptors and return valid molecules and rejected rows in input order."""
    count = worker_count(len(rows), workers)
    logger.info(
        "Calculating descriptors for %d rows using %d process(es)", len(rows), count
    )
    if count == 1:
        return separate_rows(rows, map(Molecule.from_row, rows))

    chunksize = max(1, len(rows) // (4 * count))
    logger.debug("Descriptor pool chunksize=%d", chunksize)
    with ProcessPoolExecutor(
        max_workers=count, mp_context=get_context("spawn")
    ) as pool:
        return separate_rows(
            rows, pool.map(Molecule.from_row, rows, chunksize=chunksize)
        )


def separate_rows(
    rows: list[dict], molecules: Iterable[Molecule | None]
) -> tuple[list[Molecule], list[dict]]:
    """Collect results as they arrive, keeping the input row for each rejected molecule."""
    valid, invalid = [], []
    for row, molecule in zip(rows, molecules, strict=True):
        if molecule is None:
            logger.debug("Invalid molecule mol_id=%r", row.get("mol_id"))
            invalid.append(row)
        else:
            valid.append(molecule)
    return valid, invalid
