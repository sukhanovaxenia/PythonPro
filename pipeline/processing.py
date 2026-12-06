"""Calculate descriptors in input order."""

import logging
import os
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from typing import Literal

from pipeline.molecules import Molecule

WorkerSetting = int | Literal["auto"]
# Conservative opt-in cutoff from the repeated-SMILES benchmark in README.
AUTO_POOL_MIN_ROWS = 11_200
logger = logging.getLogger(__name__)


def worker_count(rows: int, requested: WorkerSetting) -> int:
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
    count = worker_count(len(rows), workers)
    if workers == "auto":
        logger.info("Selected %d process(es) for %d rows", count, len(rows))
    if count == 1:
        molecules = [Molecule.from_row(row) for row in rows]
    else:
        chunksize = max(1, len(rows) // (4 * count))
        with ProcessPoolExecutor(
            max_workers=count, mp_context=get_context("spawn")
        ) as pool:
            molecules = list(pool.map(Molecule.from_row, rows, chunksize=chunksize))

    valid, invalid = [], []
    for row, molecule in zip(rows, molecules, strict=True):
        if molecule is None:
            invalid.append(row)
        else:
            valid.append(molecule)
    return valid, invalid
