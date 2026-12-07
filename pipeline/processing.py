"""Calculate descriptors in input order."""

import logging
import os
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from multiprocessing import get_context
from typing import Literal

from pipeline.molecules import Molecule

WorkerSetting = int | Literal["auto"]
# Conservative opt-in cutoff from the repeated-SMILES benchmark in README.
AUTO_POOL_MIN_ROWS = 11_200
logger = logging.getLogger(__name__)


def worker_count(rows: int, requested: WorkerSetting) -> int:
    """Determine the number of worker processes to use for descriptor calculation.
    If requested is "auto", it will use a conservative default based on the number of rows and available CPU cores. Otherwise, it will use the requested number of workers,
    but not more than the number of rows or available CPU cores.
    """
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
    """"Calculate molecular properties for a list of rows in parallel, preserving input order.
    Returns a tuple of (valid_molecules, invalid_rows).
    Each row must contain a 'smiles' key. Invalid SMILES will result in None"""
    count = worker_count(len(rows), workers)
    logger.info(
        "Calculating descriptors for %d rows using %d process(es)", len(rows), count
    )
    valid, invalid = [], []
    with ExitStack() as stack:
        if count == 1:
            molecules = map(Molecule.from_row, rows)
        else:
            chunksize = max(1, len(rows) // (4 * count))
            logger.debug("Descriptor pool chunksize=%d", chunksize)
            pool = stack.enter_context(
                ProcessPoolExecutor(max_workers=count, mp_context=get_context("spawn"))
            )
            molecules = pool.map(Molecule.from_row, rows, chunksize=chunksize)
        for row, molecule in zip(rows, molecules, strict=True):
            if molecule is None:
                logger.debug("Invalid molecule mol_id=%r", row.get("mol_id"))
                invalid.append(row)
            else:
                valid.append(molecule)
    return valid, invalid
