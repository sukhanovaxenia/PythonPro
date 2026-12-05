"""Calculate descriptors in input order."""

from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

from pipeline.molecules import Molecule


def calculate_properties(
    rows: list[dict], workers: int = 1
) -> tuple[list[Molecule], list[dict]]:
    if workers < 1:
        raise ValueError("workers must be positive")
    if workers == 1 or len(rows) < 2:
        molecules = [Molecule.from_row(row) for row in rows]
    else:
        count = min(workers, len(rows))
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
