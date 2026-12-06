"""Run independent descriptor measurements sequentially in fresh interpreters."""

import argparse
import subprocess
import sys
from itertools import product
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", default="data/molecules.csv")
    parser.add_argument("--runs", type=int, default=3)
    parser.add_argument("--copies", type=int, nargs="+", default=[1, 20, 100, 400])
    parser.add_argument("--workers", type=int, nargs="+", default=[1, 2, 4])
    parser.add_argument("--output", type=Path, default=Path("output_benchmark"))
    args = parser.parse_args()
    if min(args.runs, *args.copies, *args.workers) < 1:
        parser.error("--runs, --copies and --workers must be positive")

    args.output.mkdir(parents=True, exist_ok=True)
    for run, copies, workers in product(
        range(1, args.runs + 1), dict.fromkeys(args.copies), dict.fromkeys(args.workers)
    ):
        report = args.output / f"run-{run}-{copies}-{workers}.txt"
        command = [
            sys.executable,
            "-m",
            "benchmarks.processing",
            "--csv",
            args.csv,
            "--copies",
            str(copies),
            "--workers",
            str(workers),
        ]
        result = subprocess.run(command, stdout=subprocess.PIPE, check=True)
        report.write_bytes(result.stdout)
        print(report, flush=True)


if __name__ == "__main__":
    main()
