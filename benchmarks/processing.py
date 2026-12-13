"""Measure the descriptor stage and resource use of its parent and pool workers."""

import argparse
import csv
import logging
import os
import resource
import sys
import time
from multiprocessing.util import Finalize
from pathlib import Path

from pipeline.cli import add_log_arguments, logged_run

logger = logging.getLogger(__name__)


def report_usage(role: str) -> None:
    usage = resource.getrusage(resource.RUSAGE_SELF)
    # macOS returns bytes, Linux returns KiB.
    rss_mib = usage.ru_maxrss / (1024**2 if sys.platform == "darwin" else 1024)
    print(
        f"{role:6} {os.getpid():7} {os.getppid():7} "
        f"{usage.ru_utime:8.3f} {usage.ru_stime:8.3f} {rss_mib:11.1f}",
        flush=True,
    )


def main() -> None:
    from pipeline.properties_calculation import calculate_properties

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", default="data/molecules.csv")
    parser.add_argument("--copies", type=int, default=1)
    parser.add_argument("--workers", type=int, default=1)
    add_log_arguments(parser)
    args = parser.parse_args()
    if args.copies < 1 or args.workers < 1:
        parser.error("--copies and --workers must be positive")
    with logged_run(parser, args):
        logger.info(
            "Profiling %s, copies=%d, workers=%d", args.csv, args.copies, args.workers
        )
        with Path(args.csv).open(newline="", encoding="utf-8-sig") as file:
            rows = list(csv.DictReader(file)) * args.copies
        print("role       pid    ppid   user_s    sys_s peak_RSS_MiB", flush=True)
        start = time.perf_counter()
        valid, invalid = calculate_properties(rows, workers=args.workers)
        elapsed = time.perf_counter() - start
        report_usage("parent")
        print(
            f"rows={len(rows)} workers={args.workers} valid={len(valid)} "
            f"invalid={len(invalid)} wall_s={elapsed:.4f}"
        )


if __name__ == "__main__":
    main()
elif __name__ == "__mp_main__":
    # spawn imports this entry point in each pool worker; report once at shutdown.
    Finalize(None, report_usage, args=("worker",), exitpriority=0)
