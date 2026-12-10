"""Shared options and logging for command-line runs."""

import argparse
import logging
import time
from contextlib import contextmanager
from pathlib import Path
from typing import Literal

logger = logging.getLogger(__name__)


def positive_int(value: str) -> int:
    """Parse a positive integer command-line argument."""
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return number


def parse_workers(value: str) -> int | Literal["auto"]:
    """Accept an explicit process count or automatic selection."""
    if value == "auto":
        return "auto"
    return positive_int(value)


def add_runtime_arguments(parser: argparse.ArgumentParser) -> None:
    """Register common processing and logging options."""
    parser.add_argument(
        "--workers",
        type=parse_workers,
        default=1,
        help="descriptor processes: positive integer or auto (default: 1)",
    )
    add_log_arguments(parser)


def add_log_arguments(parser: argparse.ArgumentParser) -> None:
    """Register the log threshold and optional log destination."""
    parser.add_argument(
        "--log-level",
        choices=["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"],
        default="INFO",
    )
    parser.add_argument("--log-file", help="also save pipeline logs to this file")


def configure_logging(args: argparse.Namespace) -> None:
    """Send application logs to stderr and an optional file; keep dependency logs at WARNING or above."""
    handlers = [logging.StreamHandler()]
    if args.log_file:
        path = Path(args.log_file)
        path.parent.mkdir(parents=True, exist_ok=True)
        handlers.append(logging.FileHandler(path, encoding="utf-8"))
    level = getattr(logging, args.log_level)
    for handler in handlers:
        handler.setLevel(level)
    logging.basicConfig(
        level=max(level, logging.WARNING),
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
        handlers=handlers,
        force=True,
    )
    for name in ("pipeline", "benchmarks", "__main__", "main", "reference_pipeline"):
        logging.getLogger(name).setLevel(level)


@contextmanager
def logged_run(parser: argparse.ArgumentParser, args: argparse.Namespace):
    """Report CLI failures once and retain tracebacks in DEBUG mode."""
    try:
        configure_logging(args)
        start = time.perf_counter()
        yield
        logger.info("Run completed in %.3f s", time.perf_counter() - start)
    except Exception as error:
        if not logger.isEnabledFor(logging.ERROR):
            parser.exit(1, f"Pipeline failed: {error}\n")
        logger.error(
            "Pipeline failed: %s", error, exc_info=logger.isEnabledFor(logging.DEBUG)
        )
        parser.exit(1)
