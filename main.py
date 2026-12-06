"""Run the molecule pipeline with a CSV, PubChem or REINVENT source."""

import argparse
import logging
import subprocess
from pathlib import Path

from pipeline.graph_generator import GraphGenerator
from pipeline.processing import WorkerSetting
from pipeline.sources import CsvSource, PubChemSource, ReinventSource


def positive_int(value: str) -> int:
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return number


def parse_workers(value: str) -> WorkerSetting:
    if value == "auto":
        return "auto"
    return positive_int(value)


def add_runtime_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--workers",
        type=parse_workers,
        default=1,
        help="descriptor processes: positive integer or auto (default: 1)",
    )
    parser.add_argument(
        "--log-level", choices=["DEBUG", "INFO", "WARNING", "ERROR"], default="INFO"
    )
    parser.add_argument("--log-file", help="also save pipeline logs to this file")


def configure_logging(args: argparse.Namespace) -> None:
    handlers = [logging.StreamHandler()]
    if args.log_file:
        Path(args.log_file).parent.mkdir(parents=True, exist_ok=True)
        handlers.append(logging.FileHandler(args.log_file, encoding="utf-8"))
    logging.basicConfig(
        level=args.log_level,
        format="%(levelname)s %(name)s: %(message)s",
        handlers=handlers,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="output", help="output directory")
    add_runtime_arguments(parser)
    sources = parser.add_subparsers(dest="source", required=True)
    sources.add_parser("csv").add_argument("input_file_path")
    sources.add_parser("reinvent").add_argument(
        "--num-smiles", type=positive_int, default=30
    )
    sources.add_parser("pubchem", help="fetch molecules by PubChem CID").add_argument(
        "cids", nargs="+", metavar="CID", help="one or more PubChem compound IDs"
    )
    args = parser.parse_args()
    configure_logging(args)
    try:
        if args.source == "csv":
            source = CsvSource(args.input_file_path)
        elif args.source == "pubchem":
            source = PubChemSource(args.cids)
        else:
            source = ReinventSource(args.num_smiles)
        GraphGenerator(source, args.output, workers=args.workers).run()
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        logging.getLogger(__name__).error("Pipeline failed: %s", error)
        parser.exit(1)


if __name__ == "__main__":
    main()
