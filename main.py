"""Run the molecule pipeline with a CSV, PubChem or REINVENT source."""

import argparse
import logging
import os
from pathlib import Path

from pipeline.cli import add_runtime_arguments, logged_run, positive_int
from pipeline.graph_generator import GraphGenerator
from pipeline.sources import CsvSource, PubChemSource, ReinventSource


def main() -> None:
    """Read CLI arguments and run the selected molecule source."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="output", help="output directory")
    add_runtime_arguments(parser)
    sources = parser.add_subparsers(dest="source", required=True)
    sources.add_parser("csv").add_argument("input_file_path")
    sources.add_parser("reinvent").add_argument(
        "--num-smiles", type=positive_int, default=30
    )
    pubchem = sources.add_parser("pubchem", help="fetch molecules by PubChem CID")
    pubchem.add_argument(
        "cids", nargs="+", metavar="CID", help="one or more PubChem compound IDs"
    )
    pubchem.add_argument(
        "--compound-url",
        default=os.environ.get("PUBCHEM_BASE_URL", PubChemSource.COMPOUND_URL),
        help="PubChem CID endpoint (overrides PUBCHEM_BASE_URL)",
    )
    args = parser.parse_args()
    with logged_run(parser, args):
        logging.getLogger(__name__).info(
            "Starting %s analysis in %s", args.source, args.output
        )
        if args.source == "csv":
            source = CsvSource(args.input_file_path)
        elif args.source == "pubchem":
            source = PubChemSource(args.cids, compound_url=args.compound_url)
        else:
            source = ReinventSource(args.num_smiles)
        pipeline = GraphGenerator(source, args.output, workers=args.workers)
        if args.source == "csv" and Path(args.input_file_path).resolve() in {
            path.resolve() for path in pipeline.output_paths
        }:
            raise ValueError("Input and output files must have distinct paths")
        pipeline.run()


if __name__ == "__main__":
    main()
