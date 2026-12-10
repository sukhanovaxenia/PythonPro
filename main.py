"""Run the molecule pipeline with a CSV, PubChem or REINVENT source."""

import argparse
import logging
from pathlib import Path

from pipeline.cli import add_runtime_arguments, logged_run, positive_int
from pipeline.graph_generator import GraphGenerator
from pipeline.properties_calculation import WorkerSetting
from pipeline.sources import CsvSource, PubChemSource, ReinventSource


class CsvGraphGenerator(GraphGenerator):
    """Keep the original constructor with three explicit file paths."""

    def __init__(
        self,
        input_file_path: str,
        output_file_path: str,
        invalid_output_file_path: str,
        *,
        workers: WorkerSetting = 1,
    ) -> None:
        self.input_file_path = input_file_path
        super().__init__(
            CsvSource(input_file_path),
            str(Path(output_file_path).parent),
            workers=workers,
            output_name=Path(output_file_path).name,
            # This constructor accepts a full report path relative to the caller.
            invalid_name=str(Path(invalid_output_file_path).absolute()),
        )


def build_pipeline(
    source_class, output: str, workers: WorkerSetting, **source_options
) -> GraphGenerator:
    """Forward subcommand options to the selected source by their argument names."""
    return GraphGenerator(source_class(**source_options), output, workers=workers)


def main(*, legacy_csv: bool = False) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    add_runtime_arguments(parser)
    if legacy_csv:
        parser.add_argument("--input", "-i", default="molecules.csv")
        parser.add_argument("--output", "-o", default="molecules_processed.csv")
        parser.add_argument("--invalid_output", "-I", default="molecules_invalid")
        parser.add_argument("--input_dir", "-d", default="data")
        parser.add_argument("--output_dir", "-D", default="output")
    else:
        parser.add_argument("--output", default="output", help="output directory")
        sources = parser.add_subparsers(required=True)
        csv_parser = sources.add_parser("csv")
        csv_parser.add_argument("input_file_path")
        csv_parser.set_defaults(source_class=CsvSource)
        reinvent = sources.add_parser("reinvent")
        reinvent.add_argument(
            "--num-smiles", type=positive_int, default=argparse.SUPPRESS
        )
        reinvent.set_defaults(source_class=ReinventSource)
        pubchem = sources.add_parser("pubchem", help="fetch molecules by PubChem CID")
        pubchem.add_argument("cids", nargs="+", metavar="CID")
        pubchem.set_defaults(source_class=PubChemSource)

    args = parser.parse_args()
    with logged_run(parser, args):
        if legacy_csv:
            pipeline = CsvGraphGenerator(
                str(Path(args.input_dir) / args.input),
                str(Path(args.output_dir) / args.output),
                str(Path(args.output_dir) / args.invalid_output),
                workers=args.workers,
            )
        else:
            options = vars(args).copy()
            del options["log_level"], options["log_file"]
            pipeline = build_pipeline(**options)
        logging.getLogger(__name__).info(
            "Starting analysis with %s", type(pipeline.source).__name__
        )
        pipeline.run()


if __name__ == "__main__":
    main()
