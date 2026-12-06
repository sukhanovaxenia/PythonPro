"""Original CSV command line interface for PythonPro."""

import argparse
from pathlib import Path

from main import add_runtime_arguments, configure_logging
from pipeline.graph_generator import GraphGenerator as AnalysisPipeline
from pipeline.molecules import Molecule
from pipeline.processing import WorkerSetting
from pipeline.sources import CsvSource

__all__ = ["GraphGenerator", "Molecule"]


class GraphGenerator(AnalysisPipeline):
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
            invalid_name=str(Path(invalid_output_file_path).absolute()),
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", "-i", default="molecules.csv")
    parser.add_argument("--output", "-o", default="molecules_processed.csv")
    parser.add_argument("--invalid_output", "-I", default="molecules_invalid")
    parser.add_argument("--input_dir", "-d", default="data")
    parser.add_argument("--output_dir", "-D", default="output")
    add_runtime_arguments(parser)
    args = parser.parse_args()
    configure_logging(args)
    source = Path(args.input_dir) / args.input
    print(f"Launching pipeline for {source.name}...")
    GraphGenerator(
        str(source),
        str(Path(args.output_dir) / args.output),
        str(Path(args.output_dir) / args.invalid_output),
        workers=args.workers,
    ).run()


if __name__ == "__main__":
    main()
