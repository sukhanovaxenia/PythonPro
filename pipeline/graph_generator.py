"""Run the analysis for any source of molecule rows."""

import logging
from pathlib import Path

from pipeline.clustering import clusterise
from pipeline.properties_calculation import WorkerSetting, calculate_properties
from pipeline.reporting import log_statistics, write_csv
from pipeline.sources import CsvSource, Source

logger = logging.getLogger(__name__)


class GraphGenerator:
    def __init__(
        self,
        source: Source,
        output_folder: str,
        *,
        workers: WorkerSetting = 1,
        output_name: str = "molecules_processed.csv",
        invalid_name: str = "molecules_invalid.csv",
    ) -> None:
        self.source = source
        self.workers = workers
        self.output_folder = Path(output_folder)
        self.output_file_path = self.output_folder / output_name
        self.invalid_output_file_path = self.output_folder / invalid_name

    def run(self) -> None:
        # Empty reports from a previous run can be removed, so reserve their paths.
        paths = [
            self.output_file_path,
            self.invalid_output_file_path,
            self.output_folder / "molecules.html",
            self.output_folder / "molecules.js",
        ]
        if isinstance(self.source, CsvSource):
            paths.append(Path(self.source.input_file_path))
        if len({path.resolve() for path in paths}) != len(paths):
            raise ValueError("Input and output files must have distinct paths")
        self.output_folder.mkdir(parents=True, exist_ok=True)
        logger.info("Loading rows from %s", type(self.source).__name__)
        rows = self.source.get_rows()
        valid, invalid = calculate_properties(rows, self.workers)
        log_statistics(valid, len(invalid))
        write_csv(self.invalid_output_file_path, invalid)
        write_csv(self.output_file_path, [molecule.to_report() for molecule in valid])
        logger.info("Processed %d valid and %d invalid rows", len(valid), len(invalid))

        if len(valid) < 2:
            for name in ("molecules.html", "molecules.js"):
                (self.output_folder / name).unlink(missing_ok=True)
            logger.info("Graph requires at least two valid molecules")
            return

        # Load the visualization stack only for runs that actually produce a graph.
        from pipeline.plotting import DEFAULT_SERIES, plot_graph

        labels = clusterise(valid)
        logger.info("Drawing %d clusters", len(set(labels)))
        plot_graph(valid, labels, str(self.output_folder), series=DEFAULT_SERIES)
        logger.info("Saved graph to %s", self.output_folder)
