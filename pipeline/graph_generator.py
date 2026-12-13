"""Run the analysis for any source of molecule rows."""

import logging
from pathlib import Path

from pipeline.clustering import clusterise
from pipeline.properties_calculation import WorkerSetting, calculate_properties
from pipeline.reporting import log_statistics, write_csv
from pipeline.sources.base import Source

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
        self.graph_paths = (
            self.output_folder / "molecules.html",
            self.output_folder / "molecules.js",
        )

    @property
    def output_paths(self) -> tuple[Path, ...]:
        """Return the paths the pipeline can write or remove."""
        return (self.output_file_path, self.invalid_output_file_path, *self.graph_paths)

    def run(self) -> None:
        """Process molecules, write results and remove outputs absent from this run."""
        output_paths = self.output_paths
        if len({path.resolve() for path in output_paths}) != len(output_paths):
            raise ValueError("Output files must have distinct paths")

        self.output_folder.mkdir(parents=True, exist_ok=True)
        logger.info("Loading rows from %s", type(self.source).__name__)
        rows = self.source.get_rows()
        valid, invalid = calculate_properties(rows, self.workers)
        log_statistics(valid, len(invalid))

        generated = set()
        for path, records in (
            (self.invalid_output_file_path, invalid),
            (self.output_file_path, [molecule.to_report() for molecule in valid]),
        ):
            if records:
                write_csv(path, records)
                generated.add(path)
        logger.info("Processed %d valid and %d invalid rows", len(valid), len(invalid))

        if len(valid) >= 2:
            # Load the visualization stack only for runs that produce a graph.
            from pipeline.plotting import plot_graph

            labels = clusterise(valid)
            logger.info("Drawing %d clusters", len(set(labels)))
            plot_graph(valid, labels, str(self.output_folder))
            logger.info("Saved graph to %s", self.output_folder)
            generated.update(self.graph_paths)
        else:
            logger.info("Graph requires at least two valid molecules")

        for path in output_paths:
            if path not in generated:
                path.unlink(missing_ok=True)
