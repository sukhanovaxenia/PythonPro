"""Run the analysis for any source of molecule rows."""

import logging
from pathlib import Path

from pipeline.clustering import clusterise
from pipeline.processing import WorkerSetting, calculate_properties
from pipeline.reporting import print_statistics, write_csv
from pipeline.sources import Source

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
        self.output_folder = output_folder
        self.output_file_path = str(Path(output_folder) / output_name)
        self.invalid_output_file_path = str(Path(output_folder) / invalid_name)
        self._rows = []
        self._valid_molecules = []
        self._invalid_molecules = []
        self._cluster_labels = []

    def load_molecule(self) -> None:
        self._rows = self.source.get_rows()

    def calculate_properties(self) -> None:
        self._valid_molecules, self._invalid_molecules = calculate_properties(
            self._rows, self.workers
        )

    def print_statistics(self) -> None:
        print_statistics(self._valid_molecules, len(self._invalid_molecules))

    def clusterise(self) -> None:
        self._cluster_labels = clusterise(self._valid_molecules)

    def plot_graph(self) -> None:
        from pipeline.plotting import plot_graph

        plot_graph(self._valid_molecules, self._cluster_labels, self.output_folder)

    def filter_output(self) -> list[dict]:
        return [molecule.to_report() for molecule in self._valid_molecules]

    save_processed_data = staticmethod(write_csv)

    def run(self) -> None:
        Path(self.output_folder).mkdir(parents=True, exist_ok=True)
        self.load_molecule()
        logger.info(
            "Calculating descriptors for %d rows (workers=%s)",
            len(self._rows),
            self.workers,
        )
        self.calculate_properties()
        self.print_statistics()
        self.save_processed_data(self.invalid_output_file_path, self._invalid_molecules)
        self.save_processed_data(self.output_file_path, self.filter_output())
        logger.info(
            "Processed %d valid and %d invalid rows",
            len(self._valid_molecules),
            len(self._invalid_molecules),
        )
        if len(self._valid_molecules) < 2:
            logger.info("Graph requires at least two valid molecules")
            return
        self.clusterise()
        logger.info("Drawing %d clusters", len(set(self._cluster_labels)))
        self.plot_graph()
        logger.info("Saved graph to %s", self.output_folder)
