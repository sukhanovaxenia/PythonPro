"""Molecule source that reads a csv file."""

import csv
import logging

from pipeline.sources.base import Source

logger = logging.getLogger(__name__)


class CsvSource(Source):
    """Reads molecules from a csv file with mol_id and smiles columns."""

    def __init__(self, input_file_path: str) -> None:
        """Creates the source.

        Args:
            input_file_path: csv file with mol_id and smiles columns.
        """
        self.input_file_path = input_file_path

    def get_rows(self) -> list[dict]:
        """Reads rows from the csv file."""
        logger.info("Reading CSV %s", self.input_file_path)
        with open(self.input_file_path, newline="", encoding="utf-8-sig") as input_file:
            reader = csv.DictReader(input_file)
            if not {"mol_id", "smiles"}.issubset(reader.fieldnames or []):
                raise ValueError("Input CSV must contain mol_id and smiles columns")
            rows = []
            for row in reader:
                if None in row:
                    raise ValueError(
                        f"{self.input_file_path}: too many CSV fields at line {reader.line_num}"
                    )
                rows.append(row)
            return rows
