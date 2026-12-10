"""Molecule source that reads a csv file."""

import csv
import logging

from pipeline.sources.base import Source

logger = logging.getLogger(__name__)


class CsvSource(Source):
    """Reads molecules from a csv file with mol_id and smiles columns."""

    REQUIRED_FIELDS = ("mol_id", "smiles")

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
            if reader.fieldnames is None:
                raise ValueError(f"{self.input_file_path}: empty CSV; header required")
            missing = [
                field
                for field in self.REQUIRED_FIELDS
                if field not in reader.fieldnames
            ]
            if missing:
                raise ValueError(
                    f"{self.input_file_path}: missing CSV columns: {', '.join(missing)}"
                )
            rows = []
            errors = []
            for row in reader:
                if None in row.keys():  # noqa: SIM118 -- DictReader puts excess fields under the None key.
                    errors.append(f"too many CSV fields at line {reader.line_num}")
                elif None in row.values():
                    errors.append(f"too few CSV fields at line {reader.line_num}")
                else:
                    rows.append(row)
            if errors:
                raise ValueError(f"{self.input_file_path}: " + "\n".join(errors))
            return rows
