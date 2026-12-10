"""Compatibility wrapper for the original CSV command and public imports."""

from main import CsvGraphGenerator as GraphGenerator
from main import main as run_cli
from pipeline.molecules import Molecule

__all__ = ["GraphGenerator", "Molecule"]


def main() -> None:
    run_cli(legacy_csv=True)


if __name__ == "__main__":
    main()
