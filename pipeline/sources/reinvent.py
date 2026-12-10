"""Generate SMILES using an external REINVENT4 installation."""

import csv
import json
import logging
import os
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from pipeline.sources.base import Source

logger = logging.getLogger(__name__)


class ReinventSource(Source):
    def __init__(self, num_smiles: int = 30) -> None:
        self.executable = os.environ.get("REINVENT_EXECUTABLE")
        model_file = os.environ.get("REINVENT_MODEL_FILE")
        if not self.executable or not model_file:
            raise ValueError(
                "Set REINVENT_EXECUTABLE and REINVENT_MODEL_FILE for REINVENT sampling"
            )
        # Bare commands use PATH; paths must survive the sampling subprocess changing cwd.
        if os.path.dirname(self.executable):
            self.executable = str(
                Path(self.executable).expanduser().resolve(strict=True)
            )
        if num_smiles < 1:
            raise ValueError("num_smiles must be positive")
        self.model_file = str(Path(model_file).expanduser().resolve(strict=True))
        self.num_smiles = num_smiles

    def get_rows(self) -> list[dict]:
        with TemporaryDirectory() as folder:
            output = Path(folder) / "sampling.csv"
            config_path = Path(folder) / "sampling.json"
            config = {
                "run_type": "sampling",
                "device": "cpu",
                "parameters": {
                    "model_file": self.model_file,
                    "num_smiles": self.num_smiles,
                    "output_file": str(output),
                },
            }
            config_path.write_text(json.dumps(config), encoding="utf-8")
            logger.info("Sampling %d SMILES with REINVENT", self.num_smiles)
            subprocess.run(
                [self.executable, "-f", "json", str(config_path)],
                check=True,
                cwd=folder,
            )
            with output.open(newline="", encoding="utf-8-sig") as file:
                reader = csv.DictReader(file)
                if "SMILES" not in (reader.fieldnames or []):
                    raise ValueError(
                        "REINVENT sampling CSV must contain a SMILES column"
                    )
                rows = [
                    {"mol_id": f"REINV_{index}", "smiles": row["SMILES"]}
                    for index, row in enumerate(reader)
                ]
            logger.info("Read %d sampled records from REINVENT", len(rows))
            return rows
