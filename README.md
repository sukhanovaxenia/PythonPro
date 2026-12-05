# PythonPro2026

## Description

This RDKit pipeline reads molecular SMILES from a CSV file or samples them with REINVENT4. It calculates MW, LogP, TPSA, HBD, HBA, rotatable bonds, ring count and QED, and reports whether all four configured Lipinski thresholds pass. The pipeline clusters Morgan fingerprints (radius 2, 4096 bits) with Butina using Tanimoto distances and displays the clusters in an interactive TMAP/Faerun graph.

## Structure

| Module | Responsibility |
| --- | --- |
| `main.py` | Select the CSV or REINVENT source and configure logging |
| `reference_pipeline.py` | Original CSV command and flags |
| `pipeline/sources/` | Read CSV rows or run REINVENT4 and convert its SMILES into rows |
| `pipeline/molecules.py`, `pipeline/processing.py` | Calculate descriptors and separate valid and invalid rows |
| `pipeline/clustering.py`, `pipeline/plotting.py` | Butina clusters and interactive TMAP/Faerun graph |
| `pipeline/reporting.py`, `pipeline/graph_generator.py` | Console and CSV output, pipeline orchestration |
| `tests/` | Regression and command-line tests |

## Running the pipeline

Use Python 3.12 or later and install the locked dependencies with `uv sync --locked`.

```bash
# Original CSV interface (-i, -o, -I, -d, -D)
uv run python reference_pipeline.py -d data -i molecules.csv -D output_check

# Modular CLI: global arguments go before the source name
uv run python main.py --output output_csv --workers 2 --log-file output_csv/run.log csv data/molecules.csv
```

The standard output includes a summary and the first ten valid molecules. Pipeline logs go to stderr and optionally to the file given by `--log-file`. Set `--log-level DEBUG|INFO|WARNING|ERROR` to select verbosity.

`--workers` controls descriptor and fingerprint calculation. The default is one process. Larger values use separate worker processes and retain input row order. For small inputs, starting processes can cost more time than it saves. Butina uses all pairwise distances and still requires quadratic memory.

## Sampling with REINVENT4

Install REINVENT4 in its own environment and supply a compatible small-molecule prior. Copy `.env.example` to `.env` and set `REINVENT_EXECUTABLE` and `REINVENT_MODEL_FILE` to absolute paths. CSV mode requires only the project dependencies.

```bash
uv run --env-file .env python main.py --output output_reinvent --workers 2 reinvent --num-smiles 30
```

The external program samples on CPU. The pipeline reads the generated `SMILES` column, assigns IDs starting at `REINV_0`, and uses the same analysis as CSV input. The requested sample size is passed to REINVENT. The number of returned rows can differ, for example after duplicate removal.

## Results and checks

Use a separate output directory for each dataset. The modular CLI writes `molecules_processed.csv` for valid molecules and `molecules_invalid.csv` when invalid records occur. The original CLI keeps its historical invalid filename, `molecules_invalid`, configurable with `-I`. With at least two valid molecules, open `molecules.html` in a browser and keep `molecules.js` alongside it.

```bash
uv run python -m unittest discover -s tests -v
```

The automated REINVENT test checks the subprocess configuration and CSV conversion using a stand-in. The sampling command above exercises an installed model.

## Contact information

- Author: Xenia Sukhanova
- Email: sukhanovaxenia@gmail.com
