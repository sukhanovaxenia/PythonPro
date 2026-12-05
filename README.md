# PythonPro2026

## Description

This RDKit pipeline reads molecular SMILES from a CSV file, retrieves them by PubChem CID, or samples them with REINVENT4. It calculates MW, LogP, TPSA, HBD, HBA, rotatable bonds, ring count and QED, and reports whether all four configured Lipinski thresholds pass. The pipeline clusters Morgan fingerprints (radius 2, 4096 bits) with Butina using Tanimoto distances and displays the clusters in an interactive TMAP/Faerun graph.

## Structure

| Module | Responsibility |
| --- | --- |
| `main.py` | Select the CSV, PubChem or REINVENT source and configure logging |
| `reference_pipeline.py` | Original CSV command and flags |
| `pipeline/sources/` | Read CSV, fetch PubChem records, or convert REINVENT4 output into rows |
| `pipeline/molecules.py`, `pipeline/processing.py` | Calculate descriptors and separate valid and invalid rows |
| `pipeline/clustering.py`, `pipeline/plotting.py` | Butina clusters and interactive TMAP/Faerun graph |
| `pipeline/reporting.py`, `pipeline/graph_generator.py` | Console and CSV output, pipeline orchestration |
| `tests/unit/` | Isolated tests for processing, sources, throttling and retries |
| `tests/e2e/` | CLI runs through report and graph generation |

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

## Retrieving molecules from PubChem

Pass one or more numeric compound IDs in the order you want them processed.

```bash
uv run python main.py --output output_pubchem --log-file output_pubchem/run.log pubchem 2244 2519
```

The source requests the full SMILES property. The returned CID becomes `mol_id`. Duplicate IDs are fetched once per run. Requests are serial, with a minimum 0.3-second pause between attempts and a 10-second network timeout. For timeouts, connection errors and HTTP 408, 429, 500, 502, 503 or 504, it makes at most three attempts per CID. Retries use increasing delays and honor a longer `Retry-After` value. The rate limiter is local to one run. If several jobs share an IP, coordinate their request rate. [PubChem usage policy](https://pubchem.ncbi.nlm.nih.gov/docs/programmatic-access)

The log identifies malformed or missing CIDs and failed requests. The invalid-molecule CSV contains retrieved records with empty or unparseable SMILES. Console molecule counts refer to retrieved records. If no records are retrieved, the command exits with an error. For larger datasets, save the processed CID/SMILES columns for reuse with the CSV source.

## Sampling with REINVENT4

Install REINVENT4 in its own environment and supply a compatible small-molecule prior. Copy `.env.example` to `.env` and set `REINVENT_EXECUTABLE` and `REINVENT_MODEL_FILE` to absolute paths. CSV mode requires only the project dependencies.

```bash
uv run --env-file .env python main.py --output output_reinvent --workers 2 reinvent --num-smiles 30
```

The external program samples on CPU. The pipeline reads the generated `SMILES` column, assigns IDs starting at `REINV_0`, and uses the same analysis as CSV input. The requested sample size is passed to REINVENT. The number of returned rows can differ, for example after duplicate removal.

## Results and checks

Use a separate output directory for each dataset. The modular CLI writes `molecules_processed.csv` for valid molecules and `molecules_invalid.csv` when invalid records occur. The original CLI keeps its historical invalid filename, `molecules_invalid`, configurable with `-I`. With at least two valid molecules, open `molecules.html` in a browser and keep `molecules.js` alongside it.

```bash
# Separate suites
uv run python -m unittest discover -s tests/unit -v
uv run python -m unittest discover -s tests/e2e -v

# Both suites
uv run python -m unittest discover -s tests -v
```

The PubChem end-to-end test starts a local HTTP server and checks CLI output for valid, invalid and missing records. Both suites run without contacting PubChem. The automated REINVENT test checks the subprocess configuration and CSV conversion using a stand-in. The sampling command above exercises an installed model.

## Contact information

- Author: Xenia Sukhanova
- Email: sukhanovaxenia@gmail.com
