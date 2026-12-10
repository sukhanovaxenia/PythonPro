# PythonPro2026

## Description

This RDKit pipeline reads molecular SMILES from a CSV file, retrieves them by PubChem CID, or samples them with REINVENT4. It calculates MW, LogP, TPSA, HBD, HBA, rotatable bonds, ring count and QED, and reports whether all four configured Lipinski thresholds pass. The pipeline clusters Morgan fingerprints (radius 2, 4096 bits) with Butina using Tanimoto distances and displays the clusters in an interactive TMAP/Faerun graph.

## Structure

| Module | Responsibility |
| --- | --- |
| `main.py` | Select the CSV, PubChem or REINVENT source and configure logging |
| `reference_pipeline.py` | Compatibility wrapper for the original CSV flags; delegates to `main.py` |
| `pipeline/sources/` | Read CSV, fetch PubChem records, or convert REINVENT4 output into rows |
| `pipeline/molecules.py`, `pipeline/properties_calculation.py` | Calculate descriptors and separate valid and invalid rows |
| `pipeline/clustering.py`, `pipeline/plotting.py` | Butina clusters and interactive TMAP/Faerun graph |
| `pipeline/reporting.py`, `pipeline/graph_generator.py` | Console and CSV output, pipeline orchestration |
| `tests/unit/` | Molecule descriptors and fingerprints, Ro5 boundaries, console statistics, processing and sources |
| `tests/e2e/` | CLI runs through report and graph generation |

## Running the pipeline

Use Python 3.12 or later and install the locked dependencies with `uv sync --locked`.

```bash
# Original CSV interface (-i, -o, -I, -d, -D)
uv run python reference_pipeline.py -d data -i molecules.csv -D output_check

# Modular CLI: global arguments go before the source name
uv run python main.py --output output_csv --workers 2 --log-file output_csv/run.log csv data/molecules.csv
```

Both entry points and both benchmark commands accept `--log-file` and `--log-level`. INFO records the source, effective worker count, report paths, graph stages and elapsed time. DEBUG adds individual rejected IDs, PubChem attempts and error tracebacks. Messages go to stderr and, if requested, the log file. Molecule statistics use the INFO logger. Benchmark measurements go to stdout. The available log levels are DEBUG, INFO, WARNING, ERROR and CRITICAL.

```bash
uv run python reference_pipeline.py -D output_check --log-file output_check/run.log
uv run python main.py --output output_pubchem --log-file output_pubchem/run.log --log-level DEBUG pubchem 2244 2519
uv run python -m benchmarks.matrix --runs 1 --copies 1 --workers 1 2 --log-file output_benchmark/run.log
```

`--workers` controls descriptor and fingerprint calculation. The default is one process. Explicit counts use up to the requested number of processes and retain input row order. The optional `--workers auto` uses one process below 11,200 input rows and up to four at or above that size, limited by detected CPU availability. On machines with tighter memory or CPU quotas, use an explicit count. For small inputs, starting processes can cost more time than it saves. Butina uses all pairwise distances and still requires quadratic memory.

A CSV requires a header with `mol_id` and `smiles`. Rows with a different number of values than the header are reported together with their line numbers. Empty fields in otherwise well-formed rows are handled by molecule validation.

## Measuring descriptor processing

Run these commands from the repository root on macOS or Linux. The per-process profiler requires the Unix `resource` module, which is unavailable on Windows. This benchmark calls the same `calculate_properties()` as the CLI. Each run prints one line per compute PID (parent and every pool worker). It uses the Python standard library.

```bash
# With the original 28 rows, compare direct execution with a two-worker pool
uv run python -m benchmarks.processing --copies 1 --workers 1
uv run python -m benchmarks.processing --copies 1 --workers 2

# Full matrix for the table below: 3 repeats × 4 input sizes × 3 worker counts
uv run python -m benchmarks.matrix

# Quick comparison: 2 sizes × 2 worker counts, one run each
uv run python -m benchmarks.matrix --runs 1 --copies 1 400 --workers 1 4 --output output_quick
```

Invoke `uv` once for the matrix. The runner uses that environment’s Python executable for each measurement. Each configuration runs sequentially in a fresh interpreter and writes a per-PID report to `output_benchmark/run-<run>-<copies>-<workers>.txt` by default. Choose fewer input sizes or worker counts for exploratory comparisons. Use repeated runs for the reported medians.

Measured on macOS 26.4.1 (arm64, 18 logical CPUs reported), Python 3.12.16 and RDKit 2026.09.1. Each cell is the median wall time in seconds from three fresh interpreter runs. Timing starts after imports and CSV loading and includes pool startup, transfer of results and shutdown. It excludes clustering and plotting. Each larger input repeats the same 28 rows in memory; every copy triggers fresh descriptor calculations. The row dictionaries are reused, so memory for a real CSV of distinct rows can be higher.

| Input rows | 1 process (s) | 2 workers (s) | 4 workers (s) |
| ---: | ---: | ---: | ---: |
| 28 | 0.019 | 1.056 | 1.356 |
| 560 | 0.341 | 1.219 | 1.446 |
| 2,800 | 1.758 | 1.932 | 1.813 |
| 11,200 | 6.896 | 4.588 | 3.184 |

The optional automatic mode uses the smallest **tested** size with a clear four-worker advantage as a conservative starting point. The crossover depends on SMILES complexity, hardware and start method. To check a new dataset, pass `--csv path/to/input.csv --copies 1` and compare explicit worker counts. Use the descriptor benchmark for large inputs because full-pipeline Butina clustering has quadratic memory demand.

### Reading per-process results

One observed run with 11,200 rows and four workers:

```text
role       pid    ppid   user_s    sys_s peak_RSS_MiB
worker   58583   58578    1.905    1.214        56.1
worker   58581   58578    1.918    1.215        56.2
worker   58580   58578    1.933    1.214        56.1
worker   58582   58578    1.928    1.216        56.0
parent   58578   57469    0.246    0.490        67.2
rows=11200 workers=4 valid=11200 invalid=0 wall_s=3.1844
```

`user_s` and `sys_s` are cumulative CPU seconds per PID, including interpreter startup and imports. `peak_RSS_MiB` is the maximum resident memory for that PID. Workers can share pages and reach their peaks at different times, so adding peaks does not give the simultaneous physical-memory peak. The multiprocessing resource tracker does bookkeeping and is outside this benchmark report.

To sample the **full pipeline** while it is running on macOS, use the project interpreter directly so `$!` identifies the Python parent. This shows CPU percentage and current RSS in KiB for the parent and its direct children, including the resource tracker. Short-lived workers may finish between samples.

```bash
uv sync --locked
.venv/bin/python main.py --output output_profile --workers 2 csv data/molecules.csv &
pipeline_pid=$!
while kill -0 "$pipeline_pid" 2>/dev/null; do
  ps -axo pid=,ppid=,%cpu=,rss=,comm= | awk -v parent="$pipeline_pid" '$1 == parent || $2 == parent'
  sleep 0.5
done
wait "$pipeline_pid"
```

## Retrieving molecules from PubChem

Pass one or more numeric compound IDs in the order you want them processed.

```bash
uv run python main.py --output output_pubchem --log-file output_pubchem/run.log pubchem 2244 2519
```

Set `PUBCHEM_BASE_URL` to use a mirror or a local test server. The URL must end at the compound CID endpoint, before the CID itself. The source reuses a requests session across CIDs and checks the HTTP status before decoding JSON. It requests the full SMILES property. The returned CID becomes `mol_id`. Duplicate IDs are fetched once per run. Requests are serial, with a minimum 0.3-second pause between attempts and a 10-second network timeout. For timeouts, connection errors and HTTP 408, 429, 500, 502, 503 or 504, it makes at most three attempts per CID. Retries use increasing delays and honor a longer `Retry-After` value. The rate limiter is local to one run. If several jobs share an IP, coordinate their request rate. [PubChem usage policy](https://pubchem.ncbi.nlm.nih.gov/docs/programmatic-access)

The log identifies malformed or missing CIDs and failed requests. The invalid-molecule CSV contains retrieved records with empty or unparseable SMILES. Console molecule counts refer to retrieved records. If no records are retrieved, the command exits with an error. For larger datasets, save the processed CID/SMILES columns for reuse with the CSV source.

## Sampling with REINVENT4

Install REINVENT4 in its own environment and supply a compatible small-molecule prior. Copy `.env.example` to `.env` and set `REINVENT_EXECUTABLE` and `REINVENT_MODEL_FILE` to the executable and model paths. Relative paths are resolved from the launch directory. A bare executable name is looked up on PATH. CSV mode requires only the project dependencies.

```bash
uv run --env-file .env python main.py --output output_reinvent --workers 2 reinvent --num-smiles 30
```

The external program samples on CPU. The pipeline reads the generated `SMILES` column, assigns IDs starting at `REINV_0`, and uses the same analysis as CSV input. The requested sample size is passed to REINVENT. The number of returned rows can differ, for example after duplicate removal.

## Results and checks

Each successful run updates the reports in its output directory and removes previous reports or graph files that no longer apply. Use separate directories to retain results from different datasets. The modular CLI writes `molecules_processed.csv` for valid molecules and `molecules_invalid.csv` when invalid records occur. The original CLI keeps its historical invalid filename, `molecules_invalid`, configurable with `-I`. With at least two valid molecules, open `molecules.html` in a browser and keep `molecules.js` alongside it.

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
