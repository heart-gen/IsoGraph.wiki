# Installation and First Run

This walkthrough gets a fresh checkout to the first successful benchmark run.

## Prerequisites

- `conda` installed and available in your shell
- a local checkout of the IsoGraph repository

## Step 1: Create the Environment

```bash
conda env create -f environment.yml
conda activate isograph
```

If `conda` is not initialized in the current shell, run:

```bash
eval "$(conda shell.bash hook)"
```

## Step 2: Confirm the CLI is Available

```bash
isograph --help
```

Expected result: the CLI prints the available subcommands `benchmark`, `freeze-real`,
`fit`, `compare`, and `export`.

## Step 3: Run a Small Benchmark

```bash
isograph benchmark -- \
  backend=baseline \
  fixture_filter=toy_v1 \
  stage_name=wiki_first_run
```

## Step 4: Check the Outputs

You should see:

- `artifacts/benchmarks/wiki_first_run/toy_v1/`
- `artifacts/reports/wiki_first_run-benchmark.json`
- `artifacts/reports/wiki_first_run-runtime-memory.json`

## If This Fails

- If `isograph` is not found, confirm the environment is activated.
- If imports fail, reinstall with `python -m pip install -e .`.
- If you changed Python environments, recreate the conda environment from `environment.yml`.
