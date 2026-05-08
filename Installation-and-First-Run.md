# Installation and First Run

This walkthrough gets a fresh checkout to the first successful benchmark run.

## Prerequisites

- Python `3.11`–`3.14` installed
- **Optional**: PyTorch (required for the VAE backend — `pip install torch`; also enables
  VAE decoder attribution and Captum Integrated Gradients in `explain-module`)
- **Optional**: R ≥ 4.0 with the `WGCNA` package (required for the WGCNA backend)

## Step 1: Install IsoGraph

```bash
pip install isograph
```

## Step 2: Confirm the CLI is Available

```bash
isograph --help
```

Expected result: the CLI prints the available subcommands `benchmark`, `freeze-real`,
`fit`, `compare`, and `export`.

## Step 3: Run a Small Benchmark

The default backend is `vae`. If PyTorch is installed:

```bash
isograph benchmark -- \
  fixture_filter=toy_v1 \
  stage_name=wiki_first_run
```

If PyTorch is **not** installed, use the baseline backend instead:

```bash
isograph benchmark -- \
  backend=baseline \
  fixture_filter=toy_v1 \
  stage_name=wiki_first_run
```

## Step 4: Check the Outputs

You should see:

- `artifacts/benchmarks/wiki_first_run/toy_v1/` — per-fixture artifacts
- `artifacts/reports/wiki_first_run-benchmark.json` — recovery and module counts
- `artifacts/reports/wiki_first_run-runtime-memory.json` — runtime and peak memory

## Optional: Verify the WGCNA Backend

If R and the WGCNA package are installed, confirm IsoGraph can call `Rscript`:

```bash
Rscript --version
isograph benchmark -- \
  backend=wgcna \
  fixture_filter=toy_v1 \
  stage_name=wiki_wgcna_check
```

## If This Fails

- If `isograph` is not found: confirm the package is installed (`pip install isograph`).
- If imports fail: reinstall with `pip install --force-reinstall isograph`.
- If the VAE backend raises `ImportError`: install PyTorch (`pip install torch`).
- If the WGCNA backend raises an error: confirm `Rscript --version` works and that the
  `WGCNA` R package is installed.

## Optional: Stage 9 Multiplex Smoke

After the first-run toy benchmark works, you can verify the calibrated multiplex VAE config:

```bash
isograph benchmark --config-name stage9_multiplex_vae -- fixture_filter=medium_multiplex_v1
```

This writes compact JSON reports under `artifacts/reports/`; generated dataset bundles and per-fixture benchmark directories are reproducible and ignored by git.
