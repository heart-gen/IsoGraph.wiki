# Interpreting Outputs

IsoGraph produces several output tables. The exact set depends on whether you used the
CLI `fit` path or the benchmark runner.

## Core Fit Outputs

### `modules.parquet`

Maps genes to inferred modules.

### `edges.parquet`

Lists inferred gene-gene edges and their weights.

### `traits.parquet`

Records module-level trait associations for traits present in the sample table.

### `feature_scores.parquet`

Stores the gene-level switch-coordinate representation used by downstream model steps.

## Benchmark Outputs

The benchmark runner also writes:

- benchmark summary JSON
- runtime and memory JSON
- calibration JSON for latent, graph, and VAE backends
- stability-selection JSON when enabled for real-data fixtures
- per-fixture logs and snapshot-like artifact directories

## What to Check First

- Are there non-empty modules?
- Does the edge table look sparse enough to be interpretable?
- Did the trait table populate only for traits that exist in your sample table?
- For latent, graph, or VAE runs, do the calibration fields look reasonable for your dataset size?
