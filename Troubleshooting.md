# Troubleshooting

## `isograph: command not found`

Activate the conda environment and confirm the package is installed:

```bash
conda activate isograph
python -m pip install -e .
```

## Bundle Load Fails

The most common causes are dimension mismatches. Check:

- `manifest.json` exists in the bundle directory
- Transcript feature-table row count matches transcript-count matrix row count
- Gene feature-table row count matches gene-count matrix row count
- Sample-table row count matches every matrix column count
- Transcript table contains both `transcript_id` and `gene_id` columns

Quick diagnostic:

```python
from pathlib import Path
from isograph.io.artifacts import load_dataset_bundle

bundle = load_dataset_bundle(Path("benchmarks/datasets/custom/my_cohort_v1"))
print("Samples:", len(bundle.sample_table))
print("Transcripts:", len(bundle.feature_tables["transcript"]))
print("Count matrix shape:", bundle.matrices["transcript_counts"].shape)
# rows should equal n_transcripts, columns should equal n_samples
```

## `fit` Works but Other Backends Do Not via CLI

`isograph fit` only runs the baseline backend. For latent, graph, VAE, WGCNA, or
GPU-latent backends on custom data, use the Python API directly — see
[Running IsoGraph on Your Own Data](Running-IsoGraph-on-Your-Own-Data).

## VAE or GPU-Latent Import Error

Both backends require PyTorch. Install it separately before use:

```bash
pip install torch
```

## WGCNA Error

The WGCNA backend calls `Rscript` via subprocess — no Python R bridge is needed, but
R must be installed locally with the `WGCNA` package and `Rscript` on `PATH`.

Confirm R is available:

```bash
Rscript --version
```

Install WGCNA from within R if needed:

```r
install.packages("WGCNA")
```

## GPU-Latent Finds No Modules (recovery = 0, empty module table)

FA-based partial correlations are structurally small, especially at high p/n ratios
(many genes, few samples). Use `alpha_percentile` instead of a fixed `alpha`:

```python
from isograph.workflow.config import GpuLatentModelConfig

config = GpuLatentModelConfig(
    alpha_percentile=95.0,   # threshold = 95th percentile of |partial_corr|
)
```

Or lower the fixed `alpha` (try `0.02`, `0.01`, `0.005` in sequence).

## Trait Table is Empty

Column names in `trait_columns` must exactly match the column names in your sample table
(case-sensitive). Check:

```python
print(bundle.sample_table.columns.tolist())
```

Then update `trait_columns` to match exactly:

```python
config = VaeModelConfig(trait_columns=["diagnosis", "age_at_death"])
```

## No Residualization Happening

If none of the columns in `residualize_covariates` are present in the sample table,
residualization is silently skipped. Verify your sample table has the expected columns:

```python
print(bundle.sample_table.columns.tolist())
```

## `freeze-real` Fails

The bundled `freeze-real` path expects the repository's BrainSeq-style local input files.
It is not a generic importer for arbitrary cohort layouts.

## Stability Selection Is Slow

Reduce `n_iterations` while debugging, then increase it for the final real-data run.

## Modules Are All Very Large or Very Small

- All large: `alpha` is too low (too many edges → everything connects). Raise `alpha`.
- All small: `alpha` is too high (too few edges → nothing clusters). Lower `alpha` or
  use `alpha_percentile`.
- All singleton (no modules): same as above. Also check that `min_module_size` is not
  set higher than your expected module sizes.
