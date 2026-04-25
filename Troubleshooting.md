# Troubleshooting

## `isograph: command not found`

Confirm the package is installed:

```bash
pip install isograph
```

## Bundle Load Fails

Run the pre-flight validator on your raw inputs **before** saving the bundle — it reports
all alignment problems at once:

```python
from isograph.io.artifacts import validate_bundle_inputs

validate_bundle_inputs(
    sample_table=sample_table,
    transcript_table=transcript_table,
    transcript_counts=transcript_counts,
    gene_table=gene_table,    # optional
    gene_counts=gene_counts,  # optional
)
```

If the bundle is already saved, load it and check dimensions manually:

```python
from pathlib import Path
from isograph.io.artifacts import load_dataset_bundle

bundle = load_dataset_bundle(Path("benchmarks/datasets/custom/my_cohort_v1"))
print("Samples:", len(bundle.sample_table))
print("Transcripts:", len(bundle.feature_tables["transcript"]))
print("Count matrix shape:", bundle.matrices["transcript_counts"].shape)
# rows should equal n_transcripts, columns should equal n_samples
```

Common causes:
- `manifest.json` missing from the bundle directory
- Matrix row count doesn't match feature-table row count
- Matrix column count doesn't match sample-table row count
- Transcript table missing `transcript_id` or `gene_id` column

## Choosing a Backend via CLI

`isograph fit` supports all backends with the `--backend` flag:

```bash
isograph fit --dataset-path my_cohort --backend vae
isograph fit --dataset-path my_cohort --backend gpu_latent -- gpu_latent.alpha_percentile=95.0
```

See [Running IsoGraph on Your Own Data](Running-IsoGraph-on-Your-Own-Data) for full examples
and Hydra override syntax.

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

FA-based partial correlations are structurally small at high p/n ratios because the
Woodbury precision matrix is low-rank (rank = k ≪ p). BIC selects few components at
scale, which limits module recovery.

For datasets up to ~800 genes, lower the fixed `alpha` (try `0.05`, `0.02`, `0.01`).

For datasets with > 2 000 genes, use `alpha_percentile` to set a data-adaptive threshold:

```python
from isograph.workflow.config import GpuLatentModelConfig

config = GpuLatentModelConfig(
    alpha_percentile=99.5,   # keep top 0.5% of gene pairs
    n_components_grid=[8, 10, 12, 15, 18, 20],
    max_iter=1000,
)
```

If recovery is still low above 2 000 genes, **switch to the VAE backend** — it is the
recommended default for large datasets and recovers modules reliably at 6 000–12 000 genes.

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
