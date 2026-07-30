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
```

See [Running IsoGraph on Your Own Data](Running-IsoGraph-on-Your-Own-Data) for full examples
and Hydra override syntax.

## VAE Import Error

The VAE backend requires PyTorch. Install it separately before use:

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

## Latent Backend Finds No Modules or Runs Out of Memory

The latent backend constructs a full p×p covariance matrix in memory. For datasets with
>> features (> ~1 000 genes), this becomes memory-prohibitive and module recovery
degrades. If this happens, **switch to the VAE backend** — it is the recommended default
and recovers modules reliably at 6 000–12 000 genes.

For smaller datasets (≤ ~1 000 genes) where the latent backend produces no modules,
lower the fixed `alpha` (try `0.05`, `0.02`, `0.01`).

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

IsoGraph warns when a covariate cannot be used, so check your warnings first:

```
RuntimeWarning: residualize_covariates not found in sample_table and ignored: ['RIN']
RuntimeWarning: residualize_covariates dropped as constant (no variance to regress out): ['batch']
```

Names are case-sensitive. Verify your sample table has the expected columns:

```python
print(bundle.sample_table.columns.tolist())
```

If no covariate resolves, the design reduces to an intercept and the switch coordinates pass
through unchanged. To confirm residualization actually took effect, check
`FitArtifacts.residualization_qc` — `confound_r2_after` should be near zero:

```python
artifacts = model.fit(bundle)
artifacts.residualization_qc["confound_r2_after"].max()
```

`residualization_qc` is `None` when no covariate resolved, and is only emitted by the `vae`
backend.

## `feature_scores` Doesn't Look Residualized

On the `vae` backend this is expected. Residualization is a **discovery-only** knob there:
the VAE and Leiden cluster on the residualized matrix, but `feature_scores` persists raw,
pre-residualization values so that covariates enter inference exactly once — in your own
downstream model. `traits.parquet` is derived from `feature_scores` and is therefore also
unadjusted.

On the `baseline`, `graph`, `latent`, and `wgcna` backends the opposite holds — those persist
the residualized matrix — so do **not** also adjust for the same covariates downstream. See
[Residualization is a discovery-only
knob](Residualization-and-Trait-Association#residualization-is-a-discovery-only-knob).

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

## VAE Training Diverges (ELBO → huge or `nan`)

On some cohorts (e.g. GTEx at `lr=1e-3`) the VAE can take early exploding-gradient steps that drive
the loss to `~1e8`/`nan`. Enable gradient clipping:

```python
config = VaeModelConfig(grad_clip_norm=1.0)
```

A divergence guard is always active (non-finite validation loss → restore best checkpoint and stop),
so a diverged run will halt rather than produce garbage, but clipping lets a single learning rate
train cleanly across heterogeneous cohorts. See
[Tuning the VAE Backend](Tuning-the-VAE-Backend#opt-in-stabilizers-and-reliability-controls).

## Modules Don't Reproduce Across Subsamples (low split-half stability)

If module membership shifts a lot between bootstrap resamples, weakly-estimable switch coordinates
or background genes are usually the cause. Two opt-in controls help:

```python
config = VaeModelConfig(
    switch_reliability_weighting=True,
    switch_reliability_source="estimability",  # covariate-free; down-weights noisy switch genes
    grey_min_intra_degree=2,                    # leave weakly-connected background genes unassigned
)
```

Do **not** use the deprecated `leiden_max_giant_frac` knob — it regresses split-half stability; the
giant-component cap is now automatic. See
[Tuning and Stability Selection](Tuning-and-Stability-Selection).

## Switch Channel Collapses Into One Giant Module (multiplex)

If switch–switch edges form a single giant component in multiplex mode, let IsoGraph calibrate the
switch threshold instead of fixing it:

```python
config = VaeModelConfig(
    alpha_switch_grid=[0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90],
)
```
