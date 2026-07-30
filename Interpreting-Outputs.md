# Interpreting Outputs

IsoGraph produces the same core output tables regardless of which backend you use.
This page explains what each file contains and what to look for.

---

## Core Output Tables

### `modules.parquet` — Gene-to-Module Assignments

One row per gene assigned to a module. Genes not assigned to any module (singletons
below `min_module_size`) are absent.

```
gene_id   module_id
G0042     M000
G0087     M000
G0011     M001
G0055     M001
```

- **`module_id`** uses a zero-padded index sorted by descending module size (`M000` is
  the largest module).
- An empty table means the model found no connected components above `min_module_size`.
  If this happens, lower `alpha` (or use `alpha_percentile` for FA backends) and re-run.

### `edges.parquet` — Inferred Gene-Gene Edges

One row per inferred edge in the gene co-expression network.

```
source   target   weight
G0042    G0087    0.341
G0042    G0093    0.218
```

- **`weight`**: partial correlation (baseline, latent, graph) or Pearson correlation
  (VAE). Positive = co-expressed; negative = anti-correlated.
- The WGCNA backend returns an empty edge table in blockwise mode (> 5 000 genes).
- A very dense edge table (millions of edges) suggests `alpha` is too low.

### `traits.parquet` — Module-Trait Associations

One row per module × trait combination.

```
module_id   trait   effect     pvalue
M000        Dx      0.412      0.003
M000        Age     0.187      0.041
M001        Dx     -0.231      0.109
```

- **`Dx` effect**: mean eigengene difference (SCZD − Control). Positive = higher in SCZD.
- **`Age` / float trait effect**: Pearson r between module eigengene and the trait.
- **`pvalue`**: uncorrected. Apply Benjamini-Hochberg or similar correction in downstream
  analysis.
- Empty if none of the `trait_columns` exist in the sample table.

### `feature_scores.parquet` — Gene Switch Coordinates

The switch-coordinate matrix: one row per gene, one column per sample. On the `vae` backend
(the default) these are the **raw, pre-residualization** values; the `baseline`, `graph`,
`latent`, and `wgcna` backends persist the residualized matrix here instead.

```
gene_id   S001    S002    S003  ...
G0042     -1.24   0.87   -0.95
G0087     -1.19   0.82   -0.91
```

> **On `vae`, this is not the matrix the model embedded.** When `residualize_covariates` is
> set, the VAE and Leiden clustering operate on the *residualized* matrix, but
> `feature_scores` persists the raw values so that covariates enter inference exactly once —
> in your own downstream model. See [Residualization is a discovery-only
> knob](Residualization-and-Trait-Association#residualization-is-a-discovery-only-knob).

Useful for:
- computing module eigengenes manually
- visualizing switching patterns per sample
- fitting your own covariate-adjusted trait model on top of a module eigengene

To diagnose whether residualization removed the expected signal, use `residualization_qc`
(below) — not this table.

### Python-API-only diagnostics (not written by `isograph fit`)

`model.fit(...)` returns a `FitArtifacts` object whose tables the CLI saves to the parquet files
above. A few additional diagnostic attributes are populated on the object but are **not** written to
disk by `isograph fit` — access them from Python if you need them:

| Attribute | Contents |
|---|---|
| `node_diagnostics` | Per-gene (node) diagnostics from module detection. |
| `feature_reconstruction` | Single-source reconstruction-similarity data per feature. |
| `eigengene_table` | Modules × samples eigengene matrix (also used internally for trait tests). |
| `residualization_qc` | Per-feature before/after residualization QC. `vae` backend only; `None` when no covariate resolved. |

`residualization_qc` carries `var_before`, `var_after`, `var_retained_frac`,
`confound_r2_before`, and `confound_r2_after` per feature, plus whichever of `feature_id`,
`gene_id`, and `feature_type` the feature table provides. A working residualization drives
`confound_r2_after` toward zero; `var_retained_frac` is the collateral signal it cost. This
is the only observable check on real data, where module recovery cannot be measured —
see [Residualization and Trait
Association](Residualization-and-Trait-Association#checking-that-residualization-did-something-residualization_qc).

```python
artifacts = model.fit(...)
artifacts.node_diagnostics.head()      # available in-process, not as a file
```

For per-transcript drivers along a gene's switch axis, the helper
`gene_switch_loadings()` (`isograph.features.switch`) returns each transcript's loading on the
gene's switch coordinate — useful for explaining *which* isoforms drive a gene's switch signal.

---

## Calibration Fields

Backends that do probabilistic inference also write a `calibration.json` with
model-specific diagnostics.

### VAE (`vae`)

| Field | Meaning |
|---|---|
| `reconstruction_rmse` | Mean reconstruction error of the decoded switch matrix. Lower = better fit. |
| `vae_latent_dim` | Number of latent dimensions selected (if `latent_dim_grid` was used). |
| `vae_final_elbo` | Best (lowest) validation ELBO reached during training. |
| `vae_final_recon_loss` / `vae_final_kl_loss` | Reconstruction and KL components of the final loss. |
| `vae_best_epoch` / `vae_n_epochs_trained` | Epoch of the best checkpoint and total epochs trained. |
| `vae_early_stopped` / `converged` | Whether early stopping fired. |
| `vae_beta_used` | The `beta` value applied. |
| `vae_n_collapsed_dims` | Latent dimensions that collapsed to the prior. Nonzero = underfitting signal. |
| `vae_posterior_collapse` | `true` when any dimension collapsed (`vae_n_collapsed_dims > 0`). |
| `vae_per_dim_kl` / `vae_collapsed_dim_indices` / `vae_mean_kl` | Per-dimension KL diagnostics. |

In **multiplex** runs the VAE calibration additionally records the auto-selected edge thresholds and
partition choice: `selected_alpha_switch`, `alpha_switch_sweep`, `selected_alpha_abundance`, and
`leiden_selection` (when `alpha_switch_grid` / `alpha_abundance_grid` are used).

### Latent (`latent`)

| Field | Meaning |
|---|---|
| `mean_log_likelihood` | Average per-sample FA log-likelihood. Higher = better fit. |
| `reconstruction_rmse` | Mean reconstruction error. |
| `mean_noise_variance` | Average diagonal noise variance Ψ across genes. |
| `n_components_used` | Component count selected by CV or fixed. |
| `converged` | Whether EM converged within `max_iter`. |

---

## Benchmark Runner Outputs

When using `isograph benchmark`, additional files are written under
`artifacts/reports/<stage_name>-`:

| File | Contents |
|---|---|
| `benchmark.json` | Per-fixture: n_modules, n_edges, recovery (if ground truth exists), runtime |
| `runtime-memory.json` | Per-fixture: runtime in seconds, peak memory in bytes |
| `calibration.json` | Aggregated calibration fields across fixtures (latent/VAE) |
| `<fixture>-stability.json` | Stability selection results (when `run_stability_selection: true`) |

---

## What to Check First

1. **`modules.parquet` is non-empty** — if empty, lower `alpha` or switch to
   `alpha_percentile`. See [Tuning and Stability Selection](Tuning-and-Stability-Selection).
2. **`traits.parquet` populated for your traits** — if empty, confirm the column names in
   your sample table match `trait_columns` exactly (case-sensitive).
3. **`edges.parquet` density is reasonable** — a few hundred to a few thousand edges is
   typical for 200–800 genes; millions of edges suggests `alpha` is too low.
4. **Calibration `reconstruction_rmse` is small** — for a 400-gene dataset, RMSE < 0.05
   on switch coordinates (range ≈ ±2) is typical. Much higher suggests the model
   underfits; much lower on training data may indicate overfitting.
5. **`vae_n_collapsed_dims` = 0 for the VAE** — any collapsed dimensions mean the model
   could not extract that many independent signals. Consider reducing `latent_dim`.

---

## Module Explanation Outputs

After fitting, use `isograph explain-module` to produce per-module driver tables and
optional plots. See [Explaining Modules](Explaining-Modules) for the full walkthrough.

**Per-module outputs** in `{output_dir}/{module_id}/`:

| File | Contents |
|---|---|
| `gene_driver_table.parquet` | Gene-level Pearson r with module eigengene, FDR-corrected p-values, sorted by \|r\| |
| `transcript_polarity_table.parquet` | Per-transcript r, FDR, `switch_strength` = max(r) − min(r) within gene |
| `high_vs_low_table.parquet` | Mean usage contrast: top vs. bottom module percentile samples |
| `vae_drivers.parquet` | High-confidence VAE decoder attribution (with `--vae-attribution`) |
| `ig_attributions.parquet` | Captum IG scores per transcript (with `--integrated-gradients`) |

**What to look for:**

- **`switch_strength` > 1.0** in `transcript_polarity_table` — genes where one transcript
  is strongly positively correlated and another is negatively correlated indicate true
  isoform switching rather than overall expression change.
- **`gene_driver_table.qvalue` < 0.05** — statistically supported driver genes.
- **`vae_drivers.parquet` non-empty** — high-confidence drivers confirmed by the decoder
  Jacobian; particularly useful when Pearson |r| rankings and VAE attribution agree.
