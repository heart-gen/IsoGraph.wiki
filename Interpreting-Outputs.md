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

- **`weight`**: partial correlation (baseline, latent, graph, GPU-latent) or Pearson
  correlation (VAE). Positive = co-expressed; negative = anti-correlated.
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

The residualized switch-coordinate matrix: one row per gene, one column per sample.
This is the representation used internally by the network model.

```
gene_id   S001    S002    S003  ...
G0042     -1.24   0.87   -0.95
G0087     -1.19   0.82   -0.91
```

Useful for:
- computing module eigengenes manually
- visualizing switching patterns per sample
- diagnosing whether residualization removed the expected signal

---

## Calibration Fields

Backends that do probabilistic inference also write a `calibration.json` with
model-specific diagnostics.

### VAE (`vae`)

| Field | Meaning |
|---|---|
| `reconstruction_rmse` | Mean reconstruction error of the decoded switch matrix. Lower = better fit. |
| `vae_latent_dim` | Number of latent dimensions selected (if `latent_dim_grid` was used). |
| `val_loss_final` | Final validation loss. |
| `n_collapsed_dims` | Latent dimensions that collapsed to the prior. Nonzero = underfitting signal. |

### Latent (`latent`)

| Field | Meaning |
|---|---|
| `mean_log_likelihood` | Average per-sample FA log-likelihood. Higher = better fit. |
| `reconstruction_rmse` | Mean reconstruction error. |
| `mean_noise_variance` | Average diagonal noise variance Ψ across genes. |
| `n_components_used` | Component count selected by CV or fixed. |
| `converged` | Whether EM converged within `max_iter`. |

### GPU Latent (`gpu_latent`)

| Field | Meaning |
|---|---|
| `mean_log_likelihood` | Average per-sample FA log-likelihood. |
| `reconstruction_rmse` | Mean reconstruction error. |
| `mean_noise_variance` | Average diagonal noise variance across genes. |
| `gpu_latent_per_gene_noise_var` | Per-gene noise variance vector (length = n_genes). High = unreliable switch signal for that gene. |
| `n_components_used` | Component count selected by BIC or fixed. |
| `alpha_threshold` | Computed edge threshold when `alpha_percentile` was used. |

---

## Benchmark Runner Outputs

When using `isograph benchmark`, additional files are written under
`artifacts/reports/<stage_name>-`:

| File | Contents |
|---|---|
| `benchmark.json` | Per-fixture: n_modules, n_edges, recovery (if ground truth exists), runtime |
| `runtime-memory.json` | Per-fixture: runtime in seconds, peak memory in bytes |
| `calibration.json` | Aggregated calibration fields across fixtures (latent/VAE/GPU-latent) |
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
5. **`n_collapsed_dims` = 0 for the VAE** — any collapsed dimensions mean the model
   could not extract that many independent signals. Consider reducing `latent_dim`.
