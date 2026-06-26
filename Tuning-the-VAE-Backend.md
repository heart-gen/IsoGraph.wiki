# Tuning the VAE Backend

The VAE backend is IsoGraph's recommended default for most datasets. This page explains
the key hyperparameters, how to size the architecture for your gene count, how to diagnose
problems, and how to iterate efficiently with `isograph fit`.

---

## Quick Reference

| Parameter | Default | Rule of thumb |
|---|---|---|
| `hidden_dim` | 128 | Scale with gene count — see table below |
| `n_hidden_layers` | 2 | 2 for ≤ 5 000 genes; 3 for > 5 000 |
| `latent_dim` | 8 | 8–32; use `latent_dim_grid` to search |
| `beta` | 0.5 | 0.1–1.0; lower = more reconstruction focus |
| `alpha` | 0.70 | Lower if modules are empty; raise if network is too dense |
| `n_epochs` | 500 | Increase to 800–1000 for large datasets |
| `patience` | 50 | Lower to 15 for quick exploration runs |
| `batch_size` | null (auto) | Set to 64 for n_genes > 2 000 |

---

## Architecture: `hidden_dim` and `n_hidden_layers`

The VAE encoder compresses the gene switch-coordinate vector from `n_genes` down to
`latent_dim`. The hidden layer sizes follow a shrink/expand pattern:

```
encoder: n_genes → hidden_dim → hidden_dim//2 → latent_dim
decoder: latent_dim → hidden_dim//2 → hidden_dim → n_genes
```

With `n_hidden_layers=3`, an additional `hidden_dim//4` layer is inserted.

### Choosing `hidden_dim` by Gene Count

The encoder input is `n_genes`-wide. A bottleneck that is too narrow relative to the input
loses signal before it reaches the latent space. `hidden_dim` should be sized on **both**
`n_genes` and `n_samples` — small sample counts need a wider bottleneck to avoid underfitting:

| Gene count | Sample count | Recommended `hidden_dim` | `n_hidden_layers` |
|---|---|---|---|
| ≤ 1 000 | ≥ 150 | 128 (default) | 2 |
| ≤ 1 000 | 75 – 150 | 192 (high-dispersion data) | 2 |
| ≤ 1 000 | < 75 | 256 (expect lower recovery; data-limited) | 2 |
| 1 000 – 5 000 | — | 256 – 512 | 2 (consider 3) |
| > 5 000 | — | 512 – 1 024 | 3 |

Do **not** size `hidden_dim` as a ratio of `latent_dim` (e.g. `latent_dim * 8`) — stress tests
show non-monotonic recovery across `hidden_dim` values, especially for high-dispersion or
small-`n` data. At `n_genes > 5 000`, `batch_size` is auto-set to `min(64, n_samples // 4)`
when left as `None`.

Example for a 6 000-gene dataset:

```python
from isograph.workflow.config import VaeModelConfig

config = VaeModelConfig(
    hidden_dim=512,
    n_hidden_layers=3,
    n_epochs=800,
    batch_size=64,       # important at large gene count — see below
)
```

---

## Latent Dimension: `latent_dim` and `latent_dim_grid`

`latent_dim` controls how many independent latent factors the VAE can learn. Too few
loses real signal; too many leads to collapse (factors that contribute nothing).

### Automatic Search with `latent_dim_grid`

Set `latent_dim_grid` to a list and leave `latent_dim` at its default. The model fits
once per candidate, picks the one with the lowest validation loss, and records the
winner in `calibration["vae_latent_dim"]`.

```python
config = VaeModelConfig(
    latent_dim_grid=[2, 4, 6, 8, 12],
)
```

The grid auto-selects the smallest *k* whose reconstruction-RMSE improvement falls below 0.01,
which is the recommended approach when you do not know the number of true modules.

### Starting Points

- Small datasets (< 200 samples, < 500 genes): `latent_dim=8` (default)
- Medium datasets: `latent_dim=12–16`
- Large datasets (1 000+ genes, 200+ samples): `latent_dim=24–32`

---

## KL Weight: `beta`

`beta` balances reconstruction quality against regularization of the latent space.

- **Higher beta (> 0.5)**: pushes the latent space closer to the prior. More
  regularized, less likely to overfit, but may lose biological signal.
- **Lower beta (< 0.5)**: prioritizes reconstruction fidelity. Better for datasets
  where signal is weak relative to noise.

For most real cohort data, `beta=0.5` (the value in `configs/fit.yaml`, which `isograph fit`
uses) is a good starting point. If `vae_n_collapsed_dims` is high, try reducing `beta` to
0.1–0.3.

> **Note on defaults.** The values in this page's Quick Reference are the ones `isograph fit`
> actually applies — they come from `configs/fit.yaml`. These now match the `VaeModelConfig`
> dataclass defaults, except that `configs/fit.yaml` sets `beta=0.5` (the bare dataclass default is
> `beta=1.0`) and adds `Dx` to `trait_columns`. If you instantiate `VaeModelConfig()` directly in
> Python, pass `beta=0.5` to reproduce the CLI default.

---

## Edge Threshold: `alpha`

After the VAE reconstructs the switch-coordinate matrix, IsoGraph computes pairwise
Pearson correlations on the latent representations and thresholds them at `alpha` to
build the gene co-expression graph.

- **Too high**: empty or near-empty `modules.parquet`. Lower `alpha`.
- **Too low**: extremely dense graph, all genes in one module. Raise `alpha`.

Typical starting values:

| Dataset size | Starting `alpha` |
|---|---|
| ≤ 200 genes | 0.8 – 0.9 |
| 200 – 800 genes | 0.70 – 0.8 (default 0.70) |
| > 800 genes | 0.5 – 0.7 |

---

## Training: `n_epochs`, `patience`, `batch_size`

### `n_epochs` and `patience`

`patience` controls early stopping: if validation loss does not improve for `patience`
consecutive epochs, training halts. With `n_epochs=500` and `patience=50`, training
stops as soon as it plateaus — so `n_epochs` is a ceiling, not a target.

For quick exploratory runs:

```python
config = VaeModelConfig(n_epochs=200, patience=15)
```

For final real-data runs:

```python
config = VaeModelConfig(n_epochs=1000, patience=50)
```

### `batch_size`

When `batch_size=None` (default), IsoGraph uses the full dataset as one batch. This
works well for small and medium datasets (< 2 000 genes) but becomes very slow or
memory-intensive at scale.

For large datasets (> 2 000 genes), set `batch_size=64`:

```python
config = VaeModelConfig(hidden_dim=512, batch_size=64, n_epochs=800)
```

---

## Opt-in Stabilizers and Reliability Controls

These parameters are **off by default** (they are not set in `configs/fit.yaml`, so they take
their dataclass defaults) and exist to stabilize training or module detection on harder cohorts.
Turn them on only when you hit the symptom each addresses.

### Training stability: `grad_clip_norm`

`grad_clip_norm` clips the global gradient norm before each optimizer step. It tames the early
exploding-gradient steps that can drive the ELBO to `~1e8`/`nan` on some datasets (e.g. GTEx at
`lr=1e-3`), letting a single learning rate serve heterogeneous cohorts. `None` (default) disables
clipping and preserves existing run hashes.

A **divergence guard** is always active regardless of this setting: if the validation loss becomes
non-finite, training restores the best checkpoint and stops. It only fires on the pathological
path, so it never changes a healthy run.

```python
config = VaeModelConfig(grad_clip_norm=1.0)   # enable if ELBO diverges
```

### Switch-reliability weighting: `switch_reliability_weighting`

When enabled, each gene's switch coordinate is scored for how trustworthy it is, and switch–switch
edges are down-weighted by `sqrt(r_a * r_b)` so unreliable genes drop their switch edges and fall
back to the abundance channel. Pick the scoring source with `switch_reliability_source`:

- `"degradation"` (default source) — scores how much of a gene's CLR composition variance aligns
  with `degradation_covariate` (a sample-level RNA-integrity metric such as `RIN`, TIN, or 3′/5′
  bias). **Requires** setting `degradation_covariate`.
- `"estimability"` — covariate-free; scores minor-isoform usage support, targeting split-half
  instability from genes whose switch coordinate is essentially sampling noise. A gene reaching
  `switch_estimability_min_minor_usage` (default `0.1`) non-dominant usage scores reliability `1`.

Tuning knobs: `switch_reliability_floor` (default `0.0`) and `switch_reliability_power`
(default `1.0`) shape the weight curve.

```python
# Covariate-free option — good first choice for split-half instability:
config = VaeModelConfig(
    switch_reliability_weighting=True,
    switch_reliability_source="estimability",
)

# Degradation-aware option (needs an integrity covariate in the sample table):
config = VaeModelConfig(
    switch_reliability_weighting=True,
    switch_reliability_source="degradation",
    degradation_covariate="RIN",
)
```

### Background-module rejection: `grey_min_intra_degree`

Analogous to WGCNA's grey module. After community detection, genes whose intra-module degree is
below this `k` are iteratively dropped (a per-module k-core filter) and left **unassigned** rather
than diluting modules with weakly-connected background genes. `0` (default) keeps the original
assign-every-gene behavior.

```python
config = VaeModelConfig(grey_min_intra_degree=2)
```

### Multiplex switch-threshold calibration: `alpha_switch_grid`

In multiplex mode, set `alpha_switch_grid` to a list of candidate thresholds and IsoGraph selects
the switch-channel `alpha_switch` that avoids switch–switch giant components. Leave it `None` to use
a fixed `alpha_switch`. See [Multiplex Abundance Workflows](Multiplex-Abundance-Workflows) for the
abundance-channel counterpart (`alpha_abundance_grid`).

```python
config = VaeModelConfig(
    alpha_switch_grid=[0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90],
)
```

---

## Diagnosing Problems

### Empty `modules.parquet`

1. Check `calibration["reconstruction_rmse"]`. If it is large (> 0.5 on switch
   coordinates that range ≈ ±2), the VAE is not fitting well — increase `n_epochs`
   or `hidden_dim`.
2. If RMSE is small but modules are still empty, `alpha` is too high. Lower it by 0.1
   increments.

### `vae_n_collapsed_dims` > 0

Some latent dimensions collapsed to the prior — the model could not extract that many
independent signals. Fix options, in order:

1. Reduce `latent_dim` (e.g. from 8 to 4), or let `latent_dim_grid` auto-select it.
2. Reduce `beta` (e.g. from 0.5 to 0.2).
3. Increase `n_epochs` to give the model more time to escape collapse.

### Modules Are All the Same Size or All Singletons

Same root cause as the baseline: `alpha` is miscalibrated. See the
[Troubleshooting](Troubleshooting) page.

---

## Iterating with `isograph fit`

`isograph fit` defaults to the VAE backend. Pass config overrides after `--`:

```bash
# VAE with defaults (no --backend needed)
isograph fit --dataset-path benchmarks/datasets/custom/my_cohort_v1

# Override alpha and hidden_dim
isograph fit \
  --dataset-path benchmarks/datasets/custom/my_cohort_v1 \
  -- vae.alpha=0.6 vae.hidden_dim=256 vae.n_epochs=400

# Write to a named directory for easy comparison
isograph fit \
  --dataset-path benchmarks/datasets/custom/my_cohort_v1 \
  --output-dir artifacts/fits/vae_alpha06 \
  -- vae.alpha=0.6

# Explicitly select a different backend
isograph fit \
  --dataset-path benchmarks/datasets/custom/my_cohort_v1 \
  --backend baseline
```

The `--` separator passes everything after it as Hydra overrides, so you can tune any
field from `VaeModelConfig` without editing a file.

Outputs written to `--output-dir`:

```
vae_alpha06/
├── modules.parquet
├── edges.parquet
├── traits.parquet
├── feature_scores.parquet
├── calibration.json      ← reconstruction_rmse, vae_n_collapsed_dims, vae_latent_dim
└── fit_config.json
```

---

## Full Tuning Workflow

1. **Start with the default**:
   ```bash
   isograph fit --dataset-path my_cohort
   ```
   Check `modules.parquet` row count and `calibration.json`.

2. **Scale `hidden_dim` to gene count** if your dataset has > 1 000 genes.

3. **Search `latent_dim`** using `latent_dim_grid` if `vae_n_collapsed_dims > 0`.

4. **Tune `alpha`** using the density of `edges.parquet` as a guide (a few hundred
   to a few thousand edges is typical for 200–800 genes).

5. **Increase `n_epochs`** to 800–1000 (raising `patience` above the default 50 if needed)
   for the final run once other parameters are locked.

6. **Run stability selection** on real data (no ground truth) to validate that
   the chosen `alpha` produces stable edges across subsamples — see
   [Tuning and Stability Selection](Tuning-and-Stability-Selection).
