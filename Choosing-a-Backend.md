# Choosing a Backend

IsoGraph ships five backends. The right choice depends on dataset size, whether you need
probabilistic denoising, graph-aware regularization, a neural model, or a standard
community comparison.

## Baseline

Choose the baseline backend when you want:

- the simplest starting point
- the current CLI path for custom data (`isograph fit`)
- a deterministic regression target

## Latent

Choose the latent backend when you want:

- sklearn Factor Analysis denoising before network inference
- calibration metrics: reconstruction RMSE, held-out log-likelihood, mean noise variance
- cross-validated or fixed component count selection
- stability selection for real-data alpha tuning

Note: partial-correlation thresholds for FA-based backends are structurally small
(~0.01–0.05). Use `fixture_latent_overrides` to set per-fixture `alpha` values.

> **Memory warning:** The latent backend constructs a full p×p covariance matrix. For
> datasets with >> features (> ~1 000 genes), memory requirements become prohibitive.
> Switch to the VAE backend for large feature spaces.

## Graph

Choose the graph backend when you want:

- graph-Laplacian smoothing before latent inference
- graph-specific diagnostics and prior-edge weighting
- a graph-aware extension of the latent workflow

## VAE (recommended default)

Choose the VAE backend for most production use cases:

- best module recovery on realistic bulk RNA-seq data
- scales to 6 000–12 000 genes (25:1–50:1 genes-to-samples ratios)
- nonlinear latent representation with early stopping and collapse diagnostics
- optional checkpoint saving and latent-dimension grid search

Requires PyTorch. This is the default backend (`backend: vae` in all configs).

## WGCNA

Choose the WGCNA backend when you want a direct comparison with the standard
weighted gene co-expression network analysis workflow:

- signed or unsigned WGCNA networks via R's `blockwiseModules`
- automatic blockwise mode for datasets above 5 000 genes (avoids O(n²) TOM)
- side-by-side recovery and runtime comparison against IsoGraph backends

Requires R with the `WGCNA` package installed and `Rscript` on `PATH`. The backend
calls R via subprocess — no Python R bridge required.

## Practical Recommendation

For a new custom dataset:

1. **Start with the VAE** — it is the default and gives the best recovery across fixture
   types and gene counts, including large feature spaces (> 1 000 genes).
2. Use **latent** if PyTorch is unavailable and your dataset has ≤ ~1 000 genes.
3. Use **WGCNA** only for benchmark comparison — it requires R and is slower at scale.
4. Use **baseline** or **graph** only when you have a specific reason to avoid FA denoising.
