# Choosing a Backend

IsoGraph ships five backends. The right choice depends on dataset size, whether you need
probabilistic denoising, graph-aware regularization, a neural model, or a standard
community comparison.

## Baseline

Choose the baseline backend when you want:

- the simplest starting point
- the current CLI path for custom data (`isograph fit`)
- a deterministic regression target

Graph edges are inferred from switch-channel partial correlations only by default.
Abundance channels appear in `feature_scores` (trait associations, role classification)
but do not drive the network unless `allow_abundance_abundance=True` or
`alpha_abundance_grid` is set.

## Latent

Choose the latent backend when you want:

- sklearn Factor Analysis denoising before network inference
- calibration metrics: reconstruction RMSE, held-out log-likelihood, mean noise variance
- cross-validated or fixed component count selection
- stability selection for real-data alpha tuning

FA denoising operates on switch-only channels by default (same multiplex opt-in as
baseline). Note: partial-correlation thresholds for FA-based backends are structurally
small (~0.01–0.05). Use `fixture_latent_overrides` to set per-fixture `alpha` values.

> **Memory warning:** The latent backend constructs a full p×p covariance matrix. For
> datasets with >> features (> ~1 000 genes), memory requirements become prohibitive.
> Switch to the VAE backend for large feature spaces.

## Graph

Choose the graph backend when you want:

- graph-Laplacian smoothing before latent inference
- graph-specific diagnostics and prior-edge weighting
- a graph-aware extension of the latent workflow

Laplacian smoothing and FA both operate on switch-only channels by default (same
multiplex opt-in as latent).

## VAE (recommended default)

Choose the VAE backend for most production use cases:

- best module recovery on realistic bulk RNA-seq data
- scales to 6 000–12 000 genes (25:1–50:1 genes-to-samples ratios)
- calibrated multiplex discovery with separate switch and abundance thresholds
- nonlinear latent representation with early stopping and collapse diagnostics
- optional checkpoint saving and latent-dimension grid search

Requires PyTorch. This is the default backend (`backend: vae` in all configs).

## WGCNA

Choose the WGCNA backend when you want a direct comparison with the standard
weighted gene co-expression network analysis workflow:

- signed or unsigned WGCNA networks via R's `blockwiseModules`
- automatic blockwise mode for datasets above 5 000 genes (avoids O(n²) TOM)
- configurable subprocess timeout for long-running stress comparisons
- side-by-side recovery, runtime, and over-segmentation comparison against IsoGraph backends

Requires R with the `WGCNA` package installed and `Rscript` on `PATH`. The backend
calls R via subprocess — no Python R bridge required.

## Practical Recommendation

For a new custom dataset:

1. **Start with the VAE** — it is the default and gives the best recovery across fixture
   types and gene counts, including large feature spaces (> 1 000 genes).
2. Use **latent** if PyTorch is unavailable and your dataset has ≤ ~1 000 genes.
3. Use **WGCNA** only for benchmark comparison — it requires R and is slower at scale.
4. Use **baseline** or **graph** only when you have a specific reason to avoid FA denoising.

For multiplex stress tests, compare recovery with detected module count. On the 12k-gene `xxlarge_multiplex_v1` fixture, VAE detected the correct 16 modules with recovery `0.9266666666666667`, while WGCNA detected 1898 modules with recovery `0.9191666666666665`.
