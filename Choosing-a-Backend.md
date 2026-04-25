# Choosing a Backend

IsoGraph ships six backends. The right choice depends on dataset size, whether you need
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
(~0.01–0.05). Use `fixture_latent_overrides` to set per-fixture `alpha` values, or use
the GPU-latent backend's `alpha_percentile` option for fully automatic tuning.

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

## GPU Latent

Choose the GPU-latent backend when you want:

- Factor Analysis with the Woodbury identity (never forms the p×p covariance matrix)
- BIC-based component selection instead of 5-fold CV
- per-gene noise-variance diagnostics (`gpu_latent_per_gene_noise_var` in calibration)
- faster component selection than the CV-based latent backend

Use `alpha_percentile: 95.0` (keep top 5% of pairs) instead of a fixed `alpha` when
working at high p/n ratios where partial correlations are structurally small.

Requires PyTorch.

## Practical Recommendation

For a new custom dataset:

1. **Start with the VAE** — it is the default and gives the best recovery across fixture
   types and gene counts.
2. Use **GPU latent** if you specifically need per-gene noise-variance interpretability
   or want FA calibration diagnostics alongside VAE results.
3. Use **latent** if PyTorch is unavailable.
4. Use **WGCNA** only for benchmark comparison — it requires R and is slower at scale.
5. Use **baseline** or **graph** only when you have a specific reason to avoid FA denoising.
