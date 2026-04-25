# Choosing a Backend

IsoGraph currently ships four backends. The right choice depends on whether you need the
simplest stable baseline, probabilistic denoising, graph-aware regularization, or a neural
latent model.

## Baseline

Choose the baseline backend when you want:

- the simplest starting point
- the current CLI path for custom data
- a deterministic regression target

## Latent

Choose the latent backend when you want:

- Factor Analysis denoising before network inference
- calibration metrics such as reconstruction RMSE and mean log likelihood
- stability selection for real-data alpha tuning

## Graph

Choose the graph backend when you want:

- graph-Laplacian smoothing before latent inference
- graph-specific diagnostics
- a graph-aware extension of the latent workflow

## VAE

Choose the VAE backend when you want:

- a nonlinear latent representation
- optional checkpointing
- stage-4 model behavior

This backend requires a separate PyTorch installation.

## Practical Recommendation

For a new custom dataset:

1. Start with the baseline backend to validate the bundle and output structure.
2. Move to the latent backend if you want more robust denoising and calibration.
3. Use the graph backend when you have a clear reason to introduce graph smoothing.
4. Use the VAE only after the simpler backends are already behaving as expected.
