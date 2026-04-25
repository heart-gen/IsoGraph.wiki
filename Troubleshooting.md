# Troubleshooting

## `isograph: command not found`

Activate the conda environment and confirm the package is installed:

```bash
conda activate isograph
python -m pip install -e .
```

## Bundle Load Fails

Check:

- `manifest.json` exists
- feature-table row counts match matrix row counts
- sample-table row counts match matrix column counts
- transcript table contains `transcript_id` and `gene_id`

## `fit` Works but Other Backends Do Not

That is expected if you are trying to use latent, graph, or VAE through the CLI `fit`
command. Use the Python API for those backends on custom data.

## VAE Import Error

Install PyTorch separately before using `VaeNetworkModel`.

## `freeze-real` Fails

The bundled `freeze-real` path expects the repository's BrainSeq-style local input files.
It is not a generic importer for arbitrary cohort layouts.

## Stability Selection Is Slow

This usually means you chose a wide alpha grid, many iterations, or both. Reduce
`n_iterations` while debugging, then increase it for the final real-data run.
