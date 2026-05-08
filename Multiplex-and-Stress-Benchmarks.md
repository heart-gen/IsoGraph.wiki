# Multiplex and Stress Benchmarks

Stage 9A/9B makes multiplex module discovery a first-class workflow in IsoGraph. Each gene receives an abundance channel, and genes with multiple retained transcripts also receive an isoform-switch channel. The benchmark runner reports overall planted-module recovery plus role-aware recall for `switch_only`, `abundance_only`, `coupled`, and `discordant` genes.

## Standard Multiplex Suite

The regular `multiplex_v1` suite contains four fixtures:

| Fixture | Genes | Samples | Planted modules |
|---|---:|---:|---:|
| `toy_multiplex_v1` | 40 | 64 | 2 |
| `medium_multiplex_v1` | 320 | 180 | 6 |
| `noisy_multiplex_v1` | 360 | 110 | 6 |
| `large_multiplex_v1` | 900 | 140 | 10 |

Run the calibrated Stage 9 configs:

```bash
isograph benchmark --config-name stage9_multiplex_vae
isograph benchmark --config-name stage9_multiplex_graph
isograph benchmark --config-name stage9_multiplex_latent
isograph benchmark --config-name stage9_multiplex_wgcna
```

Create a backend summary against WGCNA:

```bash
python scripts/stress_multiplex_summary.py
```

The summary is written to `artifacts/reports/stress-multiplex-backend-summary.json`.

## Explain-Module Stress Check

Stage 8 explain modules are multiplex-aware. VAE decoder attribution and Captum Integrated Gradients keep `feature_id` and `feature_type` metadata, then collapse feature rows back to gene-level metrics when accuracy scripts score the outputs.

```bash
python scripts/stress_multiplex_explain.py
```

The helper writes `artifacts/explain/stress_multiplex/stress_multiplex_explain_metrics.json`.

## Extra-Large Multiplex Stress Fixture

`xxlarge_multiplex_v1` has 12,000 genes, 240 samples, and 16 planted multiplex modules. It is generated only when explicitly requested, so normal `multiplex_v1` test runs stay small.

```bash
isograph benchmark --config-name stress_multiplex_xxlarge_vae
isograph benchmark --config-name stress_multiplex_xxlarge_wgcna
```

Current stress results:

| Backend | Detected modules | Recovery | Runtime seconds | Notes |
|---|---:|---:|---:|---|
| VAE | 16 | 0.9266666666666667 | 7554.699150358792 | Correct module count; no posterior collapse |
| WGCNA | 1898 | 0.9191666666666665 | 877.2644422741141 | Severe over-segmentation |

VAE role-aware recall on `xxlarge_multiplex_v1` was `1.0` for `switch_only`, `1.0` for `coupled`, `1.0` for `discordant`, and `0.725` for `abundance_only`.

## Understanding Role-Aware Recall

Role-aware recall quantifies what fraction of planted genes in each role IsoGraph
recovers correctly. Use it to diagnose whether your calibration is working.

| Fixture | Overall recovery gate | `abundance_only` recall gate |
|---|---:|---:|
| `toy_multiplex_v1` | 0.40 | 0.90 |
| `medium_multiplex_v1` | 0.895 | 0.90 |
| `noisy_multiplex_v1` | 0.883 | 0.90 |
| `large_multiplex_v1` | 0.896 | 0.90 |

These are the VAE calibration gates locked in Stage 9B.

**Biological meaning of each role:**

| Role | What it means |
|---|---|
| `switch_only` | Isoform redistribution without expression change; invisible to gene-level networks |
| `abundance_only` | Expression-level co-regulation; no splicing signal |
| `coupled` | Both expression and splicing change together; strong co-regulation |
| `discordant` | Expression and splicing move in opposite directions; possible regulatory gene |

**Giant component fraction** is a sanity metric for over-segmentation. If the abundance
threshold is too permissive, many genes flood into one giant component. WGCNA produces
1898 modules on `xxlarge_multiplex_v1` (16 planted) because its unsupervised thresholding
does not have a no-merge criterion. IsoGraph uses `select_alpha_abundance` to avoid this
by choosing the smallest abundance threshold that does not merge baseline switch modules.
A well-calibrated run should have `giant_component_fraction < 0.05`.

## Artifact Policy

Generated dataset bundles and per-fixture benchmark directories are reproducible and ignored by git. Keep durable evidence as compact JSON reports under `artifacts/reports/`.
