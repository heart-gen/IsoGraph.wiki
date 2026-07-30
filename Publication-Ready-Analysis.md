# Publication-Ready Analysis

This guide is for researchers who are preparing an IsoGraph analysis for a methods paper
or study that uses IsoGraph as an analytical tool. It covers parameter locking,
reproducibility, methods section language, and how to report results in a way consistent
with journal standards (e.g., Nature Methods).

---

## Reproducibility Protocol

### 1. Lock your configuration

Save your benchmark or fit configuration as a named YAML file in `configs/`. This freezes
every parameter so re-running the same command produces the same result.

```bash
# Example: create a cohort-specific config derived from stage9_multiplex_vae
cp configs/stage9_multiplex_vae.yaml configs/my_cohort_multiplex_vae.yaml
```

Then edit `my_cohort_multiplex_vae.yaml` to set cohort-specific fields (e.g., latent_dim,
alpha_abundance). Commit this file to version control.

### 2. Set the random seed explicitly

IsoGraph defaults to `seed = 7`. Set it explicitly in your config or via CLI override to
make the seed visible in your provenance record:

```yaml
seed: 7
```

```bash
isograph benchmark --config-name my_cohort_multiplex_vae -- seed=7
```

### 3. Version-lock IsoGraph

```bash
pip install "isograph==0.1.4"
# or pin in requirements.txt / pyproject.toml
```

Record the version in your methods section.

### 4. Choose alpha via stability selection

For real data without ground-truth modules, select the edge threshold using stability
selection rather than a fixed default:

```bash
isograph benchmark --config-name my_cohort_multiplex_vae \
  -- stability_selection.enabled=true \
     stability_selection.alpha_grid="[0.60,0.65,0.70,0.75,0.80,0.85,0.90]"
```

Choose the smallest alpha where `mean_stability ≥ 0.70` across bootstrap resamples.
Lock that alpha into your final config. See
[Tuning and Stability Selection](Tuning-and-Stability-Selection) for the full procedure.

---

## Methods Section Template

Use the following language as a starting point. Replace bracketed fields with your actual
values.

---

> Module discovery was performed with IsoGraph v[VERSION] [@citation] using the VAE
> backend (random seed [SEED]). Transcript-level abundances were used to construct
> gene-local switch coordinates from centered-log-ratio–transformed transcript usage
> vectors via SVD, following the procedure described in [CITATION]. Gene-level abundance
> was computed as log-CPM–standardized gene counts and incorporated as a second
> feature channel for each gene. The two channels — isoform-switch and abundance — were
> treated as distinct edge types in a typed feature graph with separate Pearson
> correlation thresholds: `alpha_switch = [VALUE]` for switch-switch edges and
> `alpha_abundance = [VALUE]` for abundance-abundance edges, with the abundance threshold
> selected using a no-merge calibration criterion (`alpha_abundance_grid =
> [0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90]`). Technical covariates
> ([COVARIATE_LIST]) were regressed from switch coordinates and gene-level abundance
> before network inference. The VAE encoder and decoder used hidden dimension [HIDDEN_DIM]
> and latent dimension [LATENT_DIM], trained for up to [N_EPOCHS] epochs with patience
> [PATIENCE]. Connected components with at least [MIN_SIZE] genes were retained as modules.
> Covariate residualization was applied to module discovery only; per-gene switch
> coordinates were retained in their raw, pre-residualization form for downstream
> inference, so that covariates were adjusted for exactly once.
> Module eigengenes were computed as sign-aligned means of member-gene switch coordinates.
> Each gene in each discovered module was classified by channel role — `coupled`,
> `switch_only`, `abundance_only`, or `discordant` — based on Pearson correlations
> between the module eigengene and each gene's switch and abundance features
> (threshold |r| ≥ 0.2). Trait associations were tested with Welch two-sample t-tests
> (binary traits) or Pearson correlation (continuous traits), with p values corrected
> per trait across modules using the Benjamini-Hochberg procedure. Module drivers were
> identified by Pearson correlation between each gene-level switch coordinate and the
> module eigengene (Benjamini-Hochberg FDR ≤ 0.05).

> **Two claims in this boilerplate describe steps you must perform yourself** — IsoGraph does
> not do them for you, so delete them if you skip them:
>
> 1. **BH correction of trait p-values.** `traits.parquet` has columns `module_id`, `trait`,
>    `effect`, `pvalue` only. The `pvalue` is uncorrected and no q value is written. Apply
>    the correction per trait across modules in your own analysis. (Driver tables from
>    `explain-module` *do* carry a `qvalue`; the trait table does not.)
> 2. **Covariate adjustment of the trait test.** Module eigengenes are built from raw
>    `feature_scores`, so the built-in Welch/Pearson trait test is unadjusted. For
>    publication-grade inference, refit the eigengene–trait model with your covariates in it.
>    See [Residualization is a discovery-only
>    knob](Residualization-and-Trait-Association#residualization-is-a-discovery-only-knob).

---

## Parameter Reporting Checklist

Include these in your Methods section or Supplementary Table. The "Default" column shows the
`stage9_multiplex_vae` values this guide builds on (the publication baseline); where a field is not
set in that config the effective dataclass default is shown instead.

| Parameter | Config field | Default | Your value |
|---|---|---|---|
| IsoGraph version | — | 0.1.4 (PyPI) / 0.1.5 (unreleased) | |
| Backend | `backend` | `vae` | |
| Random seed | `seed` | 7 | |
| Hidden dimension | `vae.hidden_dim` | 128 (<1k genes) / 256 (>1k) | |
| Latent dimension | `vae.latent_dim` | 8 | |
| Max training epochs | `vae.n_epochs` | 500 | |
| Early-stopping patience | `vae.patience` | 50 | |
| KL beta | `vae.beta` | 0.5 | |
| Gradient clip norm | `vae.grad_clip_norm` | None (off) | |
| Switch edge threshold | `vae.alpha_switch` | 0.70 | |
| Switch edge grid | `vae.alpha_switch_grid` | — | |
| Abundance edge threshold | `vae.alpha_abundance` | (grid-selected) | |
| Abundance edge grid | `vae.alpha_abundance_grid` | — | |
| Leiden resolution | `vae.leiden_resolution` | 5.0 | |
| Covariates residualized | `residualize_covariates` | — | |
| Composition-level residualization | `vae.residualize_composition` | False | |
| Switch-reliability weighting | `vae.switch_reliability_weighting` (+ `…_source`) | False (off) | |
| Background-module rejection | `vae.grey_min_intra_degree` | 0 (off) | |
| Trait columns tested | `trait_columns` | — | |
| Minimum module size | `min_module_size` | 2 | |
| FDR method (drivers) | `--fdr-method` | `bh` | |
| FDR threshold (drivers) | `--vae-fdr-threshold` | 0.05 | |
| Role classification |r| threshold | `min_abs_r` | 0.2 | |
| Module eigengene split percentile | `--split-percentile` | 50.0 | |

---

## Validation Metrics to Report

Report these metrics to demonstrate that IsoGraph produced a well-calibrated output:

### Module recovery (synthetic benchmarks)
If you ran IsoGraph against a synthetic fixture with planted modules, report:
- Jaccard IoU–based module recovery score per fixture
- Role-aware recall for `abundance_only` and `switch_only` (target ≥ 0.90 for VAE)
- Giant component fraction (well-calibrated runs: < 0.05)

### Module stability (real data)
- Mean stability score at the selected alpha across bootstrap resamples (target ≥ 0.70)
- Number of discovered modules and their size distribution

### VAE training diagnostics (real data)
- Number of collapsed latent dimensions (`vae_n_collapsed_dims` in `calibration.json`,
  KL < 0.01; target: 0)
- Final reconstruction RMSE (`reconstruction_rmse`)

---

## Figure Generation

`explain-module --plot --output-format pdf` generates publication-ready PDFs directly.

```bash
isograph explain-module \
  --artifact-dir artifacts/fits/my_cohort/ \
  --feature-table benchmarks/datasets/custom/my_cohort_v1/feature_scores.parquet \
  --feature-meta benchmarks/datasets/custom/my_cohort_v1/transcript_table.parquet \
  --module-ids M000 M001 \
  --plot --output-format pdf \
  --output-dir artifacts/explain/my_cohort/
```

Output PDFs per module:
- `module_<id>_eigengene_heatmap.pdf` — sample-level module activity
- `module_<id>_drivers.pdf` — top driver genes ranked by correlation
- `module_<id>_polarity.pdf` — transcript-level polarity heatmap
- `module_<id>_high_vs_low.pdf` — high-vs-low feature contrasts
- `module_<id>_switch_pairs.pdf` — pairwise transcript contrast plots

For publication figures, all PDFs are vector format and can be directly imported into
Illustrator, Inkscape, or LaTeX workflows.

---

## Reproducibility Cross-Check

Before submitting:

1. Re-run your locked config from scratch in a clean directory. Verify the module count
   and recovery metrics match your originally reported values within floating-point
   tolerance.
2. Check `fit_config.json` in your fit artifact directory — this records the exact
   config used for that run, including IsoGraph version and seed.
3. Confirm `module_gene_roles.parquet` is present and the role composition matches what
   you report in the paper.
4. Archive `artifacts/reports/<stage_name>-benchmark.json` as supplementary data
   (these are compact and suitable for repository deposition).

---

## BrainSeq / GTEx Analysis Reference

For analyses using the BrainSEQ and GTEx data described in the IsoGraph brain aging paper:

- BrainSEQ bundles were frozen using `isograph freeze-real` from local source files.
  The frozen fixture is stored under `benchmarks/cache/real_data/` and is not
  redistributed; use the BrainSEQ data access procedures at the original source.
- GTEx bundles were constructed from GTEx v11 transcript TPM values using the same
  `gene_feature_channels` pipeline described in
  [Multiplex Abundance Workflows](Multiplex-Abundance-Workflows).
- Final analyses used `stage9_multiplex_vae` config parameters with cohort-specific
  `alpha_abundance` selected by stability selection.
- Trait associations tested: Age (Pearson correlation), Dx (Welch t-test), RIN, PMI,
  mito_mapping_rate, percent_assigned (as residualization covariates).
- Structural annotation used GENCODE v47 GTF with GTF parse cache enabled
  (`--gtf-cache benchmarks/cache/gencode_v47.parquet`).
