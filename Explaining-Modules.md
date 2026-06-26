# Explaining Modules

After fitting IsoGraph and examining your [core output tables](Interpreting-Outputs),
use `isograph explain-module` to dig into the transcript-level biology of each
discovered module. The key question is: which genes are switching between isoforms as
the module activates, and in which direction?

---

## Prerequisites

You need:

1. A completed fit artifact directory containing `modules.parquet` and
   `feature_scores.parquet` (written by `isograph fit` or `isograph benchmark`).
2. The feature table used to build the dataset bundle (samples × transcript features).
3. The feature metadata table with columns `feature_id`, `gene_id`, `feature_type`.

For VAE decoder attribution or Captum Integrated Gradients, you also need a
`vae_checkpoint.pt` in the artifact directory. Save checkpoints by passing
`-- vae.checkpoint_dir=artifacts/checkpoints/my_run` when calling `isograph fit`.

---

## Step 1 — Run `explain-module`

```bash
isograph explain-module \
  --artifact-dir artifacts/fits/my_dataset \
  --feature-table benchmarks/datasets/custom/my_cohort_v1/transcript_usage.parquet \
  --feature-meta benchmarks/datasets/custom/my_cohort_v1/transcripts.parquet \
  --module-ids M000 M001 \
  --plot \
  --output-dir artifacts/explain/my_dataset
```

Omit `--module-ids` to explain all modules.

---

## Step 2 — Read the Driver Tables

### Top Gene Drivers

Open `artifacts/explain/my_dataset/M000/gene_driver_table.parquet`:

```python
import pandas as pd

drivers = pd.read_parquet("artifacts/explain/my_dataset/M000/gene_driver_table.parquet")
print(drivers.head(10))
```

```
   gene_id         r    pvalue    qvalue  n_samples  missing_fraction
0   GENE_A   0.912  1.2e-08  4.5e-07        240             0.0
1   GENE_B  -0.883  3.1e-08  5.9e-07        240             0.0
2   GENE_C   0.847  2.4e-07  3.0e-06        240             0.0
```

- **`r` > 0**: gene-level switch coordinate increases as the module activates.
- **`r` < 0**: gene-level switch coordinate decreases as the module activates.
- Sort by `|r|` descending (the default) to find the strongest drivers.
- Filter to `qvalue < 0.05` for statistically supported drivers.

### Transcript Polarity and Isoform Switching

Open `M000/transcript_polarity_table.parquet`:

```python
polarity = pd.read_parquet(
    "artifacts/explain/my_dataset/M000/transcript_polarity_table.parquet"
)
# Find genes with strong directional switching
switching = polarity[polarity["switch_strength"] > 1.0].sort_values(
    "switch_strength", ascending=False
)
print(switching[["gene_id", "feature_id", "r", "switch_strength"]].head())
```

`switch_strength = max(r) − min(r)` within a gene. Values near 2 indicate that one
transcript is nearly perfectly positively correlated while another is negatively
correlated — a canonical isoform switch.

> **Complementary view.** The `transcript_polarity_table` ranks transcripts by their correlation
> with the *module eigengene*. To instead see how each transcript loads onto a *gene's own* switch
> coordinate (independent of any module), the Python helper `gene_switch_loadings()`
> (`isograph.features.switch`) returns per-transcript switch-axis loadings. This is a standalone
> utility, not part of `explain-module` output.

### High-vs-Low Contrast

Open `M000/high_vs_low_table.parquet` for mean usage contrasts between samples in the top
vs. bottom percentile (default: 50th percentile split) of the module eigengene:

```python
contrast = pd.read_parquet(
    "artifacts/explain/my_dataset/M000/high_vs_low_table.parquet"
)
# Large |delta| = large usage difference between high- and low-module samples
top_contrasts = contrast.reindex(contrast["delta"].abs().sort_values(ascending=False).index)
print(top_contrasts[["feature_id", "gene_id", "mean_high", "mean_low", "delta", "tstat"]].head())
```

---

## Step 3 — Inspect Plots

With `--plot`, each module subdirectory also contains:

- `top_drivers_barplot.png` — top gene |r| values with 95% CI, colored by direction
- `transcript_usage_gradient.png` — scatter/smooth of transcript usage vs. module score
  for the top driver genes; shows whether usage increases or decreases as the module
  activates
- `driver_heatmap.png` — heatmap of normalized usage for top positive and negative drivers
  across all samples (sorted by module eigengene)

---

## Step 4 — Add Structural Context (optional)

To understand the functional consequence of each switch, annotate transcript pairs with
structural labels from a GTF file.

### Generate the annotation table

```bash
# Build switch pairs from the transcript polarity table (gene_id, transcript_id_1, transcript_id_2)
# then run:
isograph annotate-structure \
  --gtf /path/to/gencode.v47.annotation.gtf.gz \
  --switch-pairs switch_pairs.tsv \
  --gtf-cache /path/to/gencode_v47_cache.parquet \
  --output transcript_structure_annotations.tsv
```

The `--gtf-cache` flag saves the parsed GTF as a parquet file. GENCODE v47 takes ~20
minutes to parse from scratch on NFS; the cache loads in seconds on subsequent runs.

### Re-run explain with the annotation table

```bash
isograph explain-module \
  --artifact-dir artifacts/fits/my_dataset \
  --feature-table features.parquet \
  --feature-meta feature_metadata.parquet \
  --annotation-table transcript_structure_annotations.tsv \
  --plot \
  --output-dir artifacts/explain/my_dataset_annotated
```

The structural labels (first/last exon changes, CDS/UTR shifts, biotype switches, shared
exon fraction) will be merged into the driver tables. The consequence barplot is also
added to the per-module plots when annotation columns are present.

---

## Step 5 — VAE Decoder Attribution (optional)

If you have a `vae_checkpoint.pt`, add `--vae-attribution` to identify high-confidence
drivers validated by the VAE decoder:

```bash
isograph explain-module \
  --artifact-dir artifacts/fits/my_dataset \
  --feature-table features.parquet \
  --feature-meta feature_metadata.parquet \
  --vae-attribution \
  --vae-fdr-threshold 0.05 \
  --vae-percentile-threshold 90.0 \
  --output-dir artifacts/explain/my_dataset_vae
```

Read the high-confidence driver list:

```python
vae_drivers = pd.read_parquet(
    "artifacts/explain/my_dataset_vae/M000/vae_drivers.parquet"
)
print(vae_drivers)
```

Genes appear in `vae_drivers.parquet` only if they pass all three criteria:
association FDR ≤ threshold, `|decoded_delta|` in the top percentile among module genes,
and sign agreement between the decoded perturbation and the Pearson correlation direction.

> **Tip:** On linear fixtures, VAE attribution often outperforms Pearson |r| alone at
> recovering true switch genes (member AUC 0.786–0.984). On fixtures with distributed
> nonlinear modules, single-dimension perturbation is less discriminative; use Captum
> Integrated Gradients (below) as a complement.

---

## Step 6 — Captum Integrated Gradients (optional)

Requires: `pip install isograph[torch-explain]`

Captum IG attributes the module eigengene prediction to individual transcript features
via the VAE encoder, capturing the full encoder nonlinearity:

```bash
isograph explain-module \
  --artifact-dir artifacts/fits/my_dataset \
  --feature-table features.parquet \
  --feature-meta feature_metadata.parquet \
  --integrated-gradients \
  --ig-n-steps 100 \
  --ig-baseline zero \
  --output-dir artifacts/explain/my_dataset_ig
```

Read the IG scores:

```python
ig = pd.read_parquet(
    "artifacts/explain/my_dataset_ig/M000/ig_attributions.parquet"
)
print(ig.head())  # feature_id, ig_score — sorted by |ig_score|
```

IG baseline options:

- `zero` (default): attributes relative to a "no isoform switching" baseline (all usage = 0)
- `mean`: attributes relative to the per-sample gene mean usage

---

## Python API

All functionality is accessible programmatically:

```python
from isograph.explain import explain_module, ExplainConfig

config = ExplainConfig(
    plot=True,
    output_format=["png", "pdf"],
    vae_attribution=True,
    vae_fdr_threshold=0.05,
    vae_percentile_threshold=90.0,
)

results = explain_module(
    artifact_dir="artifacts/fits/my_dataset",
    feature_table=feature_df,
    feature_meta=meta_df,
    module_ids=["M000", "M001"],
    config=config,
    output_dir="artifacts/explain/my_dataset",
)

# Access results directly
m0 = results["M000"]
print(m0.gene_driver_table.head())
print(m0.transcript_polarity_table.query("switch_strength > 1.0"))
if m0.vae_drivers is not None:
    print(m0.vae_drivers)
```

The `ExplainResult` object has:

| Attribute | Contents |
|---|---|
| `gene_driver_table` | Gene drivers sorted by \|r\| |
| `transcript_polarity_table` | Per-transcript r and switch_strength |
| `high_vs_low_table` | High- vs. low-module contrast |
| `eigengene` | Module eigengene array (length = n_samples) |
| `n_module_genes` | Number of genes assigned to this module |
| `sample_ids` | Sample IDs in the order of the eigengene array |
| `vae_drivers` | High-confidence VAE driver DataFrame (or None) |
| `ig_attributions` | Captum IG DataFrame (or None) |
