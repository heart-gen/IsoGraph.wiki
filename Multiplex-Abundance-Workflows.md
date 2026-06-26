# Multiplex Abundance Workflows

IsoGraph treats gene abundance and isoform switching as two distinct biological channels
within the same network inference framework. This page walks through the full workflow —
from understanding the channel architecture to running benchmarks on synthetic data to
fitting your own cohort — and explains how to interpret the outputs at each step.

---

## Why Separate Channels?

Traditional co-expression networks collapse all transcript signal into a single gene-level
abundance value. IsoGraph separates two sources of variation that can operate independently:

- **Abundance channel** — captures coordinated up- or down-regulation of total gene
  expression. Every gene contributes an abundance feature computed from log-CPM–
  standardized gene counts.
- **Switch channel** — captures isoform usage redistribution within a gene independently
  of how much the gene is expressed overall. Only genes with two or more retained
  transcripts contribute a switch feature; it is constructed from centered-log-ratio–
  transformed transcript usage coordinates via SVD.

A gene module can be driven by abundance alone (e.g., a simple expression response), by
switching alone (e.g., a splicing program with no net change in total expression), or by
both (coupled co-regulation). IsoGraph identifies which type drives each module through
**gene channel role classification**, assigning each gene in a discovered module one of
four roles: `coupled`, `abundance_only`, `switch_only`, or `discordant`.

---

## Quick Start: Synthetic Fixtures

The `multiplex_v1` benchmark suite has planted ground-truth roles so you can see how well
IsoGraph recovers each type.

### Step 1: Run the multiplex benchmark

```bash
# Fast (~2 min): toy fixture only
isograph benchmark --config-name stage9_multiplex_vae \
  -- fixture_filter=toy_multiplex_v1 stage_name=multiplex_quickstart
```

This writes:
- `artifacts/benchmarks/multiplex_quickstart/toy_multiplex_v1/` — per-fixture artifacts
- `artifacts/reports/multiplex_quickstart-benchmark.json` — recovery and role-aware recall

### Step 2: Inspect role-aware recall

```bash
python scripts/stress_multiplex_summary.py
```

Look for `role_recall` in the JSON output:
```json
{
  "toy_multiplex_v1": {
    "recovery": 1.0,
    "role_recall": {
      "switch_only": 1.0,
      "abundance_only": 1.0,
      "coupled": 1.0,
      "discordant": 1.0
    }
  }
}
```

`abundance_only` recall ≥ 0.90 is the calibration gate for VAE on medium, noisy, and
large fixtures. On the toy fixture all roles recover perfectly at default settings.

### Step 3: Inspect gene roles from a fit

```python
import pandas as pd

roles = pd.read_parquet(
    "artifacts/benchmarks/multiplex_quickstart/toy_multiplex_v1/module_gene_roles.parquet"
)
# How many genes per role per module?
roles.groupby(["module_id", "module_role"]).size().unstack(fill_value=0)
```

### Step 4: Explain a module

After any fit, `explain-module` works directly on the multiplex artifacts:

```bash
isograph explain-module \
  --artifact-dir artifacts/benchmarks/multiplex_quickstart/toy_multiplex_v1/ \
  --feature-table artifacts/benchmarks/multiplex_quickstart/toy_multiplex_v1/feature_scores.parquet \
  --feature-meta artifacts/benchmarks/multiplex_quickstart/toy_multiplex_v1/feature_meta.parquet \
  --output-dir artifacts/explain/multiplex_quickstart/ \
  --plot --output-format pdf
```

The gene driver table will contain a `feature_type` column (`"switch"` or `"abundance"`)
indicating which channel each top driver was scored through.

---

## Your Own Data

### Step 1: Prepare your count matrices

You need two count matrices from your RNA-seq pipeline:

| Matrix | Shape | Source |
|---|---|---|
| `transcript_counts` | transcripts × samples | Salmon/kallisto quantification |
| `gene_counts` | genes × samples | Summed transcript counts or separate alignment |

Providing separate `gene_counts` gives more accurate per-gene expression totals; if
omitted, IsoGraph sums `transcript_counts` to gene level automatically. Either way,
abundance channels are always built and appear in `feature_scores`. To include
abundance-abundance edges in the network (multiplex mode), you must also enable them via
config — see Step 4 below.

### Step 2: Build feature channels (Python)

```python
import numpy as np
import pandas as pd
from isograph.features.channels import gene_feature_channels

# transcript_counts: ndarray (n_transcripts × n_samples)
# transcript_table: DataFrame with at least columns: transcript_id, gene_id
# gene_counts: ndarray (n_genes × n_samples)  — optional; summed from transcripts if omitted
# gene_table: DataFrame with at least column: gene_id

feature_matrix, feature_info = gene_feature_channels(
    transcript_counts=transcript_counts,
    transcript_table=transcript_table,
    gene_counts=gene_counts,
    gene_table=gene_table,
)

# feature_info has columns: feature_id, gene_id, feature_type
# feature_type values: "switch" (multi-isoform genes) or "abundance" (all genes)
print(feature_info["feature_type"].value_counts())
```

Both channels are always built — from `gene_counts` if supplied (more accurate expression
totals), otherwise from transcript counts summed to gene level. Both channels appear in
`feature_scores` and are used for trait associations and role classification regardless of
backend. **Linear backends (baseline, latent, graph) infer graph edges from switch-only
partial correlations by default.** To include abundance-abundance edges in the network,
set `allow_abundance_abundance=True` or `alpha_abundance_grid=[...]` in the backend config.

### Step 3: Build the dataset bundle

See [Building an IsoGraph Dataset Bundle](Building-an-IsoGraph-Dataset-Bundle) for the
full bundle schema. Providing `gene_counts` in `matrices` and `gene` in `feature_tables`
enables accurate per-gene abundance totals for multiplex mode:

```python
from isograph.io.artifacts import save_dataset_bundle, DatasetBundle

bundle = DatasetBundle(
    manifest={"name": "my_cohort_v1", "version": "1"},
    sample_table=sample_table,
    feature_tables={
        "transcript": transcript_table,
        "gene": gene_table,           # required for abundance channel
    },
    matrices={
        "transcript_counts": transcript_counts,
        "gene_counts": gene_counts,   # required for abundance channel
    },
)

save_dataset_bundle(bundle, output_dir="benchmarks/datasets/custom/my_cohort_v1")
```

### Step 4: Fit with the VAE backend (recommended for multiplex)

```bash
isograph fit \
  --dataset-path benchmarks/datasets/custom/my_cohort_v1 \
  --output-dir artifacts/fits/my_cohort
```

Without any multiplex config fields, linear backends default to switch-only graph
inference. To activate multiplex mode (abundance-abundance edges in the network), pass
`alpha_abundance_grid` or `allow_abundance_abundance` as overrides:

```bash
isograph fit \
  --dataset-path benchmarks/datasets/custom/my_cohort_v1 \
  --backend vae \
  --output-dir artifacts/fits/my_cohort_tuned \
  -- vae.hidden_dim=256 vae.latent_dim=8 vae.n_epochs=500 \
     vae.alpha=0.70 vae.alpha_switch=0.70 vae.alpha_abundance_grid="[0.60,0.65,0.70,0.75,0.80,0.85,0.90]"
```

Or from Python for full config control:

```python
from pathlib import Path
from isograph.io.artifacts import load_dataset_bundle
from isograph.models.vae import VaeNetworkModel
from isograph.workflow.config import VaeModelConfig

bundle = load_dataset_bundle(Path("benchmarks/datasets/custom/my_cohort_v1"))

config = VaeModelConfig(
    hidden_dim=256,           # 256 for > 1 000 genes; see Tuning the VAE Backend
    latent_dim=8,
    n_epochs=500,
    alpha=0.70,
    alpha_switch=0.70,        # threshold for switch-switch edges
    alpha_abundance_grid=[0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90],
    allow_abundance_abundance=True,
    residualize_covariates=["RIN", "PMI", "mito_mapping_rate", "percent_assigned"],
    trait_columns=["Dx", "Age"],
)

model = VaeNetworkModel(config)
artifacts = model.fit(
    transcript_counts=bundle.matrices["transcript_counts"],
    transcript_table=bundle.feature_tables["transcript"],
    gene_counts=bundle.matrices["gene_counts"],
    gene_table=bundle.feature_tables["gene"],
    sample_table=bundle.sample_table,
)
```

### Step 5: Inspect gene channel roles

Every fit produces `module_gene_roles.parquet` alongside the other fit artifacts.

```python
import pandas as pd

roles = pd.read_parquet("artifacts/fits/my_cohort/module_gene_roles.parquet")
print(roles.columns.tolist())
# ['module_id', 'gene_id', 'module_role', 'switch_r', 'abundance_r',
#  'switch_abundance_r', 'switch_active', 'abundance_active']

# Role composition per module
roles.groupby(["module_id", "module_role"]).size().unstack(fill_value=0)
```

### Step 6: Explain modules

```bash
isograph explain-module \
  --artifact-dir artifacts/fits/my_cohort/ \
  --feature-table benchmarks/datasets/custom/my_cohort_v1/feature_scores.parquet \
  --feature-meta benchmarks/datasets/custom/my_cohort_v1/transcript_table.parquet \
  --module-ids M000 M001 M002 \
  --plot --output-format pdf \
  --output-dir artifacts/explain/my_cohort/
```

See [Explaining Modules](Explaining-Modules) for the full interpretation guide.

---

## Interpreting Gene Role Classifications

| Role | Meaning | Typical biology |
|---|---|---|
| `coupled` | Both abundance and switch channels active (r ≥ 0.2 between them) | Coordinated expression + isoform shift; strongly co-regulated |
| `abundance_only` | Only abundance channel meets threshold | Expression-level response without splicing redistribution |
| `switch_only` | Only switch channel meets threshold | Isoform reprogramming with no net expression change |
| `discordant` | Both channels active but anticorrelated (r < −0.2) | Expression up while switching in opposite direction — possibly regulatory |
| `inactive` | Neither channel meets threshold | Background or weakly connected module member |

**Practical guidance:**

- A module dominated by `coupled` genes suggests the module captures a coordinated
  transcriptional program at both the expression and splicing levels.
- A module dominated by `switch_only` genes is a pure splicing program — interesting for
  finding post-transcriptional regulation that is invisible to gene-level networks.
- A module with many `abundance_only` genes can still be biologically meaningful; the
  abundance channel extends IsoGraph's sensitivity beyond splicing-active genes.
- `discordant` genes warrant follow-up: they may be splicing factors or other regulators
  that change isoform usage in the opposite direction from their expression changes.

---

## Advanced: Structural Annotation

To understand the molecular basis of switch-active drivers, annotate switch pairs with
GTF-derived structural labels:

```bash
isograph annotate-structure \
  --gtf path/to/gencode.v47.gtf.gz \
  --switch-pairs artifacts/explain/my_cohort/switch_pairs.tsv \
  --gtf-cache benchmarks/cache/gencode_v47.parquet \
  --output artifacts/annotation/structural_labels.tsv
```

Then re-run explain-module with the annotation:

```bash
isograph explain-module \
  --artifact-dir artifacts/fits/my_cohort/ \
  --feature-table benchmarks/datasets/custom/my_cohort_v1/feature_scores.parquet \
  --feature-meta benchmarks/datasets/custom/my_cohort_v1/transcript_table.parquet \
  --annotation-table artifacts/annotation/structural_labels.tsv \
  --output-dir artifacts/explain/my_cohort_annotated/ \
  --plot --output-format pdf
```

See [Explaining Modules](Explaining-Modules) for the full annotation column reference.
