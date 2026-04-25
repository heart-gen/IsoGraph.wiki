# Building an IsoGraph Dataset Bundle

This tutorial shows how to package your RNA-seq data into the bundle format IsoGraph
requires. It assumes you have already read
[Preparing Your Data for IsoGraph](Preparing-Your-Data-for-IsoGraph).

## Prerequisites

- The IsoGraph environment is installed and active
- You have a transcript-count matrix and sample metadata loaded in Python (or exportable
  from your upstream pipeline as NumPy arrays and Pandas DataFrames)

## Step 1: Assemble the Tables and Matrices

```python
from pathlib import Path

import numpy as np
import pandas as pd

from isograph.io.artifacts import (
    DatasetBundle,
    build_feature_spec,
    build_matrix_spec,
    save_dataset_bundle,
)
from isograph.validation import DatasetManifest

# ── Sample metadata ───────────────────────────────────────────────────────────
# One row per sample. Column order must match the column order of every matrix.
# Include technical covariates (RIN, PMI, …) for residualization, and biological
# variables (Dx, Age) for trait association.
sample_table = pd.DataFrame({
    "sample_id":         ["S001", "S002", "S003", "S004", "S005", "S006"],
    "Dx":                ["Control", "SCZD", "Control", "SCZD", "Control", "SCZD"],
    "Age":               [45.0, 52.0, 38.0, 61.0, 49.0, 55.0],
    "RIN":               [7.2, 6.8, 8.1, 7.5, 6.9, 7.8],
    "PMI":               [18.5, 22.0, 14.0, 20.5, 17.0, 23.0],
    "mito_mapping_rate": [0.05, 0.07, 0.04, 0.06, 0.05, 0.08],
    "percent_assigned":  [0.82, 0.79, 0.85, 0.81, 0.83, 0.78],
})

# ── Feature tables ────────────────────────────────────────────────────────────
# gene_table:       one row per gene  (gene_id required)
# transcript_table: one row per transcript (transcript_id, gene_id required)
n_genes, n_transcripts, n_samples = 3, 6, 6

gene_table = pd.DataFrame({"gene_id": [f"G{i:04d}" for i in range(n_genes)]})
transcript_table = pd.DataFrame({
    "transcript_id": [f"T{i:04d}" for i in range(n_transcripts)],
    "gene_id":       ["G0000", "G0000", "G0001", "G0001", "G0002", "G0002"],
})

# ── Count matrices ────────────────────────────────────────────────────────────
# Shape: (features × samples)  —  rows = feature table rows, columns = sample table rows
rng = np.random.default_rng(42)
gene_counts       = rng.integers(50, 300, size=(n_genes, n_samples)).astype(float)
transcript_counts = rng.integers(20, 150, size=(n_transcripts, n_samples)).astype(float)

# ── Manifest ──────────────────────────────────────────────────────────────────
manifest = DatasetManifest(
    dataset_name="my_cohort_v1",
    suite_name="custom",
    description="My bulk RNA-seq cohort packaged for IsoGraph",
    sample_table="samples.parquet",
    feature_tables=[
        build_feature_spec("gene",       "genes.parquet",       gene_table),
        build_feature_spec("transcript", "transcripts.parquet", transcript_table),
    ],
    matrices=[
        build_matrix_spec("gene_counts",       "gene_counts.npz",       gene_counts),
        build_matrix_spec("transcript_counts", "transcript_counts.npz", transcript_counts),
    ],
    provenance={"source": "my_cohort", "pipeline_version": "1.0"},
)

# ── Bundle and save ───────────────────────────────────────────────────────────
bundle = DatasetBundle(
    manifest=manifest,
    sample_table=sample_table,
    feature_tables={"gene": gene_table, "transcript": transcript_table},
    matrices={"gene_counts": gene_counts, "transcript_counts": transcript_counts},
    truth_tables={},   # leave empty for real data (no ground-truth modules)
)

output_dir = Path("benchmarks/datasets/custom/my_cohort_v1")
```

## Step 2: Validate Inputs Before Saving

Run this pre-flight check **before** calling `save_dataset_bundle`. It reports every
alignment problem in a single error message rather than failing silently or mid-write.

```python
from isograph.io.artifacts import validate_bundle_inputs

validate_bundle_inputs(
    sample_table=sample_table,
    transcript_table=transcript_table,
    transcript_counts=transcript_counts,
    gene_table=gene_table,       # optional but recommended
    gene_counts=gene_counts,     # optional but recommended
)
# Raises ValueError if anything is wrong, e.g.:
#   validate_bundle_inputs found 2 problem(s):
#     - transcript_counts columns (200) != sample_table rows (6)
#     - transcript_table is missing required column 'gene_id'
```

What it checks:

- `sample_table` has `sample_id` with no duplicates
- `transcript_table` has `transcript_id` and `gene_id` with no duplicate transcript IDs
- `transcript_counts` shape is `(n_transcripts, n_samples)`
- `gene_table` has `gene_id` with no duplicates (when provided)
- `gene_counts` shape is `(n_genes, n_samples)` (when provided)
- No NaN or Inf in either count matrix
- No negative counts
- All `gene_id` values in `transcript_table` are present in `gene_table`

## Step 3: Save the Bundle

```python
save_dataset_bundle(bundle, output_dir)
print("Bundle written to", output_dir)
```

## Step 4: Confirm the Bundle Loads Correctly

```python
from pathlib import Path
from isograph.io.artifacts import load_dataset_bundle

bundle = load_dataset_bundle(Path("benchmarks/datasets/custom/my_cohort_v1"))
print("Dataset:", bundle.manifest.dataset_name)
print("Samples:", len(bundle.sample_table))
print("Genes:  ", len(bundle.feature_tables["gene"]))
print("Transcripts:", len(bundle.feature_tables["transcript"]))
print("Count matrix shape:", bundle.matrices["transcript_counts"].shape)
print("Sample columns:", bundle.sample_table.columns.tolist())
```

## Expected Bundle Contents

After `save_dataset_bundle`, the output directory contains:

```
my_cohort_v1/
├── manifest.json
├── samples.parquet
├── genes.parquet
├── transcripts.parquet
├── gene_counts.npz
└── transcript_counts.npz
```

## Common Mistakes

| Mistake | Symptom | Fix |
|---|---|---|
| Matrix rows don't match feature table rows | Load error on row-count validation | Reorder matrix rows to match feature table |
| Matrix columns don't match sample table rows | Load error on column-count validation | Reorder matrix columns to match sample table |
| `transcript_id` or `gene_id` missing from transcript table | `KeyError` during `gene_switch_coordinates` | Add the missing column |
| Float matrix with NaN or Inf | Silent bad results or numerical errors | Replace NaN/Inf with 0 before saving |
| Transcript counts are all zero for a gene | That gene is silently dropped by the switch step | Filter out zero-count genes before bundling |

## Tips for Real Pipelines

- If you build the transcript table from a GTF, make sure the `gene_id` field is the
  gene symbol or stable Ensembl ID consistently — mixed naming causes silent mismatches.
- Sort the sample table by `sample_id` and sort the matrix columns to match. A consistent
  sort order prevents subtle alignment bugs when bundles are rebuilt.
- Include every metadata column you might ever want for residualization or trait testing —
  extra columns are harmless and you can always ignore them later in the config.
