# Preparing Your Data for IsoGraph

IsoGraph expects a packaged **dataset bundle** — a directory containing a manifest, feature
tables, a sample metadata table, and dense count matrices. This page explains what each
piece is, why it is needed, and what column names have special meaning.

## What You Need

| Input | Required | Notes |
|---|---|---|
| Transcript-count matrix | Yes | Shape: (n_transcripts × n_samples); raw or normalized counts |
| Transcript feature table | Yes | Must contain `transcript_id` and `gene_id` |
| Sample metadata table | Yes | One row per sample; see column guide below |
| Gene feature table | Recommended | `gene_id` column; needed for `export` and gene-count diagnostics |
| Gene-count matrix | Recommended | Shape: (n_genes × n_samples) |

## Sample Metadata Column Guide

The sample table drives both **residualization** (removing technical and confounding
variance from the switch-coordinate matrix) and **trait association** (testing modules
against biological variables). IsoGraph skips any column that is absent — there is no
error for missing optional columns.

### Technical / Quality Covariates (used in residualization)

These columns, when present, are regressed out of the switch-coordinate matrix before
network inference. This removes systematic technical variation so the inferred modules
reflect biology rather than batch effects.

| Column | Type | Meaning |
|---|---|---|
| `RIN` | float | RNA Integrity Number (0–10). Captures RNA degradation. |
| `PMI` | float | Post-mortem interval in hours. Relevant for brain tissue. |
| `mito_mapping_rate` | float | Fraction of reads mapping to mitochondrial genes. Proxy for cell quality. |
| `percent_assigned` | float | Fraction of reads assigned to annotated transcripts. |

Include any column that captures a technical source of variation in your data. The
default residualization list is `["RIN", "PMI", "mito_mapping_rate", "percent_assigned"]`
— any subset that is present in your table will be used; the rest are ignored.

### Biological / Trait Columns (used in trait association)

After modules are detected, IsoGraph tests each module's eigengene against these columns.

| Column | Type | Test used |
|---|---|---|
| `Dx` | string (`"Control"` / `"SCZD"`) | Welch t-test: SCZD vs Control eigengene means |
| `Age` | float | Pearson correlation between eigengene and age |

The default trait list is `["Dx", "Age"]`. You can replace or extend this list in the
backend config (see [Residualization and Trait Association](Residualization-and-Trait-Association)).

### Required Column

| Column | Type | Meaning |
|---|---|---|
| `sample_id` | string | Unique sample identifier. Must match the matrix column order. |

## Minimum Viable Sample Table

```python
import pandas as pd

sample_table = pd.DataFrame({
    "sample_id": ["S001", "S002", "S003", "S004"],
    "Dx":        ["Control", "SCZD", "Control", "SCZD"],
    "Age":       [45.0, 52.0, 38.0, 61.0],
})
```

This is sufficient to run any backend. Without `RIN`, `PMI`, etc., no residualization
is performed (which is fine for pilot runs or non-brain datasets).

## Recommended Sample Table (Brain Bulk RNA-seq)

```python
sample_table = pd.DataFrame({
    "sample_id":          ["S001", "S002", "S003"],
    "Dx":                 ["Control", "SCZD", "Control"],
    "Age":                [45.0, 52.0, 38.0],
    "RIN":                [7.2, 6.8, 8.1],
    "PMI":                [18.5, 22.0, 14.0],
    "mito_mapping_rate":  [0.05, 0.07, 0.04],
    "percent_assigned":   [0.82, 0.79, 0.85],
    "Sex":                ["M", "F", "M"],     # optional; add to trait_columns if desired
    "ancestry_PC1":       [0.12, -0.05, 0.09], # optional; add to residualize_covariates
})
```

Any extra columns you include are carried through the bundle but only used if you
explicitly name them in `residualize_covariates` or `trait_columns`.

## Count Matrix Orientation

IsoGraph always expects matrices in **(features × samples)** order:

- Transcript-count matrix: shape `(n_transcripts, n_samples)`
- Gene-count matrix: shape `(n_genes, n_samples)`

Row order must match the feature table row order. Column order must match the sample
table row order.

## Recommended Bundle Directory

Place your bundle somewhere stable inside the repository tree, for example:

```
benchmarks/datasets/custom/my_cohort_v1/
```

The next tutorial shows how to build and validate that directory.
