# Preparing Your Data for IsoGraph

IsoGraph expects a packaged dataset bundle rather than a loose collection of files.

## What You Need

For a practical custom-data run, prepare:

- sample metadata aligned to matrix columns
- a gene table with `gene_id`
- a transcript table with `transcript_id` and `gene_id`
- a dense transcript-count matrix aligned to the transcript table and sample table
- a `manifest.json` describing the bundle contents

For better parity with the bundled fixtures, also include:

- a gene-count matrix
- optional PSI feature tables and matrices if you want to preserve event-level splicing data

## Alignment Rules

- Feature-table rows must align with the rows of the matching matrix.
- Sample-table rows must align with the columns of every matrix.
- The transcript table must include `transcript_id` and `gene_id`.
- Columns such as `Age`, `Dx`, `RIN`, `PMI`, `mito_mapping_rate`, and
  `percent_assigned` are optional, but only present columns can be used by residualization
  and trait-association steps.

## Recommended Directory Target

Write your custom bundle somewhere stable, for example:

```text
benchmarks/datasets/custom/my_cohort_v1/
```

The next tutorial shows exactly how to build that bundle.
