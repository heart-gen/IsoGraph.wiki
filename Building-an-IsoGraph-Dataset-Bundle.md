# Building an IsoGraph Dataset Bundle

This tutorial shows a minimal, valid custom bundle using the package helpers.

## Prerequisites

- the IsoGraph environment is installed and active
- you have transcript-level counts and sample metadata already loaded or exported into Python

## Step 1: Create the Tables and Matrices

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

sample_table = pd.DataFrame(
    {
        "sample_id": ["S1", "S2", "S3"],
        "Age": [64.0, 59.0, 71.0],
        "Dx": ["Control", "SCZD", "Control"],
    }
)

gene_table = pd.DataFrame({"gene_id": ["G1", "G2"]})
transcript_table = pd.DataFrame(
    {
        "transcript_id": ["T1", "T2", "T3", "T4"],
        "gene_id": ["G1", "G1", "G2", "G2"],
    }
)

gene_counts = np.array(
    [
        [120.0, 80.0, 95.0],
        [60.0, 110.0, 90.0],
    ]
)
transcript_counts = np.array(
    [
        [70.0, 50.0, 60.0],
        [50.0, 30.0, 35.0],
        [20.0, 55.0, 40.0],
        [40.0, 55.0, 50.0],
    ]
)

manifest = DatasetManifest(
    dataset_name="my_cohort_v1",
    suite_name="custom",
    description="Example custom cohort packaged for IsoGraph",
    sample_table="samples.parquet",
    feature_tables=[
        build_feature_spec("gene", "genes.parquet", gene_table),
        build_feature_spec("transcript", "transcripts.parquet", transcript_table),
    ],
    matrices=[
        build_matrix_spec("gene_counts", "gene_counts.npz", gene_counts),
        build_matrix_spec("transcript_counts", "transcript_counts.npz", transcript_counts),
    ],
    provenance={"source": "custom cohort"},
)

bundle = DatasetBundle(
    manifest=manifest,
    sample_table=sample_table,
    feature_tables={
        "gene": gene_table,
        "transcript": transcript_table,
    },
    matrices={
        "gene_counts": gene_counts,
        "transcript_counts": transcript_counts,
    },
    truth_tables={},
)

save_dataset_bundle(bundle, Path("benchmarks/datasets/custom/my_cohort_v1"))
```

## Step 2: Validate the Bundle by Loading It

```python
from pathlib import Path
from isograph.io.artifacts import load_dataset_bundle

bundle = load_dataset_bundle(Path("benchmarks/datasets/custom/my_cohort_v1"))
print(bundle.manifest.dataset_name)
print(bundle.matrices["transcript_counts"].shape)
print(bundle.feature_tables["transcript"].head())
```

## Expected Result

The directory should now contain:

- `manifest.json`
- `samples.parquet`
- `genes.parquet`
- `transcripts.parquet`
- `gene_counts.npz`
- `transcript_counts.npz`

## If This Fails

- Check that matrix row counts match the number of rows in the matching feature table.
- Check that matrix column counts match the number of rows in `sample_table`.
- Check that `transcript_id` and `gene_id` are present in the transcript table.
