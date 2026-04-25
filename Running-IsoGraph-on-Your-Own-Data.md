# Running IsoGraph on Your Own Data

Once your bundle exists, you have two main paths:

- CLI for the baseline backend
- Python API for latent, graph, and VAE backends

## Baseline CLI Path

```bash
isograph fit \
  --dataset-path benchmarks/datasets/custom/my_cohort_v1 \
  --output-dir artifacts/fits/my_cohort_v1
```

Expected outputs:

- `modules.parquet`
- `edges.parquet`
- `traits.parquet`
- `feature_scores.parquet`
- `fit_config.json`

## Latent Backend from Python

```python
from pathlib import Path

from isograph.io.artifacts import load_dataset_bundle
from isograph.models.latent import LatentNetworkModel
from isograph.workflow.config import LatentModelConfig

bundle = load_dataset_bundle(Path("benchmarks/datasets/custom/my_cohort_v1"))
model = LatentNetworkModel(LatentModelConfig(alpha=0.05, n_components=5))
artifacts = model.fit(
    transcript_counts=bundle.matrices["transcript_counts"],
    transcript_table=bundle.feature_tables["transcript"],
    sample_table=bundle.sample_table,
)

print(artifacts.module_table.head())
print(artifacts.edge_table.head())
```

## Graph Backend from Python

```python
from isograph.models.graph import GraphNetworkModel
from isograph.workflow.config import GraphModelConfig

model = GraphNetworkModel(GraphModelConfig(alpha=0.05, gamma=0.5))
artifacts = model.fit(
    transcript_counts=bundle.matrices["transcript_counts"],
    transcript_table=bundle.feature_tables["transcript"],
    sample_table=bundle.sample_table,
)
```

## VAE Backend from Python

Install PyTorch first, then:

```python
from isograph.models.vae import VaeNetworkModel
from isograph.workflow.config import VaeModelConfig

model = VaeNetworkModel(VaeModelConfig(alpha=0.70, latent_dim=8))
artifacts = model.fit(
    transcript_counts=bundle.matrices["transcript_counts"],
    transcript_table=bundle.feature_tables["transcript"],
    sample_table=bundle.sample_table,
)
```

## Important Current Boundary

The `benchmark` command is for the bundled fixture suite. For your own data today, use
`fit` for the baseline backend or the Python API for the other backends.
