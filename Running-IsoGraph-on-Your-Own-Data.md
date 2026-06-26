# Running IsoGraph on Your Own Data

Once your bundle exists, you can fit any IsoGraph backend against it. This page shows all
five backends with realistic configurations for custom cohort data.

All examples assume the bundle is at `benchmarks/datasets/custom/my_cohort_v1`.

---

## VAE Backend (Recommended)

The VAE backend is the default and gives the best recovery across dataset sizes.

```python
from pathlib import Path

from isograph.io.artifacts import load_dataset_bundle
from isograph.models.vae import VaeNetworkModel
from isograph.workflow.config import VaeModelConfig

bundle = load_dataset_bundle(Path("benchmarks/datasets/custom/my_cohort_v1"))

config = VaeModelConfig(
    hidden_dim=128,          # increase to 256–512 for > 1 000 genes
    latent_dim=8,
    n_epochs=500,
    alpha=0.70,              # Pearson correlation threshold for network edges
    residualize_covariates=["RIN", "PMI", "mito_mapping_rate", "percent_assigned"],
    trait_columns=["Dx", "Age"],
)

model = VaeNetworkModel(config)
artifacts = model.fit(
    transcript_counts=bundle.matrices["transcript_counts"],
    transcript_table=bundle.feature_tables["transcript"],
    sample_table=bundle.sample_table,
)

print(artifacts.module_table.head())
print(artifacts.trait_table)
```

See [Residualization and Trait Association](Residualization-and-Trait-Association) for
guidance on what columns to include and why.

The VAE backend also exposes several **opt-in stabilizers** (all off by default) for harder
cohorts — gradient clipping for training divergence (`grad_clip_norm`), switch-reliability
weighting for split-half instability (`switch_reliability_weighting`), background-module rejection
(`grey_min_intra_degree`), and multiplex threshold calibration (`alpha_switch_grid`). See
[Tuning the VAE Backend](Tuning-the-VAE-Backend#opt-in-stabilizers-and-reliability-controls).

---

## Latent Backend

sklearn Factor Analysis with cross-validated component selection.

```python
from isograph.models.latent import LatentNetworkModel
from isograph.workflow.config import LatentModelConfig

config = LatentModelConfig(
    n_components_grid=[2, 3, 4, 5, 6, 7, 8, 9, 10],
    alpha=0.02,              # FA partial correlations are typically 0.01–0.05
    residualize_covariates=["RIN", "PMI", "mito_mapping_rate", "percent_assigned"],
    trait_columns=["Dx", "Age"],
)
# Note: the latent backend builds a p×p covariance matrix. For datasets with
# >> features (> ~1 000 genes), switch to the VAE backend instead.

model = LatentNetworkModel(config)
artifacts = model.fit(
    transcript_counts=bundle.matrices["transcript_counts"],
    transcript_table=bundle.feature_tables["transcript"],
    sample_table=bundle.sample_table,
)
```

If the right `alpha` is unknown, run stability selection — see
[Tuning and Stability Selection](Tuning-and-Stability-Selection).

---

## Baseline Backend — CLI and Python

`isograph fit` supports all backends via the `--backend` flag. Use it for quick
exploratory runs or hyperparameter sweeps without writing Python.

```bash
# VAE (default)
isograph fit \
  --dataset-path benchmarks/datasets/custom/my_cohort_v1 \
  --output-dir artifacts/fits/vae_default

# Baseline backend
isograph fit \
  --dataset-path benchmarks/datasets/custom/my_cohort_v1 \
  --backend baseline \
  --output-dir artifacts/fits/baseline

# VAE with Hydra overrides (pass after --)
isograph fit \
  --dataset-path benchmarks/datasets/custom/my_cohort_v1 \
  --backend vae \
  --output-dir artifacts/fits/vae_tuned \
  -- vae.alpha=0.6 vae.hidden_dim=256 vae.n_epochs=400

```

Outputs are written to `--output-dir`:
- `modules.parquet`, `edges.parquet`, `traits.parquet`, `feature_scores.parquet`
- `calibration.json` (when the backend produces one — VAE, latent)
- `fit_config.json`

Default config values for all backends live in `configs/fit.yaml`. Any field can be
overridden on the command line after `--`.

Or from Python with full config control:

```python
from isograph.models.baseline import BaselineNetworkModel
from isograph.workflow.config import BaselineModelConfig

config = BaselineModelConfig(
    alpha=0.12,
    residualize_covariates=["RIN", "PMI", "mito_mapping_rate", "percent_assigned"],
    trait_columns=["Dx", "Age"],
)

model = BaselineNetworkModel(config)
artifacts = model.fit(
    transcript_counts=bundle.matrices["transcript_counts"],
    transcript_table=bundle.feature_tables["transcript"],
    sample_table=bundle.sample_table,
)
```

---

## Graph Backend

Extends the latent backend with graph-Laplacian smoothing.

```python
from isograph.models.graph import GraphNetworkModel
from isograph.workflow.config import GraphModelConfig

config = GraphModelConfig(
    alpha=0.05,
    gamma=0.5,
    residualize_covariates=["RIN", "PMI", "mito_mapping_rate", "percent_assigned"],
    trait_columns=["Dx", "Age"],
)

model = GraphNetworkModel(config)
artifacts = model.fit(
    transcript_counts=bundle.matrices["transcript_counts"],
    transcript_table=bundle.feature_tables["transcript"],
    sample_table=bundle.sample_table,
)
```

---

## WGCNA Backend

Requires R with the `WGCNA` package and `Rscript` on `PATH`.

```python
from isograph.models.wgcna import WgcnaNetworkModel
from isograph.workflow.config import WgcnaModelConfig

config = WgcnaModelConfig(
    power=None,              # None = auto-select via scale-free fit
    min_module_size=30,      # WGCNA default; smaller than this is noise
    network_type="signed",
    residualize_covariates=["RIN", "PMI", "mito_mapping_rate", "percent_assigned"],
    trait_columns=["Dx", "Age"],
)

model = WgcnaNetworkModel(config)
artifacts = model.fit(
    transcript_counts=bundle.matrices["transcript_counts"],
    transcript_table=bundle.feature_tables["transcript"],
    sample_table=bundle.sample_table,
)
```

---

## Saving Results

All backends return the same `FitArtifacts` object. Save it manually:

```python
import pandas as pd
from pathlib import Path

out = Path("artifacts/fits/my_cohort_v1")
out.mkdir(parents=True, exist_ok=True)

artifacts.module_table.to_parquet(out / "modules.parquet",       index=False)
artifacts.edge_table.to_parquet(  out / "edges.parquet",         index=False)
artifacts.trait_table.to_parquet( out / "traits.parquet",        index=False)
artifacts.feature_scores.to_parquet(out / "feature_scores.parquet", index=False)

import json
with open(out / "calibration.json", "w") as f:
    json.dump(artifacts.calibration, f, indent=2)
```

See [Interpreting Outputs](Interpreting-Outputs) for what each file contains.

## Multiplex Mode (Abundance + Switching)

When your bundle includes a `gene_counts` matrix, all backends automatically activate the
abundance channel alongside the isoform-switch channel. No additional configuration is
required to enable multiplex mode — the presence of `gene_counts` is the switch.

To pass gene-level counts to the VAE backend from Python:

```python
artifacts = model.fit(
    transcript_counts=bundle.matrices["transcript_counts"],
    transcript_table=bundle.feature_tables["transcript"],
    gene_counts=bundle.matrices["gene_counts"],    # activates abundance channel
    gene_table=bundle.feature_tables["gene"],
    sample_table=bundle.sample_table,
)
```

Every fit that uses multiplex channels writes `module_gene_roles.parquet` to the output
directory. Read it to understand what is driving each module:

```python
import pandas as pd
roles = pd.read_parquet("artifacts/fits/my_cohort/module_gene_roles.parquet")
# module_role values: coupled, abundance_only, switch_only, discordant, inactive
roles.groupby(["module_id", "module_role"]).size().unstack(fill_value=0)
```

For a complete walkthrough from bundle construction to module explanation, see
[Multiplex Abundance Workflows](Multiplex-Abundance-Workflows).

For benchmark validation on the `multiplex_v1` synthetic suite, see
[Multiplex and Stress Benchmarks](Multiplex-and-Stress-Benchmarks).
