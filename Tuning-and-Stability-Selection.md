# Tuning and Stability Selection

IsoGraph provides stability selection (subsample-based, for real data) as the primary
mechanism for choosing edge thresholds on real data.

## Stability Selection

Stability selection is the main IsoGraph workflow for choosing `alpha` on real data when
there is no ground-truth module assignment.

### When to Use It

Use stability selection when:

- you are analyzing real data without ground-truth modules
- you do not know the right partial-correlation threshold in advance
- you want a reproducible way to compare candidate alpha values

### Latent Backend Example

```python
from pathlib import Path

from isograph.evaluation.selection import stability_selection
from isograph.io.artifacts import load_dataset_bundle
from isograph.models.latent import LatentNetworkModel
from isograph.workflow.config import LatentModelConfig

bundle = load_dataset_bundle(Path("benchmarks/datasets/custom/my_cohort_v1"))
model = LatentNetworkModel(LatentModelConfig(n_components=5, alpha=0.05))

result = stability_selection(
    model=model,
    transcript_counts=bundle.matrices["transcript_counts"],
    transcript_table=bundle.feature_tables["transcript"],
    sample_table=bundle.sample_table,
    alpha_grid=[0.005, 0.01, 0.02, 0.05, 0.10],
    n_iterations=50,
    subsample_fraction=0.8,
    stability_threshold=0.6,
    seed=0,
)

print(result.recommended_alpha)
print(result.summary_table())
```

### How to Read the Result

- Lower alpha values usually give denser networks.
- Higher alpha values usually give sparser networks.
- IsoGraph reports the coarsest alpha that still yields at least one stable edge as
  `recommended_alpha`.

## If Tuning Fails

- Reduce `n_iterations` temporarily if you are only smoke-testing the workflow.
- Confirm your bundle contains `transcript_counts`, a transcript table, and aligned sample metadata.
- Confirm the chosen backend can fit the dataset without import or optional-dependency errors.
- For the latent backend with no modules found on a large dataset (> ~1 000 genes), switch
  to the VAE backend — the latent backend's p×p covariance matrix becomes memory-prohibitive
  at scale and module recovery degrades. See [Troubleshooting](Troubleshooting).
