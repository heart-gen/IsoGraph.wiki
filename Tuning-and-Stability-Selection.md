# Tuning and Stability Selection

IsoGraph provides two complementary mechanisms for choosing edge thresholds:
**stability selection** (subsample-based, for real data) and **auto percentile alpha**
(data-adaptive, for FA-based backends at scale).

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

## Auto Percentile Alpha (GPU-Latent)

The GPU-latent backend supports a data-adaptive threshold via `alpha_percentile`. Instead
of a fixed numeric threshold, the model computes the Nth percentile of absolute
partial-correlation values across all gene pairs and uses that as the cutoff.

This is particularly useful at high p/n ratios (e.g. 6 000–12 000 genes with 240 samples)
where FA partial correlations are structurally small and a fixed threshold gives zero edges.

```yaml
gpu_latent:
  alpha: 0.03            # fallback if alpha_percentile is None
  alpha_percentile: 95.0 # threshold = 95th percentile of |partial_corr|; keeps top 5%
```

Use `alpha_percentile: 95.0` as a starting point. The computed threshold and the chosen
percentile are both recorded in `calibration["alpha_threshold"]` and
`calibration["alpha_percentile"]` for auditing.

## If Tuning Fails

- Reduce `n_iterations` temporarily if you are only smoke-testing the workflow.
- Confirm your bundle contains `transcript_counts`, a transcript table, and aligned sample metadata.
- Confirm the chosen backend can fit the dataset without import or optional-dependency errors.
- For GPU-latent with no modules found, switch to `alpha_percentile` mode — see Troubleshooting.
