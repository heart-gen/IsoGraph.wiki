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

## Choosing the Leiden Resolution

After IsoGraph builds the gene graph it partitions it into modules with the Leiden
algorithm. The `leiden_resolution` parameter controls module granularity: **higher
resolution → more, smaller modules; lower resolution → fewer, larger modules.**

```python
from isograph.workflow.config import VaeModelConfig

cfg = VaeModelConfig(leiden_resolution=5.0)   # default
```

### Why the default is 5.0

`leiden_resolution` defaults to **5.0**. On brain transcriptome graphs, the
connected-components fallback (`leiden_resolution=None`) and low resolutions (~1–2)
collapse the positive graph into one or two giant catch-all modules of ~1,000–3,000
genes. A module that contains a large fraction of all expressed genes is not
biologically specific, and it makes downstream gene-set / GWAS enrichment
**near-tautological** — almost any trait "hits" a module that big.

In the brain-aging benchmark, moving from resolution 2.0 to 5.0 eliminated this
artifact: at 2.0, 61% of the MAGMA-significant IsoGraph modules were ≥900-gene
giants; at 5.0, **no significant module exceeded ~800 genes**, while the real
schizophrenia/bipolar enrichment survived (and additional MDD/AD signal appeared in
modestly-sized, region-specific modules). 5.0 keeps modules interpretable without
over-fragmenting into a long tail of singletons.

### Determinism and the automatic giant-component cap

Two changes make single-run partitioning reproducible and self-correcting, so you rarely need to
hand-tune resolution against giant modules:

- **Deterministic single-run Leiden.** Community detection on a single fit is now edge-weighted and
  seeded, so the same graph and seed always yield the same partition.
- **Data-driven giant-component cap.** IsoGraph caps oversized catch-all modules automatically based
  on the graph, rather than relying on a fixed fraction. The old `leiden_max_giant_frac` knob is
  **deprecated** — it regressed split-half stability — and you should not set it; remove it from any
  existing configs.

### Improving split-half stability and module purity

If modules reproduce poorly across subsamples (low split-half stability) or are diluted by weakly
connected background genes, two opt-in VAE controls help and pair naturally with stability selection:

- **`switch_reliability_source="estimability"`** (with `switch_reliability_weighting=True`) — a
  covariate-free reliability weight that down-weights genes whose switch coordinate is essentially
  sampling noise, a common driver of split-half instability.
- **`grey_min_intra_degree`** — a WGCNA-style grey-module filter that leaves weakly connected genes
  unassigned instead of folding them into modules.

Both are documented in detail in
[Tuning the VAE Backend](Tuning-the-VAE-Backend#opt-in-stabilizers-and-reliability-controls).

### Running a biology-driven resolution sweep

There is no universally correct resolution — the right value depends on the
granularity of the biology you want to resolve. Tune it per dataset with a sweep:

1. **Fit the embedding once.** The resolution only affects the post-embedding Leiden
   step, so a sweep is cheap — re-run community detection on the saved graph; no VAE
   re-fit is needed.
2. **Partition at several resolutions**, e.g. `1, 2, 5, 10`, writing each to its own
   output so they sit side by side.
3. **Pick the resolution whose modules best recover structure you can validate
   independently**, judged by:
   - **Known biology** — recovery of curated pathway / protein-complex membership
     (e.g. GO term or Reactome overlap enrichment).
   - **Trait / GWAS enrichment** — modules that are enriched for trait-associated
     genes (MAGMA gene-set analysis) *and* are small enough that the enrichment is
     specific rather than driven by a giant module.
   - **Cross-cohort reproducibility** — modules that reproduce across independent
     cohorts (gene-overlap / Jaccard of matched modules).
   - **Module-size distribution** — avoid one giant module *and* avoid a long tail of
     singletons; a healthy distribution sits between those extremes.

In the brain-aging benchmark the standard pipeline exposes this as a CLI override —
the default and the canonical value both write the canonical module set, while any
other value writes to a resolution-suffixed sibling directory so a sweep never
clobbers the production modules:

```bash
# canonical production modules (resolution 5.0) -> .../_m/isograph_vae/
python -m isograph_benchmark.real_data.run_models gtex-aging

# sweep point at resolution 2.0 -> side-by-side .../_m/isograph_vae_res2/
python -m isograph_benchmark.real_data.run_models gtex-aging --leiden-resolution 2.0
```

## If Tuning Fails

- Reduce `n_iterations` temporarily if you are only smoke-testing the workflow.
- Confirm your bundle contains `transcript_counts`, a transcript table, and aligned sample metadata.
- Confirm the chosen backend can fit the dataset without import or optional-dependency errors.
- For the latent backend with no modules found on a large dataset (> ~1 000 genes), switch
  to the VAE backend — the latent backend's p×p covariance matrix becomes memory-prohibitive
  at scale and module recovery degrades. See [Troubleshooting](Troubleshooting).
