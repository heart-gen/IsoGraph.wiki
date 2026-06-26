# Residualization and Trait Association

Every IsoGraph backend performs two sample-metadata-driven steps before and after network
inference. Understanding both is essential for getting meaningful results on real cohort data.

---

## Residualization — Removing Technical Noise

### What it does

Before fitting the network model, IsoGraph computes a **switch-coordinate matrix** for
each gene (a 1-D projection capturing isoform switching across samples). Residualization
then regresses out the influence of technical covariates from these gene-level coordinates
using ordinary least squares:

```
switch_score_gene_i = β₀ + β₁·RIN + β₂·PMI + β₃·mito_rate + β₄·pct_assigned + ε
```

The **residuals ε** replace the original switch scores. This removes systematic variation
caused by RNA quality, degradation, or processing differences so the downstream network
reflects biology rather than batch effects.

### Why it matters

Without residualization, modules may be driven by technical variables (e.g. samples with
low RIN cluster together regardless of diagnosis). With residualization, the covariance
structure in the switch-coordinate matrix reflects genuine co-expression patterns.

### How to configure it

The `residualize_covariates` field in any backend config accepts a list of column names
from the sample table. Columns that are absent from the sample table are silently skipped —
there is no error.

**Python:**

```python
from isograph.workflow.config import VaeModelConfig

config = VaeModelConfig(
    residualize_covariates=["RIN", "PMI", "mito_mapping_rate", "percent_assigned"],
)
```

**YAML (benchmark config):**

```yaml
vae:
  residualize_covariates:
    - RIN
    - PMI
    - mito_mapping_rate
    - percent_assigned
```

### Choosing which covariates to include

| Covariate | Include when | Notes |
|---|---|---|
| `RIN` | Brain or other degradation-prone tissue | Captures RNA quality differences |
| `PMI` | Post-mortem brain tissue | Captures degradation from time of death |
| `mito_mapping_rate` | Any single-cell or bulk RNA-seq | High mito rate → poor cell quality |
| `percent_assigned` | Any RNA-seq | Mapping efficiency differences |
| `ancestry_PC1`, `ancestry_PC2`, … | Multi-ancestry cohorts | Genetic ancestry confounding |
| `batch` | Multi-batch library prep | Library or sequencing batch effects |
| `Sex` | When sex is a confounder, not a trait of interest | Do not include if you want sex-associated modules |

**Do not residualize biological variables of interest.** If `Dx` (diagnosis) is your
primary trait, do not include it in `residualize_covariates` — this would remove the
very signal you are trying to detect.

### What happens when no covariates are present

If none of the listed columns exist in the sample table, the residualization step is
skipped silently and the raw switch coordinates are used. For pilot runs or data without
quality metrics, an empty list is valid:

```python
config = VaeModelConfig(residualize_covariates=[])
```

### Composition-level residualization: `residualize_composition`

By default, covariates are regressed out of the **collapsed switch score** (the 1-D coordinate)
*after* it is computed. With `residualize_composition=True`, the same covariates are instead
regressed out of each gene's **CLR composition** *before* the switch PC1 is derived. This is robust
to confounds that rotate a gene's per-gene principal axis — most notably RNA 3′ degradation, which
can change *which* isoform-usage direction dominates rather than just shifting the score along a
fixed axis. Default is `False`, which preserves the original behavior.

```python
config = VaeModelConfig(
    residualize_covariates=["RIN", "PMI"],
    residualize_composition=True,   # regress before the per-gene switch axis is fixed
)
```

For degradation that makes a gene's switch coordinate untrustworthy altogether (rather than merely
biased), see the complementary **switch-reliability weighting** controls
(`switch_reliability_weighting`, `degradation_covariate`, and the covariate-free `"estimability"`
source) documented in [Tuning the VAE Backend](Tuning-the-VAE-Backend#opt-in-stabilizers-and-reliability-controls).

---

## Trait Association — Testing Modules Against Biology

### What it does

After module detection, IsoGraph computes a per-module **eigengene** (the mean of all
gene switch scores within the module across samples) and tests it against each column in
`trait_columns`.

| Column type | Test | Output |
|---|---|---|
| `Dx` (string: `"SCZD"` vs `"Control"`) | Welch t-test (unequal variances) | `effect` = mean difference SCZD − Control; `pvalue` |
| `Age` (float) | Pearson correlation | `effect` = correlation coefficient r; `pvalue` |
| Any other float column | Pearson correlation | `effect` = r; `pvalue` |

Results are written to `traits.parquet` (one row per module × trait combination).

### How to configure it

```python
from isograph.workflow.config import VaeModelConfig

config = VaeModelConfig(
    trait_columns=["Dx", "Age"],
)
```

To add additional traits, just extend the list — any float column uses Pearson correlation,
and any string column with values `"SCZD"` / `"Control"` uses the t-test:

```python
config = VaeModelConfig(
    trait_columns=["Dx", "Age", "PMI", "Sex"],
)
```

### What appears in `traits.parquet`

```
module_id   trait   effect     pvalue
M000        Dx      0.412      0.003
M000        Age     0.187      0.041
M001        Dx     -0.231      0.109
M001        Age    -0.044      0.612
```

- **`effect`** for `Dx`: positive means the module eigengene is higher in SCZD than Control.
- **`effect`** for `Age`: positive means older samples have higher eigengene values.
- **`pvalue`**: uncorrected p-value. Apply FDR correction (e.g. Benjamini-Hochberg) in
  downstream analysis for multiple-testing control.

### What happens when no trait columns are present

If none of the columns in `trait_columns` exist in the sample table, `traits.parquet` is
written as an empty table with the correct schema. This is not an error.

---

## Per-Fixture Config Overrides

If you are running the benchmark runner against multiple fixtures, you can specify different
residualization and trait lists per fixture:

```yaml
fixture_vae_overrides:
  real_caudate_aa_v1:
    residualize_covariates:
      - RIN
      - PMI
      - ancestry_PC1
      - ancestry_PC2
    trait_columns:
      - Dx
      - Age
      - PMI
```

---

## Common Questions

**Should I include `PMI` in both residualization and trait association?**

You can. If `PMI` is in `residualize_covariates`, the switch scores no longer correlate
with PMI — so `PMI` in `trait_columns` will yield near-zero effects. Include it in trait
association only if you want to verify that residualization worked (it should give
p-values near 1 after residualization).

**My sample table has `sex` not `Sex` — will it work?**

Column names are case-sensitive. Use the exact column name from your table, or rename the
column before bundling.

**I have a continuous disease score instead of a binary `Dx` — can I use it?**

Yes. Any float column uses Pearson correlation automatically. Rename your column
(or add it alongside `Dx`) and include it in `trait_columns`.
