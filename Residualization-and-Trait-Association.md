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

The **residuals ε** replace the original switch scores *in the matrix the model embeds*.
This removes systematic variation caused by RNA quality, degradation, or processing
differences so the downstream network reflects biology rather than batch effects.

### Why it matters

Without residualization, modules may be driven by technical variables (e.g. samples with
low RIN cluster together regardless of diagnosis). With residualization, the covariance
structure in the switch-coordinate matrix reflects genuine co-expression patterns.

### Residualization is a *discovery-only* knob

This is the most important thing to understand about residualization in IsoGraph. It changed
after 0.1.4, and it applies to the **`vae` backend** (the default).

| Stage | Matrix used |
|---|---|
| VAE embedding + Leiden clustering (module discovery) | **residualized** |
| `feature_scores.parquet` | **raw** (pre-residualization) |
| Module eigengenes → `traits.parquet` | **raw** (derived from `feature_scores`) |

> ⚠️ **Backend-specific.** The `baseline`, `graph`, `latent`, and `wgcna` backends were not
> changed: they still persist the **residualized** matrix in `feature_scores`, and they do
> not emit `residualization_qc`. On those backends, a downstream model that adjusts for the
> same covariates *will* double-adjust them. Check which backend you ran before building a
> covariate-adjusted downstream model.

Residualization shapes *which genes group into which modules*. It does **not** propagate
into the persisted per-gene scores. Module discovery is unchanged for a fixed covariate set —
the clustering input is identical to before — but everything downstream of `feature_scores`
now sees raw values.

**Why:** covariates should enter inference exactly once. Previously `feature_scores` held
the residualized matrix, so a downstream model that adjusted for the same covariates
regressed them out twice. Now the single inference adjustment is the one *you* apply in your
own downstream model.

**What this means in practice:**

- The built-in `traits.parquet` test is **not** covariate-adjusted. It is a Pearson/Welch
  test on the raw eigengene. Treat it as a screen, not as your final inference.
- For publication-grade trait inference, build the eigengene from `feature_scores.parquet`
  and fit your own model with the covariates in it (e.g. `eigengene ~ Dx + RIN + PMI + …`).
- Do not "pre-clean" `feature_scores` by residualizing it yourself *and* also putting the
  same covariates in your downstream model — that reintroduces the double adjustment.

### Checking that residualization did something: `residualization_qc`

On real data you cannot measure module recovery, so the residualization step is otherwise
invisible. `FitArtifacts.residualization_qc` makes it observable. It is populated by the
`vae` backend whenever at least one covariate resolves (it is `None` otherwise, and on all
other backends), and is available from the Python API — it is **not** written to disk by
`isograph fit`:

```python
artifacts = model.fit(bundle)
qc = artifacts.residualization_qc
qc.head()
```

| Column | Meaning |
|---|---|
| `var_before`, `var_after` | Per-feature variance before and after residualization |
| `var_retained_frac` | `var_after / var_before` — how much signal survived |
| `confound_r2_before` | Fraction of the feature's variance explained by the covariate axis, before |
| `confound_r2_after` | The same, after — should be ≈ 0 |

Identifier columns (`feature_id`, `gene_id`, `feature_type`) are joined on when available.

**How to read it:**

```python
qc["confound_r2_after"].max()        # ~0 → covariates were successfully removed
qc["var_retained_frac"].median()     # the collateral cost of removing them
```

- `confound_r2_after` well above 0 means the residualization did not take — usually a
  covariate name that did not resolve (check for warnings, below).
- A very low `var_retained_frac` (say, median < 0.2) means your covariates are absorbing most
  of the biological signal too. That is a sign the covariate is collinear with your trait of
  interest — reconsider whether it belongs in `residualize_covariates`.
- A high `confound_r2_before` confirms the covariate was worth regressing out in the first
  place. If it was already ≈ 0, the covariate was doing nothing.

### How to configure it

The `residualize_covariates` field in any backend config accepts a list of column names
from the sample table. Columns that are absent from the sample table are skipped with a
`RuntimeWarning` rather than raising — see [When a covariate does not
resolve](#when-a-covariate-does-not-resolve).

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

### When a covariate does not resolve

A name in `residualize_covariates` is dropped from the design matrix, with a
`RuntimeWarning`, in two cases:

| Case | Warning |
|---|---|
| The column is not in the sample table | `residualize_covariates not found in sample_table and ignored: [...]` |
| The column exists but is constant (a numeric column with zero range, or a categorical with one level) | `residualize_covariates dropped as constant (no variance to regress out): [...]` |

Neither raises. A constant covariate has no variance to regress out, so including it would
only add a rank-deficient column to the design.

These warnings are the first thing to check when `residualization_qc` shows a
`confound_r2_after` that is not near zero. To make them fail loudly in a pipeline:

```python
import warnings
warnings.simplefilter("error", RuntimeWarning)
```

If **none** of the listed columns resolve, the design reduces to an intercept, the switch
coordinates pass through unchanged, and `residualization_qc` is left as `None`. For pilot
runs or data without quality metrics, an empty list is valid and warning-free:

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

> **The eigengene is built from raw `feature_scores`, so this test is not covariate-adjusted**
> even when `residualize_covariates` is set. See [Residualization is a *discovery-only*
> knob](#residualization-is-a-discovery-only-knob). Treat `traits.parquet` as a screen and
> run your own adjusted model for final inference.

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

You can, but it no longer works as a check that residualization succeeded. Because
`feature_scores` holds raw values, the eigengene fed to the trait test is *not*
residualized — so `PMI` in `trait_columns` will still show whatever association it had in
the raw data, even when `PMI` is in `residualize_covariates`. Use
[`residualization_qc`](#checking-that-residualization-did-something-residualization_qc) to
verify residualization worked; `confound_r2_after ≈ 0` is the check.

(Before this change, `feature_scores` was residualized and a near-1 p-value here was the
recommended check. That advice no longer holds.)

**My sample table has `sex` not `Sex` — will it work?**

Column names are case-sensitive. Use the exact column name from your table, or rename the
column before bundling.

**I have a continuous disease score instead of a binary `Dx` — can I use it?**

Yes. Any float column uses Pearson correlation automatically. Rename your column
(or add it alongside `Dx`) and include it in `trait_columns`.
