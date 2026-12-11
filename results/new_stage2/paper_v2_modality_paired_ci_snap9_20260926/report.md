# Modality paired confidence intervals

Frozen paper_v2_analysis_snap9: 581 four-arm common episodes, 195 assays, 166 proteins.
10,000 paired protein bootstrap replicates; seed 20260922; percentile 95% marginal CIs.

| Comparison | Estimator | Difference | 95% CI |
|---|---|---:|---|
| SE−S | primary_pg_nested_macro | +0.034867 | [+0.021884, +0.047486] |
| SE−S | legacy_assay_equal_mean | +0.028863 | [+0.013704, +0.043795] |
| SE−E | primary_pg_nested_macro | +0.028379 | [+0.013456, +0.042752] |
| SE−E | legacy_assay_equal_mean | +0.030540 | [+0.019973, +0.041256] |

## Aggregation correction

The old Table 2 script averages draws within each assay, then assays equally. The primary estimator averages assays within protein/function within draw, proteins within function, functions equally, then draws. Updating Table 2 to the primary CIs also requires updating all four point estimates and their differences.

| Condition | Primary rho | Existing Table 2 estimator |
|---|---:|---:|
| R | 0.321763 | 0.316248 |
| S | 0.398632 | 0.400726 |
| E | 0.405120 | 0.399050 |
| SE | 0.433499 | 0.429590 |

Positive SE−S and SE−E intervals support incremental benefit of combining modalities in this model/effort/panel. They do not establish statistical independence, interaction/synergy, generalization across models, or resolve mutation-localization confounding.

All cached scores were checked against raw rankings. Existing manuscript and analysis outputs were not modified.
