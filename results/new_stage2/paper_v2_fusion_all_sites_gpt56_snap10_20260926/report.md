# All-site evolutionary fusion: GPT-5.6 Sol

Medium effort; fixed alpha=0.5; epsilon=1e-9. All-site score is the sum of per-site log((mutant_frequency+epsilon)/(WT_frequency+epsilon)) from the actual SE prompt.

The original evidence-ID tie break, fusion average-tie Spearman, nested-macro aggregation, and protein-cluster bootstrap are retained. 10,000 resamples, seed 20260922; marginal percentile 95% CIs.

| Panel | Readout | Episodes / assays / proteins | Candidate instances | R | Evidence | Fusion | SE | SE−Fusion (95% CI) |
|---|---|---|---:|---:|---:|---:|---:|---|
| all_candidates | first_site | 582 / 195 / 166 | 29100 | 0.3220 | 0.3095 | 0.3847 | 0.4340 | +0.0493 [+0.0289, +0.0691] |
| all_candidates | all_sites_sum | 582 / 195 / 166 | 29100 | 0.3220 | 0.3477 | 0.4046 | 0.4340 | +0.0294 [+0.0105, +0.0475] |
| single_site_candidates | first_site | 539 / 183 / 156 | 23146 | 0.3141 | 0.3362 | 0.3912 | 0.4280 | +0.0368 [+0.0177, +0.0554] |
| single_site_candidates | all_sites_sum | 539 / 183 / 156 | 23146 | 0.3141 | 0.3362 | 0.3912 | 0.4280 | +0.0368 [+0.0177, +0.0554] |
| multi_site_candidates | first_site | 204 / 68 / 65 | 5929 | 0.3843 | 0.1719 | 0.3477 | 0.4475 | +0.0999 [+0.0422, +0.1307] |
| multi_site_candidates | all_sites_sum | 204 / 68 / 65 | 5929 | 0.3843 | 0.2996 | 0.4067 | 0.4475 | +0.0409 [-0.0105, +0.0755] |

Single/multiple-site panels select candidates inside each frozen episode, rerank both components within the selected candidate set, then recompute fixed-weight fusion and Spearman. Episodes with fewer than three candidates or any undefined correlation are excluded jointly. These are restricted-list comparisons, not new LLM calls or assay-level Single/Multi labels. Candidate instances repeat variants across draws; unique assay/variant counts are in fusion_results.csv.

## Fusion change on matched panels

- all_candidates: all-sites fusion − first-site fusion = +0.019900, 95% CI [+0.012571, +0.027842].
- single_site_candidates: all-sites fusion − first-site fusion = +0.000000, 95% CI [+0.000000, +0.000000].
- multi_site_candidates: all-sites fusion − first-site fusion = +0.059005, 95% CI [+0.023806, +0.086728].

## Checks and limits

All prompt evolutionary positions match the complete mutation list. Missing sites fail validation. Single-site readouts and fusion predictions agree exactly between methods. The original full-panel point estimates and CIs are reproduced. Raw R/SE rankings reproduce the cached scores. No parameters were fitted or chosen using fitness labels.

The readout still excludes structure, so this experiment does not establish an information-matched structure/evolution baseline or resolve mutation-localization confounding. No manuscript or previous result files were modified.
