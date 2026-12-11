#!/usr/bin/env python
"""Recompute the manuscript six-model fusion panel using all mutated sites.

Frozen snap10 R/SE responses, alpha=0.5, original rank/tie conventions and
category-preserving paired protein bootstrap. Opus 5 retains public max-R;
in-house medium-R is recomputed on identical coverage as a sensitivity check.
"""
import argparse
import csv
import json
import math
from pathlib import Path

from scipy.stats import pearsonr, spearmanr

import pv2_core as C
import pv2_fusion_baseline as F
import pv2_fusion_opus5_site_max as P
import pv2_fusion_all_sites as A

PAIRS = [("Claude Haiku 4.5", "haiku_med_SE", "haiku_med_R"),
         ("Claude Opus 4.7", "opus47_med_SE", "opus47_med_R"),
         ("GPT-5.5", "gpt55_med_SE", "gpt55_med_R"),
         ("Claude Opus 4.8", "opus48_med_SE", "opus48_med_R"),
         ("GPT-5.6 Sol", "gpt56_med_SE", "gpt56_med_R"),
         ("Claude Opus 5", "opus5_max_SE", "site_opus5_max_R")]


def summarize(model, se_key, r_key, acc):
    rho = {k: C.nested_macro(v) for k, v in acc.items()}
    for rows in acc.values():
        C.check_bootstrap_matches_point_estimate(rows)
    paired = C.matched_delta(se_key, acc["SE"], "fusion@0.5", acc[("F", 0.5)], "matched_shared_coverage")
    max_pair = C.matched_delta(se_key, acc["SE"], "fusion@max", acc["Fmax"], "matched_shared_coverage")
    best = max(F.ALPHAS, key=lambda a: rho[("F", a)])
    return {"model": model, "arm_SE": se_key, "arm_R": r_key,
            "n_common_cells": len(acc["R"]), "n_assays": paired["n_common_assays"],
            "rho_R": rho["R"], "rho_E": rho["E"], "rho_F": rho[("F", 0.5)], "rho_SE": rho["SE"],
            "gain_over_best_component": rho["SE"] - max(rho["R"], rho["E"]),
            "gain_over_fusion": paired["delta"], "rho_F_best_alpha": rho[("F", best)], "best_alpha": best,
            "gain_over_best_fusion": rho["SE"] - rho[("F", best)],
            "rho_F_max_rule": rho["Fmax"], "gain_over_max_rule": max_pair["delta"],
            "max_rule_ci_lo": max_pair["ci_lo"], "max_rule_ci_hi": max_pair["ci_hi"],
            "max_rule_ci_excludes_zero": max_pair["ci_excludes_zero"],
            "fusion_ci_lo": paired["ci_lo"], "fusion_ci_hi": paired["ci_hi"],
            "fusion_ci_excludes_zero": paired["ci_excludes_zero"],
            "n_proteins": paired["n_proteins"], "n_boot": paired["n_boot"],
            "snapshot_time": "2026-09-23T18:55:17-0400"}, rho


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    A.parser_checks()
    cells, meta = C.load_main_episodes(), C.load_assay_meta()
    ev, first, prompt_hashes = {}, {}, {}
    for cell in cells:
        assay, draw = cell.rsplit("_n50_b", 1)
        variants, _ = C.main_truth(assay, draw)
        expected = {f"M{i:02d}": A.mutation_positions(v["id"]) for i, v in enumerate(variants, 1)}
        path = F.PROMPTS / cell / "SE.txt"
        sites = A.parse_evolution_sites(path.read_text(), expected)
        ev[cell] = {mid: sum(math.log((mut + A.EPS) / (wt + A.EPS)) for wt, mut in ps.values())
                    for mid, ps in sites.items()}
        first[cell] = F.evidence_scores(cell)
        assert len(ev[cell]) == 50
        prompt_hashes[str(path.relative_to(C.ROOT))] = A.digest(path)
    site, site_audit = P.public_rankings(meta)
    old_path = C.ROOT / "results/new_stage2/paper_v2_fusion_six_model_public_opus_snap10/fusion_baseline.csv"
    old = {r["model"]: r for r in csv.DictReader(old_path.open())}
    rows, strips, scores, changes, response_hashes = [], [], [], [], {}
    for model, se_key, r_key in PAIRS:
        se = P.frozen_arm_rankings(se_key)
        r = site if r_key == "site_opus5_max_R" else P.frozen_arm_rankings(r_key)
        common = set(se) & set(r) & set(ev)
        acc, counts = P.score_pair(se, r, ev, common)
        legacy, _ = P.score_pair(se, r, first, common)
        assert min(counts) == max(counts) == 50
        assert len(common) == int(old[model]["n_common_cells"])
        for arm, field in [("R", "rho_R"), ("E", "rho_E"), ("SE", "rho_SE"), (("F", 0.5), "rho_F")]:
            assert abs(C.nested_macro(legacy[arm]) - float(old[model][field])) < 1e-12, (model, field)
        row, rho = summarize(model, se_key, r_key, acc)
        rows.append(row)
        for alpha in F.ALPHAS:
            strips.append({"model": model, "alpha": alpha, "rho_F": rho[("F", alpha)],
                           "gain_over_fusion": rho["SE"] - rho[("F", alpha)]})
        changes.append({"model": model, "old_fusion": float(old[model]["rho_F"]),
                        "new_fusion": row["rho_F"], "old_margin": float(old[model]["gain_over_fusion"]),
                        "new_margin": row["gain_over_fusion"]})
        for arm, rr in acc.items():
            scores.extend({**record, "model": model, "arm": str(arm)} for record in rr)
        for mapping in (se, r):
            for cell in common:
                path = C.ROOT / mapping[cell][1]["source_path"]
                response_hashes[str(path.relative_to(C.ROOT))] = A.digest(path)
        print(f"{model}: F={row['rho_F']:.6f}, SE-F={row['gain_over_fusion']:+.6f} "
              f"[{row['fusion_ci_lo']:+.6f}, {row['fusion_ci_hi']:+.6f}]", flush=True)
        if model == "Claude Opus 5":
            medium = P.frozen_arm_rankings("opus5_med_R")
            assert common <= set(medium), "Opus sensitivity panel changed"
            med_acc, _ = P.score_pair(se, medium, ev, common)
            med_row, med_rho = summarize(model, se_key, "opus5_med_R", med_acc)
            opus_rows = [row, med_row]
            opus_strips = [{"r_base": base, "alpha": a, "rho_F": rr[("F", a)]}
                          for base, rr in [("public_max", rho), ("inhouse_medium", med_rho)] for a in F.ALPHAS]
            opus_deltas = [C.matched_delta("public_max_R", acc["R"], "inhouse_medium_R", med_acc["R"], "triple_shared"),
                           C.matched_delta("public_max_F", acc[("F", 0.5)], "inhouse_medium_F", med_acc[("F", 0.5)], "triple_shared")]
            for cell in common:
                path = C.ROOT / medium[cell][1]["source_path"]
                response_hashes[str(path.relative_to(C.ROOT))] = A.digest(path)
    pilot_path = C.ROOT / "results/new_stage2/paper_v2_fusion_all_sites_gpt56_snap10_20260926/fusion_results.csv"
    pilot = next(r for r in csv.DictReader(pilot_path.open()) if r["scope"] == "all_candidates" and r["method"] == "all_sites_sum")
    gpt = next(r for r in rows if r["model"] == "GPT-5.6 Sol")
    for a, b in [("rho_F", "rho_F"), ("gain_over_fusion", "SE_minus_F"), ("fusion_ci_lo", "ci_lo"), ("fusion_ci_hi", "ci_hi")]:
        assert abs(gpt[a] - float(pilot[b])) < 1e-12
    xs = [r["rho_R"] for r in rows]
    correlations = {}
    for key in ["gain_over_fusion", "gain_over_best_fusion", "raw_gain"]:
        ys = [r["rho_SE"] - r["rho_R"] if key == "raw_gain" else r[key] for r in rows]
        correlations[key] = {"pearson": float(pearsonr(xs, ys).statistic), "spearman": float(spearmanr(xs, ys).statistic)}
    args.out.mkdir(parents=True)
    for name, values in [("fusion_baseline.csv", rows), ("fusion_alpha_strip.csv", strips),
                         ("old_vs_new.csv", changes), ("episode_scores.csv", scores),
                         ("opus5_source_sensitivity.csv", opus_rows), ("opus5_alpha_strip.csv", opus_strips),
                         ("opus5_source_deltas.csv", opus_deltas)]:
        A.write_csv(args.out / name, values)
    summary = {"readout": "all mutated sites: sum log((f_mut+1e-9)/(f_wt+1e-9))",
               "alpha_main": 0.5, "alphas": F.ALPHAS, "n_models": 6, "correlations": correlations,
               "n_boot": C.N_BOOT, "seed": C.BOOT_SEED, "snapshot": "paper_v2_analysis_snap10",
               "checks": ["All evolutionary positions validated", "All old panel point estimates reproduced", "GPT-5.6 pilot point estimates and CI reproduced", "Frozen raw rankings match cache", "All 50 candidates retained"],
               "public_audit": site_audit, "source_sha256": {str(Path(p).relative_to(C.ROOT)): A.digest(Path(p)) for p in [__file__, A.__file__, C.__file__, P.__file__, old_path]},
               "prompt_sha256": prompt_hashes, "response_sha256": response_hashes}
    (args.out / "fusion_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(correlations, indent=2), flush=True)


if __name__ == "__main__":
    main()
