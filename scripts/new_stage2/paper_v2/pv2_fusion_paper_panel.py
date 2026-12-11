#!/usr/bin/env python
"""Historical FIRST-SITE panel exporter. The current paper uses pv2_fusion_all_sites_panel.py; offline reproduction uses pv2_reproduce_updated.py.

Export the manuscript's six-model fusion panel from frozen analyses.

Five models use in-house, effort-matched R/SE pairs.  Claude Opus 5 instead
uses the public PG-LLM max-effort R ranking so that its R component matches the
max-effort SE arm.  The in-house medium-R result is retained only in the
separate R-source sensitivity artifact.
"""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT / "results/new_stage2/paper_v2_fusion_baseline_snap10"
PUBLIC = ROOT / "results/new_stage2/paper_v2_fusion_opus5_site_max_snap10"
OUT = ROOT / "results/new_stage2/paper_v2_fusion_six_model_public_opus_snap10"
INHOUSE_MODELS = (
    "Claude Haiku 4.5", "Claude Opus 4.7", "GPT-5.5",
    "Claude Opus 4.8", "GPT-5.6 Sol",
)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    base_path = SOURCE / "fusion_baseline.csv"
    with base_path.open(newline="") as fh:
        reader = csv.DictReader(fh); fields = reader.fieldnames
        rows = [r for r in reader if r["model"] in INHOUSE_MODELS]
    assert {r["model"] for r in rows} == set(INHOUSE_MODELS)

    public_path = PUBLIC / "fusion_opus5_site_max.csv"
    public = next(r for r in csv.DictReader(public_path.open())
                  if r["analysis"] == "own-SE vs public-max-R")
    opus = {
        "model": "Claude Opus 5", "arm_SE": "opus5_max_SE",
        "arm_R": "site_opus5_max_R", "n_common_cells": public["n_common_cells"],
        "n_assays": public["n_assays"], "rho_R": public["rho_R"],
        "rho_E": public["rho_E"], "rho_F": public["rho_F_alpha_050"],
        "rho_SE": public["rho_SE"],
        "gain_over_best_component": str(float(public["rho_SE"]) -
                                         max(float(public["rho_R"]), float(public["rho_E"]))),
        "gain_over_fusion": public["gain_SE_over_F_alpha_050"],
        "rho_F_best_alpha": public["rho_F_best_alpha"],
        "best_alpha": public["best_alpha"],
        "gain_over_best_fusion": public["gain_SE_over_best_F"],
        "rho_F_max_rule": public["rho_F_max_rule"],
        "gain_over_max_rule": public["gain_SE_over_F_max_rule"],
        "max_rule_ci_lo": public["max_rule_ci_lo"],
        "max_rule_ci_hi": public["max_rule_ci_hi"],
        "max_rule_ci_excludes_zero": public["max_rule_ci_excludes_zero"],
        "fusion_ci_lo": public["fusion_ci_lo"], "fusion_ci_hi": public["fusion_ci_hi"],
        "fusion_ci_excludes_zero": public["fusion_ci_excludes_zero"],
        "n_proteins": public["n_proteins"], "n_boot": "10000",
        "snapshot_time": "2026-09-23T18:55:17-0400",
    }
    rows.append(opus)
    with (OUT / "fusion_baseline.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields); writer.writeheader(); writer.writerows(rows)

    strip_path = SOURCE / "fusion_alpha_strip.csv"
    with strip_path.open(newline="") as fh:
        reader = csv.DictReader(fh); strip_fields = reader.fieldnames
        strips = [r for r in reader if r["model"] in INHOUSE_MODELS]
    for alpha, suffix in ((0.25, "025"), (0.5, "050"), (0.75, "075")):
        strips.append({"model": "Claude Opus 5", "alpha": alpha,
                       "rho_F": public[f"rho_F_alpha_{suffix}"],
                       "gain_over_fusion": str(float(public["rho_SE"]) -
                                                float(public[f"rho_F_alpha_{suffix}"]))})
    with (OUT / "fusion_alpha_strip.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=strip_fields); writer.writeheader(); writer.writerows(strips)

    hashes = {"inhouse_fusion_baseline.csv": hashlib.sha256(base_path.read_bytes()).hexdigest(),
              "inhouse_fusion_alpha_strip.csv": hashlib.sha256(strip_path.read_bytes()).hexdigest(),
              "public_opus5.csv": hashlib.sha256(public_path.read_bytes()).hexdigest()}
    summary = json.loads((SOURCE / "fusion_summary.json").read_text())
    xs = [float(r["rho_R"]) for r in rows]
    for field, suffix in (("gain_over_fusion", ""),
                          ("gain_over_best_fusion", "_best_alpha")):
        ys = [float(r[field]) for r in rows]
        summary["pearson_gain_vs_capability" + suffix] = float(pearsonr(xs, ys).statistic)
        summary["spearman_gain_vs_capability" + suffix] = float(spearmanr(xs, ys).statistic)
    summary.update(n_models=len(rows), models=[r["model"] for r in rows],
                   snapshot_dir="results/new_stage2/paper_v2_analysis_snap10",
                   bootstrap_estimator="category-preserving paired protein bootstrap",
                   source_dir=str(SOURCE.relative_to(ROOT)), source_sha256=hashes,
                   panel_note="Five in-house R pairs plus public max-R for Opus 5; correlations recomputed.")
    (OUT / "fusion_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: v for k, v in summary.items()
                      if k == "n_models" or "capability" in k}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
