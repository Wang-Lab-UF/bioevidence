#!/usr/bin/env python
"""Offline reproduction of the final all-site fusion and modality results.

Only bundled CSV/JSON inputs are read. Rebuilds evolutionary scores from
per-site frequencies and predictions from candidate rankings, then verifies
paper tables. --bootstrap also recomputes the reported paired confidence
intervals (10,000 protein-cluster resamples, seed 20260922).
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import json
import math
from pathlib import Path

from scipy.stats import pearsonr, spearmanr
import pv2_core as C
from src import prompt as pg_prompt

RESULTS = C.ROOT / "results/new_stage2"
CL = RESULTS / "paper_v2_candidate_level"
PANEL = RESULTS / "paper_v2_fusion_all_sites_panel_snap10_20260926"
MODALITY = RESULTS / "paper_v2_modality_paired_ci_snap9_20260926"
DEPTH = RESULTS / "paper_v2_fusion_all_sites_gpt56_snap10_20260926"
ALPHAS = (0.25, 0.5, 0.75)


def csv_rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as f:
        return list(csv.DictReader(f))


def load_inputs():
    candidates = {}
    for r in csv_rows(CL / "candidates.csv.gz"):
        key = (r["cell"], r["candidate"])
        assert key not in candidates, ("duplicate candidate", key)
        candidates[key] = {**r, "fitness": float(r["fitness"]), "n_sites": int(r["n_sites"]),
                           "s_evidence": float(r["s_evidence"]),
                           "s_evidence_first_site": float(r["s_evidence_first_site"])}
    terms, positions = collections.defaultdict(list), collections.defaultdict(list)
    for r in csv_rows(CL / "evolution_sites.csv.gz"):
        key = (r["cell"], r["candidate"])
        assert key in candidates
        position = int(r["position"])
        assert position not in positions[key], ("duplicate site", key, position)
        wt, mut = float(r["wt_frequency"]), float(r["mutant_frequency"])
        assert all(math.isfinite(v) and 0 <= v <= 1 for v in (wt, mut))
        positions[key].append(position)
        terms[key].append(math.log((mut + 1e-9) / (wt + 1e-9)))
    assert set(terms) == set(candidates)
    for key, r in candidates.items():
        expected = [int(m[1:-1]) for m in r["variant"].split(":")]
        assert len(terms[key]) == r["n_sites"] == len(expected)
        assert set(positions[key]) == set(expected)
        assert abs(sum(terms[key]) - r["s_evidence"]) < 1e-12
        assert abs(terms[key][0] - r["s_evidence_first_site"]) < 1e-12
        # Use independently reconstructed scores, not the precomputed columns.
        r["s_evidence"] = sum(terms[key])
        r["s_evidence_first_site"] = terms[key][0]
    rankings = collections.defaultdict(dict)
    for path in (CL / "rankings.csv.gz", CL / "public_opus5_rankings.csv.gz"):
        for r in csv_rows(path):
            key = (r["arm"], r["cell"])
            assert r["candidate"] not in rankings[key], ("duplicate rank", key)
            rankings[key][r["candidate"]] = int(r["rank"])
    expected_ids = {f"M{i:02d}" for i in range(1, 51)}
    for key, ranking in rankings.items():
        assert set(ranking) == expected_ids and set(ranking.values()) == set(range(1, 51)), key
    info = {}
    for r in csv_rows(RESULTS / "paper_v2_analysis_snap10/exp_3_1/episode_scores.csv"):
        row = {k: r[k] for k in ("cell", "assay", "uniprot", "function")}
        row["draw"] = int(r["draw"])
        if r["cell"] in info:
            assert info[r["cell"]] == row
        info[r["cell"]] = row
    print(f"Validated {len(candidates)} candidates and {sum(map(len, terms.values()))} evolutionary sites.", flush=True)
    return candidates, rankings, info


def pair_scores(inputs, se_key, r_key, scope="all_candidates", readout="s_evidence", cells=None):
    candidates, rankings, info = inputs
    common = {c for a, c in rankings if a == se_key} & {c for a, c in rankings if a == r_key}
    if cells is not None:
        common &= set(cells)
    acc = {k: [] for k in ("R", "E", "SE", "Fmax", "F0.25", "F0.5", "F0.75")}
    selected = {}
    for cell in sorted(common):
        keep = [mid for mid in sorted(rankings[(r_key, cell)])
                if scope == "all_candidates"
                or (scope == "single_site_candidates" and candidates[(cell, mid)]["n_sites"] == 1)
                or (scope == "multi_site_candidates" and candidates[(cell, mid)]["n_sites"] >= 2)]
        if len(keep) < 3:
            continue
        poses = {}
        for cond, arm in (("R", r_key), ("SE", se_key)):
            ordered = sorted(keep, key=lambda mid: rankings[(arm, cell)][mid])
            poses[cond] = {mid: i + 1 for i, mid in enumerate(ordered)}
        ordered = sorted(keep, key=lambda mid: (-candidates[(cell, mid)][readout], mid))
        poses["E"] = {mid: i + 1 for i, mid in enumerate(ordered)}
        scores = {cond: [-poses[cond][mid] for mid in keep] for cond in ("R", "SE", "E")}
        for alpha in ALPHAS:
            scores[f"F{alpha}"] = [-(alpha * poses["R"][mid] + (1-alpha) * poses["E"][mid]) for mid in keep]
        scores["Fmax"] = [-max(poses["R"][mid], poses["E"][mid]) for mid in keep]
        truth = [candidates[(cell, mid)]["fitness"] for mid in keep]
        for cond, values in scores.items():
            acc[cond].append({**info[cell], "spearman": pg_prompt.spearman(values, truth)})
        selected[cell] = keep
    return acc, selected


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bootstrap", action="store_true", help="Recompute and verify reported paired CIs")
    ap.add_argument("--tol", type=float, default=1e-12)
    ap.add_argument("--out", type=Path, default=Path("reproduced/offline_verification.json"))
    args = ap.parse_args()
    inputs = load_inputs()
    candidates, rankings, info = inputs
    checked, intervals, largest = 0, [], 0.0

    def close(actual, expected, label):
        nonlocal checked, largest
        gap = abs(float(actual) - float(expected))
        if not math.isfinite(gap) or gap > args.tol:
            raise AssertionError(f"{label}: {actual} != {expected} (gap {gap})")
        largest = max(largest, gap)
        checked += 1

    def interval(hi, lo, target, label, keys=("fusion_ci_lo", "fusion_ci_hi")):
        if not args.bootstrap:
            return
        result = C.matched_delta("hi", hi, "lo", lo, label)
        close(result["ci_lo"], target[keys[0]], label + " lower CI")
        close(result["ci_hi"], target[keys[1]], label + " upper CI")
        intervals.append({"comparison": label, **result})
        print(f"  {label}: {result['delta']:+.6f} [{result['ci_lo']:+.6f}, {result['ci_hi']:+.6f}]", flush=True)

    table = csv_rows(PANEL / "fusion_baseline.csv")
    strip = csv_rows(PANEL / "fusion_alpha_strip.csv")
    xs, ys, ybest, raw = [], [], [], []
    cached = {}
    for ref in table:
        name = ref["model"]
        acc, selected = pair_scores(inputs, ref["arm_SE"], ref["arm_R"])
        cached[name] = (acc, selected)
        rho = {a: C.nested_macro(rr) for a, rr in acc.items()}
        for a, key in (("R", "rho_R"), ("E", "rho_E"), ("SE", "rho_SE"), ("F0.5", "rho_F"), ("Fmax", "rho_F_max_rule")):
            close(rho[a], ref[key], name + " " + key)
        close(len(selected), ref["n_common_cells"], name + " episodes")
        close(len({r['assay'] for r in acc['R']}), ref['n_assays'], name + ' assays')
        close(len({r['uniprot'] for r in acc['R']}), ref['n_proteins'], name + ' proteins')
        assert all(len(v) == 50 for v in selected.values())
        best = max(ALPHAS, key=lambda a: rho[f"F{a}"])
        close(best, ref["best_alpha"], name + " best alpha")
        for field, actual in (("gain_over_fusion", rho["SE"]-rho["F0.5"]),
                              ("gain_over_best_fusion", rho["SE"]-rho[f"F{best}"]),
                              ("gain_over_best_component", rho["SE"]-max(rho["R"], rho["E"]))):
            close(actual, ref[field], name + " " + field)
        for rr in strip:
            if rr["model"] == name:
                close(rho[f"F{float(rr['alpha'])}"], rr["rho_F"], name + " weight strip")
        print(f"{name}: n={len(selected)} F={rho['F0.5']:.6f}, SE-F={rho['SE']-rho['F0.5']:+.6f}", flush=True)
        interval(acc["SE"], acc["F0.5"], ref, name + " SE-F")
        xs.append(rho["R"]); ys.append(rho["SE"]-rho["F0.5"])
        ybest.append(rho["SE"]-rho[f"F{best}"]); raw.append(rho["SE"]-rho["R"])
    correlations = json.loads((PANEL / "fusion_summary.json").read_text())["correlations"]
    for key, vals in (("gain_over_fusion", ys), ("gain_over_best_fusion", ybest), ("raw_gain", raw)):
        close(pearsonr(xs, vals).statistic, correlations[key]["pearson"], key + " Pearson")
        close(spearmanr(xs, vals).statistic, correlations[key]["spearman"], key + " Spearman")

    # Opus source sensitivity stays on the same 532 episodes.
    public_acc, public_cells = cached["Claude Opus 5"]
    medium_acc, medium_cells = pair_scores(inputs, "opus5_max_SE", "opus5_med_R", cells=public_cells)
    assert set(medium_cells) == set(public_cells)
    med_ref = next(r for r in csv_rows(PANEL / "opus5_source_sensitivity.csv") if r["arm_R"] == "opus5_med_R")
    for a, key in (("R", "rho_R"), ("E", "rho_E"), ("SE", "rho_SE"), ("F0.5", "rho_F")):
        close(C.nested_macro(medium_acc[a]), med_ref[key], "Opus medium " + a)
    interval(medium_acc["SE"], medium_acc["F0.5"], med_ref, "Opus medium-R SE-F")
    for r in csv_rows(PANEL / "opus5_alpha_strip.csv"):
        acc = public_acc if r["r_base"] == "public_max" else medium_acc
        close(C.nested_macro(acc[f"F{float(r['alpha'])}"]), r["rho_F"], "Opus source alpha")
    for r, arm in zip(csv_rows(PANEL / "opus5_source_deltas.csv"), ("R", "F0.5")):
        close(C.nested_macro(public_acc[arm])-C.nested_macro(medium_acc[arm]), r["delta"], "Opus source difference")
        interval(public_acc[arm], medium_acc[arm], r, "Opus source " + arm, ("ci_lo", "ci_hi"))

    # Mutation-depth panels: reconstruct candidates, ranks, counts and scores.
    depth_cache = {}
    for ref in csv_rows(DEPTH / "fusion_results.csv"):
        scope, method = ref["scope"], ref["method"]
        readout = "s_evidence" if method == "all_sites_sum" else "s_evidence_first_site"
        acc, selected = pair_scores(inputs, "gpt56_med_SE", "gpt56_med_R", scope, readout)
        depth_cache[(scope, method)] = acc
        close(len(selected), ref["n_episodes"], scope + " episodes")
        close(sum(map(len, selected.values())), ref["n_candidate_instances"], scope + " candidates")
        unique = {(info[cell]["assay"], candidates[(cell, mid)]["variant"]) for cell, mids in selected.items() for mid in mids}
        close(len(unique), ref["n_unique_assay_variants"], scope + " unique variants")
        for a, key in (("R", "rho_R"), ("E", "rho_E_ro"), ("SE", "rho_SE"), ("F0.5", "rho_F")):
            close(C.nested_macro(acc[a]), ref[key], scope + " " + method + " " + a)
        if method == "all_sites_sum" and scope != "all_candidates":
            interval(acc["SE"], acc["F0.5"], ref, "GPT-5.6 " + scope, ("ci_lo", "ci_hi"))
    change = next(r for r in csv_rows(DEPTH / "paired_comparisons.csv")
                  if r["scope"] == "all_candidates" and r["comparison"] == "F_change")
    interval(depth_cache[("all_candidates", "all_sites_sum")]["F0.5"],
             depth_cache[("all_candidates", "first_site")]["F0.5"], change,
             "GPT-5.6 all-sites minus first-site fusion", ("ci_lo", "ci_hi"))

    # Modality scores reconstructed from the compact R/S/E/SE rankings.
    arms = {cond: "gpt56_med_" + cond for cond in ("R", "S", "E", "SE")}
    common = set.intersection(*({c for a, c in rankings if a == arm} for arm in arms.values()))
    modal = {cond: [] for cond in arms}
    for cell in sorted(common):
        ids = sorted(rankings[(arms["R"], cell)])
        truth = [candidates[(cell, mid)]["fitness"] for mid in ids]
        for cond, arm in arms.items():
            rho = pg_prompt.spearman([-rankings[(arm, cell)][mid] for mid in ids], truth)
            modal[cond].append({**info[cell], "spearman": rho})
    for ref in csv_rows(MODALITY / "point_estimates.csv"):
        cond = ref["condition"]
        close(C.nested_macro(modal[cond]), ref["rho_primary"], "modality " + cond)
        close(C.nested_macro(modal[cond])-C.nested_macro(modal['R']), ref['delta_vs_R_primary'], 'modality delta '+cond)
        close(len(common), ref["n_episodes"], "modality common episodes")
        close(len({r['assay'] for r in modal[cond]}), ref['n_assays'], 'modality assays')
        close(len({r['uniprot'] for r in modal[cond]}), ref['n_proteins'], 'modality proteins')
    for ref in csv_rows(MODALITY / "paired_comparisons.csv"):
        if ref["estimator"] == "primary_pg_nested_macro":
            interval(modal["SE"], modal[ref["arm_lo"]], ref,
                     "modality SE-" + ref["arm_lo"], ("ci_lo", "ci_hi"))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps({"checks": checked, "max_absolute_error": largest,
                                    "tolerance": args.tol, "bootstrap_recomputed": args.bootstrap,
                                    "intervals": intervals, "correlations": correlations,
                                    "modality_common_episodes": len(common),
                                    "input_scope": "Only bundled compact CSV/JSON files; no raw model responses or prompts"}, indent=2) + "\n")
    print(f"PASS: {checked} comparisons, maximum error {largest:.3g}; {len(intervals)} paired CIs checked. Wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
