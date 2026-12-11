#!/usr/bin/env python
"""Audit first-site vs all-site evolutionary fusion for GPT-5.6 Sol.

Uses frozen medium-effort R/SE responses, fixed alpha=0.5, the original
epsilon/tie conventions, nested-macro scoring, and protein-cluster bootstrap.
Single/multiple-site subsets are defined per candidate within each episode;
component ranks and fusion are recomputed within the subset before scoring.
No manuscript, published analysis, model response, or original parser is edited.
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import math
import re
from pathlib import Path

import pv2_core as C
import pv2_fusion_baseline as F
from pv2_readout_baseline import CAND, EPS, parse_blocks
from src import prompt as pg_prompt

POSITION = re.compile(r"^\s*Position (\d+):\s*$", re.M)
FREQUENCY = {
    "wt": re.compile(r"^\s*Wild-type frequency:\s*([^\s]+)\s*$", re.M),
    "mut": re.compile(r"^\s*Mutant frequency:\s*([^\s]+)\s*$", re.M),
}
ALPHA = 0.5
SCOPES = ("all_candidates", "single_site_candidates", "multi_site_candidates")
METHODS = ("first_site", "all_sites_sum")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mutation_positions(label):
    parts = label.split(":")
    positions = []
    for part in parts:
        match = re.fullmatch(r"[A-Z](\d+)[A-Z]", part)
        if not match:
            raise ValueError(f"Unsupported mutation label: {label}")
        positions.append(int(match.group(1)))
    if len(set(positions)) != len(positions):
        raise ValueError(f"Repeated position in mutation label: {label}")
    return positions


def parse_evolution_sites(text, expected):
    """Candidate -> position -> (WT frequency, mutant frequency).

    Structure and evolution repeat candidate/position headers. Only blocks
    containing frequency fields are read; missing, duplicate, nonnumeric,
    unpaired, or out-of-range evolutionary values fail rather than disappear.
    Every expected mutated position must be covered exactly once.
    """
    out = {mid: {} for mid in expected}
    candidates = list(CAND.finditer(text))
    for index, match in enumerate(candidates):
        mid = match.group(1)
        if mid not in expected:
            raise ValueError(f"Unexpected candidate {mid}")
        end = candidates[index + 1].start() if index + 1 < len(candidates) else len(text)
        body = text[match.end():end]
        positions = list(POSITION.finditer(body))
        for j, pos_match in enumerate(positions):
            stop = positions[j + 1].start() if j + 1 < len(positions) else len(body)
            block = body[pos_match.end():stop]
            fields = {key: pattern.findall(block) for key, pattern in FREQUENCY.items()}
            if not fields["wt"] and not fields["mut"]:
                continue
            if any(len(values) != 1 for values in fields.values()):
                raise ValueError(f"Missing or repeated frequency: {mid}, {pos_match.group(1)}")
            wt, mut = float(fields["wt"][0]), float(fields["mut"][0])
            if not all(math.isfinite(v) and 0 <= v <= 1 for v in (wt, mut)):
                raise ValueError(f"Invalid frequencies: {mid}, {wt}, {mut}")
            pos = int(pos_match.group(1))
            if pos in out[mid]:
                raise ValueError(f"Duplicate evolutionary position: {mid}, {pos}")
            out[mid][pos] = (wt, mut)
    for mid, positions in expected.items():
        if set(out[mid]) != set(positions):
            raise ValueError(f"Incomplete/extra evolutionary sites for {mid}: "
                             f"expected {positions}, got {list(out[mid])}")
    return out


def parser_checks():
    # Repeated structural headers must not count as evolutionary sites.
    text = ("Candidate M01\n  Position 2:\n    pLDDT: 90\n"
            "  Position 5:\n    pLDDT: 80\n\nCandidate M01\n"
            "  Position 2:\n    Wild-type frequency: 0.4\n    Mutant frequency: 0.2\n"
            "  Position 5:\n    Wild-type frequency: 0.1\n    Mutant frequency: 0\n")
    got = parse_evolution_sites(text, {"M01": [2, 5]})
    assert got == {"M01": {2: (0.4, 0.2), 5: (0.1, 0.0)}}
    for invalid in (text.replace("    Mutant frequency: 0\n", ""),
                    text.replace("  Position 5:\n    Wild-type", "  Position 2:\n    Wild-type")):
        try:
            parse_evolution_sites(invalid, {"M01": [2, 5]})
        except ValueError:
            pass
        else:
            raise AssertionError("Parser accepted missing/duplicate evolutionary site")


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--snapshot", default="paper_v2_analysis_snap10")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--n-boot", type=int, default=C.N_BOOT)
    ap.add_argument("--seed", type=int, default=C.BOOT_SEED)
    args = ap.parse_args()
    if args.out.exists():
        raise FileExistsError(f"Use a new output directory: {args.out}")
    parser_checks()
    snap_path = C.ROOT / "results/new_stage2" / args.snapshot / "snapshot_manifest.json"
    snap = C.Snapshot.from_json(json.loads(snap_path.read_text()))
    cells, meta = C.load_main_episodes(), C.load_assay_meta()
    ev, candidate_audit, hashes = {}, [], {}
    for cell in cells:
        assay, draw = cell.rsplit("_n50_b", 1)
        variants, _ = C.main_truth(assay, draw)
        expected = {f"M{i:02d}": mutation_positions(v["id"])
                    for i, v in enumerate(variants, 1)}
        prompt = F.PROMPTS / cell / "SE.txt"
        text = prompt.read_text()
        hashes[str(prompt.relative_to(C.ROOT))] = digest(prompt)
        sites, legacy = parse_evolution_sites(text, expected), parse_blocks(text)
        scores = {}
        for i, v in enumerate(variants, 1):
            mid = f"M{i:02d}"
            terms = [math.log((mut + EPS) / (wt + EPS)) for wt, mut in sites[mid].values()]
            first = math.log((legacy[mid]["mut_freq"] + EPS) / (legacy[mid]["wt_freq"] + EPS))
            assert terms[0] == first, (cell, mid)
            total = sum(terms)
            if len(expected[mid]) == 1:
                assert total == first
            scores[mid] = {"first_site": first, "all_sites_sum": total,
                           "depth": len(expected[mid]), "variant": v["id"]}
            candidate_audit.append({"cell": cell, "assay": assay, "candidate": mid,
                                    "variant": v["id"], "n_mutations": len(expected[mid]),
                                    "n_evidence_sites": len(sites[mid]),
                                    "positions": ":".join(map(str, sites[mid])),
                                    "first_site_score": first, "all_sites_score": total})
        assert len(scores) == 50
        ev[cell] = scores
    print(f"Validated all positions in {len(candidate_audit)} candidates across {len(ev)} prompts.", flush=True)

    rankings = {cond: F.arm_rankings(key, snap, meta, cells)
                for cond, key in (("R", "gpt56_med_R"), ("SE", "gpt56_med_SE"))}
    common = sorted(set(rankings["R"]) & set(rankings["SE"]) & set(ev))
    acc = {s: {m: {a: [] for a in ("R", "E_ro", "F", "SE")} for m in METHODS} for s in SCOPES}
    selections = {s: {} for s in SCOPES}
    skipped, episode_rows, response_hashes = [], [], {}
    for cell in common:
        assay, draw = cell.rsplit("_n50_b", 1)
        variants, labels = C.main_truth(assay, draw)
        ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
        truth = {mid: float(labels[v["id"]]) for mid, v in zip(ids, variants)}
        for cond in ("R", "SE"):
            order, row = rankings[cond][cell]
            assert set(order) == set(ids) and len(order) == len(ids)
            assert abs(C.spearman_of_ranking(order, ids, [truth[mid] for mid in ids]) - row["spearman"]) < 1e-12
            source = C.ROOT / row["source_path"]
            response_hashes[str(source.relative_to(C.ROOT))] = digest(source)
        row_R = rankings["R"][cell][1]
        base = {key: row_R[key] for key in ("assay", "draw", "uniprot", "function", "cell")}
        for scope in SCOPES:
            keep = [mid for mid in ids if scope == "all_candidates"
                    or (scope == "single_site_candidates" and ev[cell][mid]["depth"] == 1)
                    or (scope == "multi_site_candidates" and ev[cell][mid]["depth"] >= 2)]
            if len(keep) < F.MIN_CANDIDATES:
                skipped.append({"scope": scope, "cell": cell, "reason": "fewer_than_3_candidates", "n_candidates": len(keep)})
                continue
            keep_set = set(keep)
            pos = {cond: F.ranks_from_order([mid for mid in rankings[cond][cell][0] if mid in keep_set])
                   for cond in ("R", "SE")}
            y = [truth[mid] for mid in keep]
            per_method = {}
            for method in METHODS:
                pos_E = F.ranks_from_order(sorted(keep, key=lambda mid: (-ev[cell][mid][method], mid)))
                vals = {"R": [-pos["R"][mid] for mid in keep],
                        "SE": [-pos["SE"][mid] for mid in keep],
                        "E_ro": [-pos_E[mid] for mid in keep],
                        "F": [-(ALPHA * pos["R"][mid] + (1 - ALPHA) * pos_E[mid]) for mid in keep]}
                per_method[method] = {arm: pg_prompt.spearman(score, y) for arm, score in vals.items()}
            # An undefined score excludes this episode from all methods/arms
            # in the scope; comparisons never silently use different panels.
            if not all(math.isfinite(v) for scores in per_method.values() for v in scores.values()):
                skipped.append({"scope": scope, "cell": cell, "reason": "undefined_spearman", "n_candidates": len(keep)})
                continue
            if scope == "single_site_candidates":
                assert per_method["first_site"] == per_method["all_sites_sum"]
            selections[scope][cell] = keep
            for method, scores in per_method.items():
                for arm, rho in scores.items():
                    acc[scope][method][arm].append({**base, "spearman": rho})
                    episode_rows.append({**base, "scope": scope, "method": method,
                                         "arm": arm, "spearman": rho, "n_candidates": len(keep)})
    summaries, contrasts = [], []
    for scope in SCOPES:
        panel = selections[scope]
        n_instances = sum(map(len, panel.values()))
        unique = {(cell.rsplit("_n50_b", 1)[0], ev[cell][mid]["variant"])
                  for cell, mids in panel.items() for mid in mids}
        for method in METHODS:
            arms = acc[scope][method]
            for rows in arms.values():
                C.check_bootstrap_matches_point_estimate(rows)
            contrast = C.matched_delta("SE", arms["SE"], "F", arms["F"], scope,
                                       n_boot=args.n_boot, seed=args.seed)
            contrast.update(method=method, comparison="SE_minus_F", alpha=ALPHA, seed=args.seed)
            contrasts.append(contrast)
            summary = {"scope": scope, "method": method, "alpha": ALPHA,
                       "n_episodes": len(panel), "n_assays": contrast["n_common_assays"],
                       "n_proteins": contrast["n_proteins"], "n_candidate_instances": n_instances,
                       "n_unique_assay_variants": len(unique),
                       "min_candidates_per_episode": min(map(len, panel.values())),
                       "max_candidates_per_episode": max(map(len, panel.values())),
                       **{f"rho_{arm}": C.nested_macro(rows) for arm, rows in arms.items()},
                       "SE_minus_F": contrast["delta"], "ci_lo": contrast["ci_lo"], "ci_hi": contrast["ci_hi"],
                       "n_boot": contrast["n_boot"], "seed": args.seed}
            summaries.append(summary)
            print(f"{scope:24s} {method:13s}: n={summary['n_episodes']}/{summary['n_assays']}/{summary['n_proteins']} "
                  f"F={summary['rho_F']:.6f} SE={summary['rho_SE']:.6f} "
                  f"SE-F={summary['SE_minus_F']:+.6f} [{summary['ci_lo']:+.6f}, {summary['ci_hi']:+.6f}]", flush=True)
        change = C.matched_delta("F_all_sites", acc[scope]["all_sites_sum"]["F"],
                                  "F_first_site", acc[scope]["first_site"]["F"], scope,
                                  n_boot=args.n_boot, seed=args.seed)
        change.update(method="all_sites_minus_first_site", comparison="F_change", alpha=ALPHA, seed=args.seed)
        contrasts.append(change)

    baseline_path = C.ROOT / "results/new_stage2/paper_v2_fusion_baseline_snap10/fusion_baseline.csv"
    old = next(r for r in csv.DictReader(baseline_path.open()) if r["model"] == "GPT-5.6 Sol")
    reproduced = summaries[0]
    for newkey, oldkey in (("rho_R", "rho_R"), ("rho_E_ro", "rho_E"), ("rho_F", "rho_F"),
                           ("rho_SE", "rho_SE"), ("SE_minus_F", "gain_over_fusion")):
        assert abs(reproduced[newkey] - float(old[oldkey])) < 1e-12, (newkey, reproduced[newkey], old[oldkey])
    if args.n_boot == C.N_BOOT and args.seed == C.BOOT_SEED:
        for newkey, oldkey in (("ci_lo", "fusion_ci_lo"), ("ci_hi", "fusion_ci_hi")):
            assert abs(reproduced[newkey] - float(old[oldkey])) < 1e-12
    assert reproduced["n_episodes"] == int(old["n_common_cells"])
    print("Old full-panel baseline and its CI reproduced exactly.", flush=True)

    args.out.mkdir(parents=True)
    write_csv(args.out / "fusion_results.csv", summaries)
    write_csv(args.out / "paired_comparisons.csv", contrasts)
    write_csv(args.out / "episode_scores.csv", episode_rows)
    write_csv(args.out / "candidate_readouts.csv", candidate_audit)
    if skipped:
        write_csv(args.out / "excluded_subsets.csv", skipped)
    (args.out / "selected_candidates.json").write_text(json.dumps(selections, indent=2) + "\n")
    audit = {"model": "GPT-5.6 Sol", "effort": "medium", "snapshot": args.snapshot,
             "snapshot_time": snap.taken_at, "snapshot_sha256": digest(snap_path),
             "alpha": ALPHA, "epsilon": EPS, "n_boot": args.n_boot, "seed": args.seed,
             "aggregation": "pv2_core nested macro; category-preserving protein-level paired bootstrap",
             "ci": "percentile 95%, unadjusted; exploratory subgroup contrasts",
             "subset_rule": "candidate depth 1 or >=2; >=3 candidates; restrict and rerank components before fusion",
             "tie_rule": "evidence ties broken by candidate ID; fusion score ties averaged by Spearman",
             "n_prompts": len(ev), "n_validated_candidate_instances": len(candidate_audit),
             "n_validated_evolution_sites": sum(r["n_evidence_sites"] for r in candidate_audit),
             "n_raw_rankings_verified": len(response_hashes), "n_common_episodes": len(common),
             "depth_counts_all_prompts": dict(collections.Counter(r["n_mutations"] for r in candidate_audit)),
             "excluded_subset_counts": {s: dict(collections.Counter(r["reason"] for r in skipped if r["scope"] == s)) for s in SCOPES},
             "old_baseline_reproduced": True, "single_site_methods_identical": True,
             "source_hashes": {str(Path(p).relative_to(C.ROOT)): digest(Path(p))
                               for p in [__file__, C.__file__, F.__file__, baseline_path]},
             "prompt_hashes": hashes, "response_hashes": response_hashes,
             "limitation": "Evolution-only rules; no structure features or mutation-label LLM control. Paper unchanged."}
    (args.out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    report = ["# All-site evolutionary fusion: GPT-5.6 Sol", "",
              "Medium effort; fixed alpha=0.5; epsilon=1e-9. All-site score is the sum of per-site log((mutant_frequency+epsilon)/(WT_frequency+epsilon)) from the actual SE prompt.", "",
              "The original evidence-ID tie break, fusion average-tie Spearman, nested-macro aggregation, and protein-cluster bootstrap are retained. 10,000 resamples, seed 20260922; marginal percentile 95% CIs.", "",
              "| Panel | Readout | Episodes / assays / proteins | Candidate instances | R | Evidence | Fusion | SE | SE−Fusion (95% CI) |",
              "|---|---|---|---:|---:|---:|---:|---:|---|",
              *[f"| {r['scope']} | {r['method']} | {r['n_episodes']} / {r['n_assays']} / {r['n_proteins']} | {r['n_candidate_instances']} | {r['rho_R']:.4f} | {r['rho_E_ro']:.4f} | {r['rho_F']:.4f} | {r['rho_SE']:.4f} | {r['SE_minus_F']:+.4f} [{r['ci_lo']:+.4f}, {r['ci_hi']:+.4f}] |" for r in summaries], "",
              "Single/multiple-site panels select candidates inside each frozen episode, rerank both components within the selected candidate set, then recompute fixed-weight fusion and Spearman. Episodes with fewer than three candidates or any undefined correlation are excluded jointly. These are restricted-list comparisons, not new LLM calls or assay-level Single/Multi labels. Candidate instances repeat variants across draws; unique assay/variant counts are in fusion_results.csv.", "",
              "## Fusion change on matched panels", "",
              *[f"- {r['scope']}: all-sites fusion − first-site fusion = {r['delta']:+.6f}, 95% CI [{r['ci_lo']:+.6f}, {r['ci_hi']:+.6f}]." for r in contrasts if r['comparison'] == 'F_change'], "",
              "## Checks and limits", "",
              "All prompt evolutionary positions match the complete mutation list. Missing sites fail validation. Single-site readouts and fusion predictions agree exactly between methods. The original full-panel point estimates and CIs are reproduced. Raw R/SE rankings reproduce the cached scores. No parameters were fitted or chosen using fitness labels.", "",
              "The readout still excludes structure, so this experiment does not establish an information-matched structure/evolution baseline or resolve mutation-localization confounding. No manuscript or previous result files were modified.", ""]
    (args.out / "report.md").write_text("\n".join(report))
    print(f"Wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
