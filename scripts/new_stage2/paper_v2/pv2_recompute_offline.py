#!/usr/bin/env python
"""Recompute fusion point estimates from bundled candidate-level tables.

This is the offline reproduction entry point. It reads only

    results/new_stage2/paper_v2_candidate_level/{rankings,candidates}.csv.gz
    results/new_stage2/paper_v2_candidate_level/public_opus5_rankings.csv.gz

and rebuilds, for every model pair, the no-evidence score, the deterministic
readout, the mechanical rank fusion and the evidence-augmented score, then
checks all four scores, their difference, and episode counts against the shipped
summary. Episode metadata comes from the bundled exp_3_1/episode_scores.csv.
The default paper panel uses public max-R for Opus 5. --panel inhouse checks the
archival first-site in-house-R panel. No raw responses, prompts, or download are needed.
This entry point checks point estimates, not bootstrap confidence intervals.

Aggregation is the benchmark's nested macro: average repeated assays inside a
protein-category cell, average cells within a category, weight the categories
equally, then average the three draws.
"""
from __future__ import annotations

import argparse, csv, gzip, math, pathlib, statistics as st, sys
from collections import defaultdict

ROOT = pathlib.Path(__file__).resolve().parents[3]
CL = ROOT / "results/new_stage2/paper_v2_candidate_level"
RESULTS = ROOT / "results/new_stage2"
META = ROOT / "results/new_stage2/paper_v2_analysis_snap10/exp_3_1/episode_scores.csv"

PAIRS = [("Claude Haiku 4.5", "haiku_med_SE", "haiku_med_R"),
         ("Claude Opus 4.7", "opus47_med_SE", "opus47_med_R"),
         ("GPT-5.5", "gpt55_med_SE", "gpt55_med_R"),
         ("Claude Opus 4.8", "opus48_med_SE", "opus48_med_R"),
         ("GPT-5.6 Sol", "gpt56_med_SE", "gpt56_med_R"),
         ("Claude Opus 5", "opus5_max_SE", "opus5_med_R")]
ALPHA = 0.5


def spearman(a, b):
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        out = [0.0] * len(v)
        i = 0
        while i < len(v):
            j = i
            while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
                j += 1
            for k in range(i, j + 1):
                out[order[k]] = (i + j) / 2 + 1
            i = j + 1
        return out
    ra, rb = rank(a), rank(b)
    n = len(a)
    ma, mb = sum(ra) / n, sum(rb) / n
    cov = sum((ra[i] - ma) * (rb[i] - mb) for i in range(n))
    va = math.sqrt(sum((x - ma) ** 2 for x in ra))
    vb = math.sqrt(sum((x - mb) ** 2 for x in rb))
    return cov / (va * vb) if va and vb else 0.0


def nested_macro(rows):
    """rows: (uniprot, function, draw, value)."""
    by_draw = defaultdict(lambda: defaultdict(list))
    for up, fn, d, v in rows:
        by_draw[d][(up, fn)].append(v)
    per = []
    for d, cellmap in by_draw.items():
        by_fn = defaultdict(list)
        for (up, fn), vs in cellmap.items():
            by_fn[fn].append(st.mean(vs))
        if by_fn:
            per.append(st.mean([st.mean(v) for v in by_fn.values()]))
    return st.mean(per) if per else None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tol", type=float, default=5e-4)
    ap.add_argument("--panel", choices=("paper", "inhouse"), default="paper")
    a = ap.parse_args()
    ref_dir = RESULTS / ("paper_v2_fusion_all_sites_panel_snap10_20260926"
                         if a.panel == "paper" else "paper_v2_fusion_six_model_snap10")
    ref_path = ref_dir / "fusion_baseline.csv"
    ranking_paths = [CL / "rankings.csv.gz"]
    if a.panel == "paper":
        ranking_paths.append(CL / "public_opus5_rankings.csv.gz")
    for p in (*ranking_paths, CL / "candidates.csv.gz", META, ref_path):
        if not p.exists():
            print("missing:", p, file=sys.stderr); return 1

    truth, sE = {}, {}
    for r in csv.DictReader(gzip.open(CL / "candidates.csv.gz", "rt")):
        truth[(r["cell"], r["candidate"])] = float(r["fitness"])
        if r["s_evidence"]:
            sE[(r["cell"], r["candidate"])] = float(r["s_evidence"] if a.panel == "paper" else r["s_evidence_first_site"])
    rank = defaultdict(dict)
    for path in ranking_paths:
        with gzip.open(path, "rt") as fh:
            for r in csv.DictReader(fh):
                key = (r["arm"], r["cell"])
                if r["candidate"] in rank[key]:
                    raise ValueError(f"Duplicate candidate in ranking: {key}")
                rank[key][r["candidate"]] = int(r["rank"])
    for key, ranking in rank.items():
        if len(ranking) != 50 or set(ranking.values()) != set(range(1, 51)):
            raise ValueError(f"Incomplete ranking: {key}")
    # protein and functional category per episode, from any scored table
    info = {}
    for r in csv.DictReader(open(META)):
        info[r["cell"]] = (r["uniprot"], r["function"], int(r["draw"]))

    with ref_path.open() as fh:
        ref = {r["model"]: r for r in csv.DictReader(fh)}
    pairs = [(name, se, "site_opus5_max_R" if a.panel == "paper"
              and name == "Claude Opus 5" else raw) for name, se, raw in PAIRS]
    if set(ref) != {name for name, _, _ in pairs}:
        raise ValueError("Reference model panel does not match requested panel")

    print("%-18s %8s %8s %8s %8s %9s   %s"
          % ("model", "rho_R", "rho_Ero", "rho_F", "rho_SE", "SE-F", "vs shipped"))
    worst = 0.0
    xs, gains = [], []
    for name, se_k, r_k in pairs:
        acc = {k: [] for k in ("R", "E", "F", "SE")}
        for (arm, cell) in rank:
            if arm != se_k or (r_k, cell) not in rank or cell not in info:
                continue
            pS, pR = rank[(se_k, cell)], rank[(r_k, cell)]
            keep = [m for m in pR if m in pS and (cell, m) in sE]
            if len(keep) != 50 or any((cell, m) not in truth for m in keep):
                raise ValueError(f"Incomplete candidate evidence/fitness: {cell}")
            pE = {m: i + 1 for i, m in
                  enumerate(sorted(keep, key=lambda m: (-sE[(cell, m)], m)))}
            y = [truth[(cell, m)] for m in keep]
            up, fn, dr = info[cell]
            for k, sc in (("R", {m: -pR[m] for m in keep}),
                          ("SE", {m: -pS[m] for m in keep}),
                          ("E", {m: -pE[m] for m in keep}),
                          ("F", {m: -(ALPHA * pR[m] + (1 - ALPHA) * pE[m])
                                 for m in keep})):
                acc[k].append((up, fn, dr,
                               spearman([sc[m] for m in keep], y)))
        if not acc["R"]:
            raise ValueError(f"No common episodes for {name}")
        g = {k: nested_macro(v) for k, v in acc.items()}
        if len(acc["R"]) != int(ref[name]["n_common_cells"]):
            raise ValueError(f"Episode count differs for {name}")
        d = max([abs(g[k] - float(ref[name]["rho_" + k]))
                 for k in ("R", "E", "F", "SE")]
                + [abs((g["SE"] - g["F"]) - float(ref[name]["gain_over_fusion"]))])
        worst = max(worst, d)
        gap = "match" if d < a.tol else "DIFFERS by %.4f" % d
        xs.append(g["R"]); gains.append(g["SE"] - g["F"])
        print("%-18s %8.4f %8.4f %8.4f %8.4f %+9.4f   %s"
              % (name, g["R"], g["E"], g["F"], g["SE"], g["SE"] - g["F"], gap))
    if a.panel == "paper":
        import json
        from scipy.stats import pearsonr, spearmanr
        summary = json.loads((ref_dir / "fusion_summary.json").read_text())
        for label, value in (("pearson", float(pearsonr(xs, gains).statistic)),
                             ("spearman", float(spearmanr(xs, gains).statistic))):
            worst = max(worst, abs(value - summary["correlations"]["gain_over_fusion"][label]))
            print(f"{label}: {value:.12f}")
    print("\nlargest disagreement with the shipped summary: %.2e "
          "(tolerance %.0e)" % (worst, a.tol))
    return 0 if worst < a.tol else 1


if __name__ == "__main__":
    raise SystemExit(main())
