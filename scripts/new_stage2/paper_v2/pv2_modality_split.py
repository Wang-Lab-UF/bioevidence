#!/usr/bin/env python
"""Historical assay-equal modality table; superseded by pv2_modality_paired_ci.py and the offline pv2_reproduce_updated.py.

Paper §5.2: decompose the SE gain into structure-only (S) and evolution-only (E).

The S and E arms were collected in P1 alongside R and SE but were never registered
as an experiment in `pv2_registry.py`, so they do not appear in the snapshot's
master table and no pipeline output covers them. This script reads the frozen
per-episode scores from the snapshot cache and writes the four-arm table directly.

It reports BOTH scopes so the choice is auditable:
  own_coverage        -- each arm on the episodes it itself scored
  all_arms_common     -- the intersection of all four arms  <- quoted in the paper

Point estimates only: this does not go through the paired-bootstrap path, so the
output carries no confidence intervals. Read-only; no SLURM needed.
"""
from __future__ import annotations
import argparse, collections, csv, json, statistics as st, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
ARMS = {"gpt56_med_R": "R", "gpt56_med_S": "S",
        "gpt56_med_E": "E", "gpt56_med_SE": "SE"}


def load(cache: Path):
    d = {a: {} for a in ARMS}
    for line in cache.open():
        r = json.loads(line)
        a = r.get("arm")
        if a in d and r.get("spearman") is not None:
            d[a][r["cell"]] = (r["assay"], float(r["spearman"]))
    return d


def nested(rows: dict, cells) -> tuple[float, int, int]:
    """PG-LLM nested macro: per-episode rho -> mean over an assay's draws -> mean over assays."""
    per = collections.defaultdict(list)
    for c in cells:
        assay, v = rows[c]
        per[assay].append(v)
    return st.mean(st.mean(v) for v in per.values()), len(cells), len(per)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--snapshot", default="paper_v2_analysis_snap9",
                    help="analysis snapshot directory name under results/new_stage2/")
    ap.add_argument("--out", default=None, help="output CSV (default: alongside a snapN dir)")
    a = ap.parse_args()

    cache = ROOT / "results/new_stage2" / a.snapshot / "_cache/episode_rows.jsonl"
    if not cache.exists():
        print("missing:", cache, file=sys.stderr); return 1
    out = Path(a.out) if a.out else (
        ROOT / "results/new_stage2" /
        a.snapshot.replace("analysis", "modality_split") / "modality_split.csv")
    out.parent.mkdir(parents=True, exist_ok=True)

    d = load(cache)
    common = set.intersection(*[set(d[x]) for x in ARMS])
    base = {}
    recs = []
    for scope, pick in (("own_coverage", lambda x: set(d[x])),
                        ("all_arms_common", lambda x: common)):
        for arm, cond in ARMS.items():
            rho, n, na = nested(d[arm], pick(arm))
            if cond == "R":
                base[scope] = rho
            recs.append({"scope": scope, "arm": arm, "condition": cond,
                         "nested_macro_rho": round(rho, 6),
                         "n_cells": n, "n_assays": na})
    for r in recs:
        r["delta_vs_R"] = ("" if r["condition"] == "R"
                           else round(r["nested_macro_rho"] - base[r["scope"]], 6))
        r["ci"] = "not computed (arms not in the analysis registry)"
        r["snapshot"] = a.snapshot
        r["source"] = str(cache.relative_to(ROOT))

    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(recs[0]))
        w.writeheader(); w.writerows(recs)
    print("wrote", out)
    for r in recs:
        if r["scope"] == "all_arms_common":
            print("  %-3s rho=%.4f  delta=%-9s n=%d/%d" % (
                r["condition"], r["nested_macro_rho"], r["delta_vs_R"],
                r["n_cells"], r["n_assays"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
