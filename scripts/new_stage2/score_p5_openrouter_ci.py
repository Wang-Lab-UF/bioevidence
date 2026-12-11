#!/usr/bin/env python
"""Score the open-weights post-cutoff arms under the paper's own aggregation.

Analysis R4 (original temporal panel) reports a within-model
``SE - R`` for open-weights models run through OpenRouter (Kimi K2.5,
Qwen3-235B-A22B-Thinking-2507).  Those rows must sit in the same table as the
closed-model rows, so they have to use the *temporal benchmark's* aggregation,
not the main benchmark's nested macro:

    point estimate : pv2_common_panel.temporal_macro
                     mean within each observed (study group, draw) cell, then
                     the equal-weight mean of those cells
    interval       : pv2_common_panel.paired_group_bootstrap
                     percentile CI resampling study groups as clusters,
                     10,000 resamples, seed 20260922, using only the draws both
                     arms share inside a picked group

Both are *imported* from the paper's own module rather than reimplemented — an
approximate re-derivation is how the first version of these numbers went wrong
(it used a two-level group weighting, which coincides with the paper's rule only
when coverage is complete, and an inline bootstrap that produced CIs ~20%
too narrow).

Two coverage scopes are reported because they answer different questions:

    own coverage : each arm aggregated over everything it scored.  Immune to
                   one arm losing episodes the other kept, but not matched.
    common set   : the episodes both arms scored.  Matched, but inherits any
                   selection effect when the two arms fail on different
                   episodes -- compare ``R`` across the two scopes to see it.

Usage
-----
    python scripts/new_stage2/score_p5_openrouter_ci.py
    python scripts/new_stage2/score_p5_openrouter_ci.py --arm kimi-k25
    python scripts/new_stage2/score_p5_openrouter_ci.py --out results/.../ci.json

Writes a JSON summary next to its outputs (``--out``) and prints a table.
Re-running is free and idempotent: it only reads per-episode records.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]

# pv2_common_panel resolves its output dir at import time; it writes nothing
# unless main() runs, but the variable has to exist.
os.environ.setdefault("PV2_EXTRA_OUT", str(ROOT / "results/new_stage2/_pv2_scratch"))
sys.path.insert(0, str(ROOT / "scripts/new_stage2/paper_v2"))
sys.path.insert(0, str(ROOT / "scripts/new_stage2"))
sys.path.insert(0, str(ROOT / "src"))

import pv2_common_panel as CP                                     # noqa: E402
import score_p5_arms as S                                         # noqa: E402

OPENROUTER = ROOT / "results/new_stage2/ns2_v1/openrouter"

# label -> (directory stem, release date of the weights)
MODELS = {
    "kimi-k25": ("p5_kimi-k25", "2026-01-27"),
    "qwen3-235b-thinking": ("p5_qwen3-235b-a22b-thinking-2507", "2025-07-25"),
}


def study_groups() -> dict[str, str]:
    """oracle_id -> study group id, from the evaluator bundle's mapping."""
    sg = json.loads(
        (S.BUNDLE / "evaluator-bundle/metadata/study-group-mapping.json").read_text())
    return {r["oracle_id"]: r["study_group_id"] for r in sg}


def check_group_identity(group_of: dict[str, str]) -> dict:
    """The paper keys groups off exp_1_3b's ``uniprot`` column; confirm it agrees.

    A silent disagreement here would make our rows and the published rows use
    different clusters while looking identical in the table.
    """
    paper: dict[str, str] = {}
    for r in csv.DictReader(open(CP.EPS)):
        paper[r["assay"]] = r["uniprot"]
    shared = set(paper) & set(group_of)
    bad = sorted(a for a in shared if paper[a] != group_of[a])
    return {"source": str(CP.EPS), "assays_compared": len(shared),
            "mismatches": bad,
            "n_groups_paper": len({paper[a] for a in shared}),
            "n_groups_mapping": len({group_of[a] for a in shared})}


def rows(scores: dict[tuple[str, int], float], group_of: dict[str, str]) -> list[dict]:
    """Per-episode scores in the shape pv2_common_panel expects.

    ``uniprot`` intentionally carries the study group -- that is the convention
    the post-cutoff path in pv2_common_panel already uses.
    """
    return [{"uniprot": group_of[oid], "draw": seed, "spearman": rho}
            for (oid, seed), rho in scores.items()]


def contrast(hi: dict, lo: dict, group_of: dict[str, str], scope: str) -> dict:
    rh, rl = rows(hi, group_of), rows(lo, group_of)
    ph, pl = CP.temporal_macro(rh), CP.temporal_macro(rl)
    rec = {"scope": scope, "n_se": len(hi), "n_r": len(lo),
           "rho_se": round(ph, 4), "rho_r": round(pl, 4),
           "diff": round(ph - pl, 4)}
    if scope == "common_set":
        # The paper only ever pairs on a common panel; a CI from arms with
        # different coverage would pair cells that are not comparable.
        rec.update(CP.paired_group_bootstrap(rh, rl))
        rec["ci_lo"], rec["ci_hi"] = round(rec["ci_lo"], 4), round(rec["ci_hi"], 4)
    return rec


def score_model(stem: str, group_of: dict[str, str]) -> dict:
    arms = {}
    for cond in ("R", "SE"):
        d = OPENROUTER / f"{stem}_{cond}_v1"
        if not d.is_dir():
            raise SystemExit(f"missing arm directory: {d}")
        arms[cond] = S.collect(d, cond)
    common = set(arms["SE"]) & set(arms["R"])
    return {
        "n_common": len(common),
        "contrasts": [
            contrast(arms["SE"], arms["R"], group_of, "own_coverage"),
            contrast({k: arms["SE"][k] for k in common},
                     {k: arms["R"][k] for k in common}, group_of, "common_set"),
        ],
    }


def main() -> int:
    ap = argparse.ArgumentParser(
        description="SE - R for the open-weights post-cutoff arms, under the "
                    "temporal benchmark's aggregation and the paper's "
                    "study-group paired bootstrap.")
    ap.add_argument("--arm", choices=sorted(MODELS), action="append",
                    help="score only this model (repeatable; default: all)")
    ap.add_argument("--out", type=pathlib.Path,
                    default=ROOT / "results/new_stage2/ns2_v1/openrouter"
                                   "/p5_openrouter_ci.json",
                    help="where the JSON summary is written")
    args = ap.parse_args()

    group_of = study_groups()
    identity = check_group_identity(group_of)
    if identity["mismatches"]:
        raise SystemExit("study-group labels disagree with the paper's panel: "
                         f"{identity['mismatches'][:5]}")
    print(f"[group identity] {identity['assays_compared']} assays, "
          f"{identity['n_groups_paper']} groups, 0 mismatches")

    summary = {
        "aggregation": "pv2_common_panel.temporal_macro (flat mean over observed "
                       "(study group, draw) cells)",
        "interval": f"pv2_common_panel.paired_group_bootstrap, "
                    f"n_boot={CP.N_BOOT}, seed={CP.BOOT_SEED}, clusters=study group",
        "group_identity": identity,
        "models": {},
    }
    for label in (args.arm or sorted(MODELS)):
        stem, released = MODELS[label]
        res = score_model(stem, group_of)
        res["weights_released"] = released
        summary["models"][label] = res
        print(f"\n{label}  (weights published {released})")
        for c in res["contrasts"]:
            line = (f"  {c['scope']:<13} SE {c['rho_se']:+.4f} (n={c['n_se']})  "
                    f"R {c['rho_r']:+.4f} (n={c['n_r']})  "
                    f"SE-R {c['diff']:+.4f}")
            if "ci_lo" in c:
                line += (f"  95% CI [{c['ci_lo']:+.4f}, {c['ci_hi']:+.4f}]  "
                         f"groups={c['n_groups']}")
            print(line)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(summary, indent=2))
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
