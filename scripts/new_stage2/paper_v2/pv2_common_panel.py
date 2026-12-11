#!/usr/bin/env python
"""Every post-cutoff arm's rho on ONE shared set of episodes, VenusREM included.

The 1.3b own-coverage table reads each arm on the episodes it answered, so its
rows carry different n and cannot be ranked against one another. The pipeline's
`matched_all_arms_common` scope fixes that for the seven arms wired into the
experiment, but it leaves out two:

  * ESM2-650M answers all 75 episodes yet is configured with no pair, so the
    pipeline never recomputes it on the common set.
  * VenusREM is not part of experiment 1.3b at all. Its alignments were built by
    this work under the Tranception protocol rather than taken from the paper's
    bundle, so it is reported separately and must not be placed beside the
    published VenusREM figure.

VenusREM cannot score `sting1_ifn_signaling_2026` seed 1 (the wild-type check
rejects STING1 R232H), and that episode IS inside the seven-arm common set. So
there is no single panel that holds every arm: adding VenusREM necessarily costs
one episode. Rather than silently move everyone onto 53 episodes, this writes
BOTH panels and says which arms each one carries.

Reads only. Writes one new directory; the output path must be given explicitly
so a rerun cannot overwrite an earlier panel.
"""
from __future__ import annotations

import csv, json, os, pathlib, statistics as st, sys
from collections import defaultdict

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts" / "new_stage2" / "paper_v2"))
sys.path.insert(0, str(ROOT / "src"))
import pv2_core as C                                          # noqa: E402

SNAP = pathlib.Path(os.environ.get(
    "PV2_SNAPDIR", ROOT / "results/new_stage2/paper_v2_analysis_snap8"))
EPS = SNAP / "exp_1_3b/episode_scores.csv"
VEN = ROOT / "results/new_stage2/ns2_v1/summary/p5_summary_with_venusrem.json"
OUT = pathlib.Path(os.environ["PV2_EXTRA_OUT"])

LABEL = {"pc_gpt56_max_SE": "GPT-5.6 Sol · max · SE",
         "pc_gpt6_max_SE": "GPT-6-Astra · max · SE",
         "pc_opus5_max_SE": "Claude Opus 5 · max · SE",
         "pc_opus55_max_SE": "Claude Opus 5.5 · max · SE",
         "bundle:gpt-5.6-sol-max": "gpt-5.6-sol-max（无证据 R）",
         "bundle:VespaG": "VespaG（专业）",
         "bundle:ESM2-650M": "ESM2-650M（专业）",
         "VenusREM": "VenusREM（专业，本工作比对）"}

N_BOOT = 10_000
BOOT_SEED = 20260922


def temporal_macro(rows: list[dict]) -> float:
    """Temporal-benchmark rule: mean within (study group, draw), then equally.

    For post-cutoff rows, ``uniprot`` intentionally stores the benchmark study
    group.  Averaging all observed (group, draw) cells equally reproduces the
    temporal benchmark's published aggregation even when coverage is incomplete.
    """
    by_group_draw: dict[tuple[str, int], list[float]] = defaultdict(list)
    for r in rows:
        by_group_draw[(r["uniprot"], int(r["draw"]))].append(float(r["spearman"]))
    return st.mean(st.mean(v) for v in by_group_draw.values())


def paired_group_bootstrap(rows_hi: list[dict], rows_lo: list[dict],
                           n_boot: int = N_BOOT, seed: int = BOOT_SEED) -> dict:
    """Paired percentile CI, resampling temporal study groups as clusters."""
    def aggregate(rows):
        by: dict[tuple[str, int], list[float]] = defaultdict(list)
        for r in rows:
            by[(r["uniprot"], int(r["draw"]))].append(float(r["spearman"]))
        return {k: st.mean(v) for k, v in by.items()}

    hi, lo = aggregate(rows_hi), aggregate(rows_lo)
    groups = sorted({g for g, _ in hi} & {g for g, _ in lo})
    rng = np.random.default_rng(seed)
    boot = np.empty(n_boot)
    for b in range(n_boot):
        picked = rng.integers(0, len(groups), len(groups))
        hvals, lvals = [], []
        for i in picked:
            group = groups[int(i)]
            draws = sorted({d for g, d in hi if g == group}
                           & {d for g, d in lo if g == group})
            hvals.extend(hi[(group, d)] for d in draws)
            lvals.extend(lo[(group, d)] for d in draws)
        boot[b] = st.mean(hvals) - st.mean(lvals)
    ci_lo, ci_hi = np.percentile(boot, [2.5, 97.5])
    return {"ci_lo": float(ci_lo), "ci_hi": float(ci_hi),
            "n_groups": len(groups), "n_boot": n_boot, "boot_seed": seed}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rows_by_arm: dict[str, dict[str, dict]] = {}
    group: dict[str, str] = {}
    for r in csv.DictReader(open(EPS)):
        group[r["assay"]] = r["uniprot"]
        if r["status"] != "ok" or not r["spearman"]:
            continue
        rows_by_arm.setdefault(r["arm"], {})[r["cell"]] = dict(
            uniprot=r["uniprot"], function=r["function"],
            draw=int(r["draw"]), spearman=float(r["spearman"]))

    ven = json.load(open(VEN))["venusrem_per_episode"]
    rows_by_arm["VenusREM"] = {}
    for e in ven:
        if e.get("spearman") is None:
            continue
        cell = f"{e['oracle_id']}__seed{e['seed']}"
        g = group.get(e["oracle_id"])
        if g is None:                    # outside the 25-assay panel
            continue
        rows_by_arm["VenusREM"][cell] = dict(
            uniprot=g, function="postcutoff",
            draw=int(e["seed"]), spearman=float(e["spearman"]))

    pipeline = [a for a in rows_by_arm if a != "VenusREM"]
    panels = {
        "seven_arm_common": pipeline,
        "with_venusrem": pipeline + ["VenusREM"],
    }
    out: dict[str, dict] = {}
    panel_rows: dict[str, dict[str, list[dict]]] = {}
    for name, arms in panels.items():
        cells = set.intersection(*(set(rows_by_arm[a]) for a in arms))
        scored = []
        panel_rows[name] = {}
        for a in arms:
            rows = [rows_by_arm[a][c] for c in sorted(cells)]
            panel_rows[name][a] = rows
            rho = temporal_macro(rows)
            scored.append({"arm": a, "label": LABEL.get(a, a), "rho": round(rho, 4),
                           "own_coverage_cells": len(rows_by_arm[a])})
        scored.sort(key=lambda r: -r["rho"])
        for i, r in enumerate(scored, 1):
            r["rank"] = i
        out[name] = {"n_cells": len(cells), "n_assays": len({c.split("__")[0] for c in cells}),
                     "aggregation": ("mean within (study group, draw), then the "
                                     "equal-weight mean of observed group-draw cells"),
                     "arms": scored}
        print(f"\n=== {name}：{len(cells)} 题 / "
              f"{len({c.split('__')[0] for c in cells})} assay ===")
        for r in scored:
            print(f"  {r['rank']:>2}  {r['label']:34s} {r['rho']:.4f}"
                  f"   (own-coverage {r['own_coverage_cells']} 题)")

    lost = (set.intersection(*(set(rows_by_arm[a]) for a in pipeline))
            - set(rows_by_arm["VenusREM"]))
    out["episodes_lost_by_adding_venusrem"] = sorted(lost)

    baseline = "bundle:gpt-5.6-sol-max"
    comparisons = []
    for arm in ("pc_gpt6_max_SE", "pc_gpt56_max_SE", "pc_opus5_max_SE"):
        hi = panel_rows["seven_arm_common"][arm]
        lo = panel_rows["seven_arm_common"][baseline]
        rho_hi, rho_lo = temporal_macro(hi), temporal_macro(lo)
        rec = {"panel": "seven_arm_common", "arm_hi": arm, "arm_lo": baseline,
               "rho_hi": rho_hi, "rho_lo": rho_lo, "delta": rho_hi - rho_lo}
        rec.update(paired_group_bootstrap(hi, lo))
        rec["ci_excludes_zero"] = bool(rec["ci_lo"] * rec["ci_hi"] > 0)
        comparisons.append(rec)
    out["paired_vs_no_evidence"] = comparisons
    print(f"\n加入 VenusREM 丢掉的题：{sorted(lost)}")

    C.write_json(OUT / "common_panel.json", out)
    with open(OUT / "common_panel.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["panel", "n_cells", "rank", "arm", "label", "rho", "own_coverage_cells"])
        for name, p in out.items():
            if not isinstance(p, dict) or "arms" not in p:
                continue
            for r in p["arms"]:
                w.writerow([name, p["n_cells"], r["rank"], r["arm"],
                            r["label"], r["rho"], r["own_coverage_cells"]])
    with open(OUT / "paired_vs_no_evidence.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(comparisons[0]))
        w.writeheader(); w.writerows(comparisons)
    print(f"\n-> {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
