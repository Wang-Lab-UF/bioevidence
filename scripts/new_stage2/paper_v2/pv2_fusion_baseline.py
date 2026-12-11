#!/usr/bin/env python
"""Does the LLM integrate evidence, or just average it with its own prior?

Section 5.6 measures the "integration surplus" as SE minus a constant readout
floor. That floor is the right scale but the wrong control: it asks whether the
model beats the evidence alone, not whether it beats the obvious mechanical way
of combining the evidence with its own no-evidence ranking. A skeptic can
reasonably answer "rank-average the two and you get the same thing".

This script builds that mechanical baseline and scores it through the paper's
pipeline, so the comparison is like for like.

Per episode, over the candidates for which both components are defined:

    r_R(i)  the model's own no-evidence ranking position (1 = predicted best)
    s_E(i)  log((mutant freq + eps) / (wild-type freq + eps)), parsed back out
            of the SE prompt the model was given -- the same readout, the same
            first-occurrence-per-block convention, as the evidence floor
    r_E(i)  rank(-s_E), so 1 = highest evidence-predicted fitness
    r_F(i)  alpha * r_R(i) + (1 - alpha) * r_E(i), then sort ascending

Fusion happens at the candidate-ranking level and the fused ranking is rescored
against fitness. Averaging the two Spearman values instead would be wrong:
Spearman is not linear in the rankings.

alpha is FIXED at 0.5 and never tuned on ProteinGym labels. 0.25 and 0.75 are
computed as a sensitivity strip only, and the headline never takes the best of
the three.

R, E, Fusion and SE are all scored on one common episode set per model, and
within an episode on one common candidate set, so every difference below is
between numbers computed on identical data.

Read-only. CPU, a few minutes. No SLURM needed.
"""
from __future__ import annotations

import argparse, csv, json, math, os, pathlib, sys

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/new_stage2/paper_v2"))
sys.path.insert(0, str(ROOT / "scripts/new_stage2"))
sys.path.insert(0, str(ROOT / "scripts/stage0"))
import pv2_core as C                                      # noqa: E402
import pv2_registry as R                                  # noqa: E402
import pv2_load as L                                      # noqa: E402
from pv2_readout_baseline import parse_blocks, EPS        # noqa: E402
from audited_parser import parse_ranking_audited          # noqa: E402
from src import prompt as pg_prompt                       # noqa: E402

PROMPTS = ROOT / "data/processed/new_stage2/ns2_v1/prompts"
SNAPDIR = pathlib.Path(os.environ.get(
    "PV2_SNAPDIR", ROOT / "results/new_stage2/paper_v2_analysis_snap9"))
OUT = pathlib.Path(os.environ.get(
    "PV2_EXTRA_OUT", ROOT / "results/new_stage2/paper_v2_fusion_baseline_snap9"))

ALPHAS = [0.25, 0.5, 0.75]          # 0.5 is the headline; the others are a strip
ALPHA_MAIN = 0.5
MIN_CANDIDATES = 3

PAIRS = [("Claude Haiku 4.5", "haiku_med_SE", "haiku_med_R"),
         ("Claude Opus 4.7", "opus47_med_SE", "opus47_med_R"),
         ("GPT-5.5", "gpt55_med_SE", "gpt55_med_R"),
         ("Claude Opus 4.8", "opus48_med_SE", "opus48_med_R"),
         ("GPT-5.6 Sol", "gpt56_med_SE", "gpt56_med_R"),
         ("Claude Opus 5", "opus5_max_SE", "opus5_med_R")]


def ranks_from_order(order):
    """order = ids best-to-worst -> {id: 1-based rank}."""
    return {m: i + 1 for i, m in enumerate(order)}


def evidence_scores(cell):
    """{candidate id: s_E}, parsed from the SE prompt the model actually saw."""
    f = PROMPTS / cell / "SE.txt"
    if not f.exists():
        return {}
    blocks = parse_blocks(f.read_text(encoding="utf-8"))
    out = {}
    for m, d in blocks.items():
        if d.get("mut_freq") is not None and d.get("wt_freq") is not None:
            out[m] = math.log((d["mut_freq"] + EPS) / (d["wt_freq"] + EPS))
    return out


def arm_rankings(key, snap, meta, cells):
    """{cell: (ranking, row)} for every episode this arm scored and we can parse."""
    rows, _ = L.load_main_arm(R.ARMS[key], snap, meta, cells)
    out = {}
    for r in rows:
        if r["spearman"] is None:
            continue
        rec = json.loads((ROOT / r["source_path"]).read_text(encoding="utf-8"))
        assay, draw = r["cell"].rsplit("_n50_b", 1)
        variants, _ = C.main_truth(assay, draw)
        ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
        rk = parse_ranking_audited(str(rec.get("result_text") or ""), ids).ranking
        if rk is not None:
            out[r["cell"]] = (rk, r)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(OUT))
    a = ap.parse_args()
    out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True)

    snap = C.Snapshot.from_json(json.load(open(SNAPDIR / "snapshot_manifest.json")))
    meta, cells = C.load_assay_meta(), C.load_main_episodes()

    ev = {c: evidence_scores(c) for c in cells}
    print("SE 提示词可解析出证据分的 episode：%d / %d" %
          (sum(1 for c in cells if len(ev[c]) >= MIN_CANDIDATES), len(cells)))

    cache, per_model, strip, subset_sizes = {}, [], [], []
    for label, se_k, r_k in PAIRS:
        for k in (se_k, r_k):
            if k not in cache:
                cache[k] = arm_rankings(k, snap, meta, cells)
        se_map, r_map = cache[se_k], cache[r_k]
        common = sorted(set(se_map) & set(r_map) &
                        {c for c in cells if len(ev[c]) >= MIN_CANDIDATES})

        acc = {"R": [], "E": [], "SE": [], "Fmax": []}
        acc.update({("F", al): [] for al in ALPHAS})
        for cell in common:
            assay, draw = cell.rsplit("_n50_b", 1)
            variants, labels = C.main_truth(assay, draw)
            ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
            truth = {m: float(labels[v["id"]]) for m, v in zip(ids, variants)}
            sE = ev[cell]
            rk_R, row_R = r_map[cell]
            rk_SE, _ = se_map[cell]
            # one candidate set for all four scores: those the evidence readout
            # defines and both rankings place
            keep = [m for m in ids if m in sE and m in set(rk_R) and m in set(rk_SE)]
            if len(keep) < MIN_CANDIDATES:
                continue
            subset_sizes.append(len(keep))
            pos_R = ranks_from_order([m for m in rk_R if m in set(keep)])
            pos_SE = ranks_from_order([m for m in rk_SE if m in set(keep)])
            pos_E = ranks_from_order(sorted(keep, key=lambda m: (-sE[m], m)))
            y = [truth[m] for m in keep]
            base = {k2: row_R[k2] for k2 in ("assay", "draw", "uniprot", "function", "cell")}

            def add(bucket, score):
                """score: higher = predicted fitter. Fed to Spearman directly.

                The fused quantities are scored as scores, not sorted into a
                total order first: the max rule produces many exact ties and
                breaking them by candidate id would inject an arbitrary order.
                `_rankdata` averages tied ranks, which is the correct handling.
                """
                rho = pg_prompt.spearman([score[m] for m in keep], y)
                if math.isfinite(rho):
                    acc[bucket].append({**base, "spearman": rho})

            add("R", {m: -pos_R[m] for m in keep})
            add("SE", {m: -pos_SE[m] for m in keep})
            add("E", {m: -pos_E[m] for m in keep})
            for al in ALPHAS:
                add(("F", al),
                    {m: -(al * pos_R[m] + (1 - al) * pos_E[m]) for m in keep})
            # the max rule: a candidate is only ranked high when BOTH sources
            # rank it high, so it is the consensus-style counterpart to the
            # linear blend rather than a reweighting of it
            add("Fmax", {m: -max(pos_R[m], pos_E[m]) for m in keep})

        if len(acc["R"]) < 10:
            print(f"  {label}: 共同集仅 {len(acc['R'])} 题，跳过")
            continue
        rho = {k: C.nested_macro(v) for k, v in acc.items()}
        rF = rho[("F", ALPHA_MAIN)]
        d_fu = C.matched_delta(se_k, acc["SE"], f"fusion@{ALPHA_MAIN}",
                               acc[("F", ALPHA_MAIN)],
                               "matched_shared_coverage · SE vs mechanical fusion")
        d_mx = C.matched_delta(se_k, acc["SE"], "fusion@max", acc["Fmax"],
                               "matched_shared_coverage · SE vs max-rule fusion")
        rec = {"model": label, "arm_SE": se_k, "arm_R": r_k,
               "n_common_cells": len(acc["R"]),
               "n_assays": len({x["assay"] for x in acc["R"]}),
               "rho_R": rho["R"], "rho_E": rho["E"], "rho_F": rF, "rho_SE": rho["SE"],
               "gain_over_best_component": rho["SE"] - max(rho["R"], rho["E"]),
               "gain_over_fusion": rho["SE"] - rF,
               # alpha=0.5 is not the strongest fusion for every model, so the
               # conservative surplus is against whichever alpha in the strip
               # does best for that model. Still not a tuned baseline: the
               # strip is fixed at {0.25, 0.5, 0.75} and the choice is made
               # against the FUSION's score, never against SE.
               "rho_F_best_alpha": max(rho[("F", al)] for al in ALPHAS),
               "best_alpha": max(ALPHAS, key=lambda al: rho[("F", al)]),
               "gain_over_best_fusion": rho["SE"] - max(rho[("F", al)] for al in ALPHAS),
               "rho_F_max_rule": rho["Fmax"],
               "gain_over_max_rule": rho["SE"] - rho["Fmax"],
               "max_rule_ci_lo": d_mx["ci_lo"], "max_rule_ci_hi": d_mx["ci_hi"],
               "max_rule_ci_excludes_zero": d_mx["ci_excludes_zero"],
               "fusion_ci_lo": d_fu["ci_lo"], "fusion_ci_hi": d_fu["ci_hi"],
               "fusion_ci_excludes_zero": d_fu["ci_excludes_zero"],
               "n_proteins": d_fu["n_proteins"], "n_boot": d_fu["n_boot"],
               "snapshot_time": snap.taken_at}
        per_model.append(rec)
        for al in ALPHAS:
            strip.append({"model": label, "alpha": al, "rho_F": rho[("F", al)],
                          "gain_over_fusion": rho["SE"] - rho[("F", al)]})
        ci = ("—" if d_fu["ci_lo"] is None
              else f"[{d_fu['ci_lo']:+.4f}, {d_fu['ci_hi']:+.4f}]")
        cix = ("—" if d_mx["ci_lo"] is None
               else f"[{d_mx['ci_lo']:+.4f}, {d_mx['ci_hi']:+.4f}]")
        print("  %-18s n=%3d/%3d  R %.4f  E %.4f  F %.4f  Fmax %.4f  SE %.4f" %
              (label, len(acc["R"]), rec["n_assays"], rho["R"], rho["E"], rF,
               rho["Fmax"], rho["SE"]))
        print("  %-18s   SE-best %+.4f   SE-F %+.4f %s   SE-Fmax %+.4f %s" %
              ("", rec["gain_over_best_component"], rec["gain_over_fusion"], ci,
               rec["gain_over_max_rule"], cix))

    if not per_model:
        print("没有可用的模型对。", file=sys.stderr)
        return 1
    import statistics as st
    print("\n每题参与打分的候选数：中位数 %.0f，最小 %d（50 为满）"
          % (st.median(subset_sizes), min(subset_sizes)))

    # does the integration surplus scale with baseline capability?
    xs = [r["rho_R"] for r in per_model]
    ys = [r["gain_over_fusion"] for r in per_model]
    yb = [r["gain_over_best_fusion"] for r in per_model]

    def pearson(u, v):
        mu, mv = st.mean(u), st.mean(v)
        du, dv = [x - mu for x in u], [x - mv for x in v]
        den = math.sqrt(sum(x * x for x in du) * sum(x * x for x in dv))
        return sum(x * y for x, y in zip(du, dv)) / den if den else float("nan")

    pr, sp = pearson(xs, ys), pg_prompt.spearman(xs, ys)
    prb, spb = pearson(xs, yb), pg_prompt.spearman(xs, yb)
    print("\n整合盈余 vs 无证据能力（%d 个模型）" % len(xs))
    print("  对 alpha=0.5 的融合：   Pearson r=%+.3f   Spearman rho=%+.3f" % (pr, sp))
    print("  对每模型最强融合（保守）：Pearson r=%+.3f   Spearman rho=%+.3f" % (prb, spb))

    with open(out / "fusion_baseline.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(per_model[0]))
        w.writeheader(); w.writerows(per_model)
    with open(out / "fusion_alpha_strip.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(strip[0]))
        w.writeheader(); w.writerows(strip)
    with open(out / "fusion_summary.json", "w") as fh:
        json.dump({"alpha_main": ALPHA_MAIN, "alphas": ALPHAS,
                   "n_models": len(per_model),
                   "pearson_gain_vs_capability": pr,
                   "spearman_gain_vs_capability": sp,
                   "pearson_gain_vs_capability_best_alpha": prb,
                   "spearman_gain_vs_capability_best_alpha": spb,
                   "median_candidates_scored": st.median(subset_sizes),
                   "snapshot_dir": str(SNAPDIR.relative_to(ROOT)),
                   "snapshot_time": snap.taken_at}, fh, indent=1)
    print(f"\n-> {(out / 'fusion_baseline.csv').relative_to(ROOT)}")
    print(f"-> {(out / 'fusion_alpha_strip.csv').relative_to(ROOT)}")
    print(f"-> {(out / 'fusion_summary.json').relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
