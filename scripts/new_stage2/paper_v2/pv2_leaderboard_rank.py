#!/usr/bin/env python
"""Where our arms land among the paper's 95 published protein predictors.

The paper's own method, quoted:

    We compare against 95 predictors as baselines: 46 sequence-only methods and
    49 methods that use alignments and/or structures. For each predictor, we
    subset scores from ProteinGym to match the same variant-sets in the
    benchmark. We take these scores and evaluate the resulting order with the
    same metric and aggregation used for the LLMs.

So the ranking is a direct comparison of own-coverage nested-macro scores --
each predictor on the variants it scored, each LLM on the episodes it answered.
No intersection is taken, and none is taken here either, because taking one
would no longer reproduce the paper's statistic.

Two gates run first. The 95 must split 46 / 49 with medians 0.374 / 0.435, and
the published sentence "Opus 5 outperforms 49 of 95: 41 of 46 sequence-only and
8 of 49 alignment/structure" must fall out of the counting code. If either
fails the script stops rather than publish a ranking built on a different set.

Reads only. Writes one new CSV.
"""
from __future__ import annotations

import csv, os, json, pathlib, statistics as st, sys

ROOT = pathlib.Path(__file__).resolve().parents[3]
SITE = ROOT / "data/pg_llm/site_v20260902/data.json"
SNAPDIR = pathlib.Path(os.environ.get("PV2_SNAPDIR",
                       ROOT / "results/new_stage2/paper_v2_analysis_snap2"))
MASTER = SNAPDIR / "paper_master_table.csv"
AUDIT_P = SNAPDIR / "_cache/arm_audit.json"
OUT = pathlib.Path(os.environ.get("PV2_EXTRA_OUT",
                   ROOT / "results/new_stage2/paper_v2_leaderboard_rank"))

EXPECT = {"single_seq": (46, 0.374), "msa_struct": (49, 0.435)}
EXPECT_OPUS5 = (0.406, 41, 8)          # published rho, seq wins, msa/struct wins
TOL = 0.0015


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    base = json.load(open(SITE))["baselines"]
    pred = {n: (v["sizes"]["50"]["overall"], v["grp"], v["type"], v.get("description", ""))
            for n, v in base.items() if v["sizes"].get("50")
            and v["sizes"]["50"].get("overall") is not None}
    groups = {g: [x for x, (r, gg, *_ ) in pred.items() if gg == g] for g in EXPECT}
    for g, (n_want, med_want) in EXPECT.items():
        got_n = len(groups[g])
        got_med = st.median([pred[x][0] for x in groups[g]])
        ok = got_n == n_want and abs(got_med - med_want) <= TOL
        print(f"  {g:12s} n={got_n} (论文 {n_want})   中位数 {got_med:.4f} "
              f"(论文 {med_want})   {'匹配' if ok else '不匹配'}")
        if not ok:
            print("基线集合与论文不符，停止。", file=sys.stderr)
            return 1

    def beats(rho):
        ss = sum(1 for x in groups["single_seq"] if rho > pred[x][0])
        ms = sum(1 for x in groups["msa_struct"] if rho > pred[x][0])
        return ss, ms

    rho5, ss_want, ms_want = EXPECT_OPUS5
    ss, ms = beats(rho5)
    ok = (ss, ms) == (ss_want, ms_want)
    print(f"  复现论文的 Opus 5 排位：胜 {ss+ms}/95，序列 {ss}/46，比对结构 {ms}/49   "
          f"（论文 49/95，{ss_want}/46，{ms_want}/49）   {'匹配' if ok else '不匹配'}")
    if not ok:
        print("计数逻辑与论文不符，停止。", file=sys.stderr)
        return 1
    print()

    med = {g: st.median([pred[x][0] for x in groups[g]]) for g in EXPECT}

    # Non-answer accounting. The denominator is the arm's EXPECTED EPISODES --
    # one episode is one (assay, draw) cell, 651 on the main benchmark and 75 on
    # the post-cutoff set. It is NOT per assay and NOT per draw: an assay whose
    # three draws were all refused counts as three, not one. Cells that never
    # landed are counted too, because "not answered" and "not attempted" are
    # different things and a rate that hides the second one is not a refusal rate.
    audit = json.load(open(AUDIT_P)) if AUDIT_P.exists() else {}
    label_to_key = {a["label"]: k for k, a in audit.items()}

    def outcome_counts(arm_label, expected, scorable):
        """Mutually exclusive buckets that sum to (expected - scorable).

        `bio_safeguard` is a FAILURE KIND *inside* the `safety_block` outcome, not
        a sibling of it: Anthropic returns a completed response that declines, and
        the loader records outcome=safety_block with failure_kind=bio_safeguard.
        Reporting the two side by side double-counts -- Opus 5's 85 blocks are 53
        bio_safeguard plus 32 other, not 85 + 53 = 138 of 90 unanswered. So the
        refusal count is carried as a sub-count of the block count and excluded
        from the sum.
        """
        k = label_to_key.get(arm_label)
        if k is None:
            return None
        a = audit[k]
        oc, fk = a["outcomes"], a["failure_kinds"]
        blocked = oc.get("safety_block", 0)
        overflow = oc.get("overflow", 0)
        other_fail = oc.get("other", 0) + oc.get("timeout", 0) + oc.get("call_failed", 0)
        not_landed = max(0, expected - a["finished_records"])
        # completed but no usable 50-item ranking
        unparseable = max(0, oc.get("completed", 0) - scorable)
        out = {"n_blocked": blocked, "n_overflow": overflow,
               "n_other_failure": other_fail, "n_unparseable": unparseable,
               "n_not_landed": not_landed,
               "n_blocked_of_which_biosafeguard": fk.get("bio_safeguard", 0)}
        total = blocked + overflow + other_fail + unparseable + not_landed
        if total != expected - scorable:
            raise AssertionError(
                f"{arm_label}: 分类相加 {total} != 未作答 {expected - scorable}；"
                f"outcomes={dict(oc)} failure_kinds={dict(fk)}")
        return out

    med = {g: st.median([pred[x][0] for x in groups[g]]) for g in EXPECT}
    rows_out = []
    ours = [r for r in csv.DictReader(open(MASTER))
            if r["result_source"] == "ours" and r["nested_macro_rho"]
            and r["condition"] in ("R", "SE")]
    seen = set()
    for r in ours:
        if r["arm_label"] in seen:
            continue
        seen.add(r["arm_label"])
        rho = float(r["nested_macro_rho"])
        ss, ms = beats(rho)
        expected = int(r["expected_cells"])
        n_scor = int(r["scored_cells"])
        oc = outcome_counts(r["arm_label"], expected, n_scor) or {}
        done = "跑满" if int(r["remaining_cells"]) == 0 else f"{r['landed_cells' if 'landed_cells' in r else 'finished_records']}/{expected}"
        rows_out.append({
            "arm_label": r["arm_label"], "run_id": r["run_id"], "condition": r["condition"],
            "rho": round(rho, 4), "scored_cells": r["scored_cells"], "n_assays": r["n_assays"],
            "expected_cells": r["expected_cells"], "landed_cells": r["finished_records"],
            "remaining_cells": r["remaining_cells"],
            "arm_complete": int(r["remaining_cells"]) == 0,
            "experiment_status": r["status"],
            "beats_total": ss + ms, "beats_sequence_only": ss, "beats_msa_struct": ms,
            "vs_sequence_median": round(rho - med["single_seq"], 4),
            "vs_msastruct_median": round(rho - med["msa_struct"], 4),
            "sequence_median": round(med["single_seq"], 4),
            "msastruct_median": round(med["msa_struct"], 4),
            "rate_denominator": "expected episodes (assay x draw)",
            "n_expected_episodes": expected,
            "n_scorable_episodes": n_scor,
            "unanswered_rate": round(1 - n_scor / expected, 4),
            **oc,
            "blocked_rate": round(oc.get("n_blocked", 0) / expected, 4) if oc else "",
            "overflow_rate": round(oc.get("n_overflow", 0) / expected, 4) if oc else "",
            "not_landed_rate": round(oc.get("n_not_landed", 0) / expected, 4) if oc else "",
            "note": "own-coverage, no intersection -- the paper's own ranking method",
        })
        print(f"  {r['run_id']:4s} {r['arm_label'][:34]:34s} ρ={rho:.4f}  "
              f"胜 {ss+ms:>2}/95   序列 {ss:>2}/46   比对结构 {ms:>2}/49   "
              f"vs 序列中位 {rho-med['single_seq']:+.4f}   "
              f"vs 比对结构中位 {rho-med['msa_struct']:+.4f}   {done}   "
              f"未作答 {1-n_scor/expected:.1%}"
              + (f"（拦截/拒答 {oc['n_blocked']}"
                 f"[其中 bio {oc['n_blocked_of_which_biosafeguard']}] "
                 f"超长 {oc['n_overflow']} 其它 {oc['n_other_failure']} "
                 f"未解析 {oc['n_unparseable']} 未落盘 {oc['n_not_landed']}）" if oc else ""))

    rows_out.sort(key=lambda x: -x["rho"])
    with open(OUT / "leaderboard_rank.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_out[0])); w.writeheader(); w.writerows(rows_out)

    with open(OUT / "predictors_95.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["predictor", "rho", "group", "type", "description"])
        for n, (rho, g, t, desc) in sorted(pred.items(), key=lambda kv: -kv[1][0]):
            w.writerow([n, round(rho, 4), g, t, desc])
    print(f"\n-> {(OUT / 'leaderboard_rank.csv').relative_to(ROOT)}")
    print(f"-> {(OUT / 'predictors_95.csv').relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
