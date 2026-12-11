#!/usr/bin/env python
"""Add the Opus 5 and GPT-6 SE arms to the post-cutoff table that already exists.

`summary/p5_summary.json` already holds everything except our two newer SE arms:
GPT-5.6 Sol max SE on the 25-assay / 75-episode subset, the bundle's 18 published
(model, effort) R arms restricted to that same subset, and the two bundle
specialist baselines. It also carries the calibration that licenses the whole
table -- our scorer reproduces the bundle's published gpt-5.6-sol-max on all 177
episodes as 0.3322 against 0.332.

`summary/p5_summary_final.json` is the same table on the 74 episodes VenusREM can
score, plus VenusREM itself.

Nothing there is recomputed here. This script reads both, scores only the two
missing arms -- Claude Opus 5 max SE (N13) and GPT-6-Astra max SE (N15) -- and
writes a combined table to a NEW directory. The existing summaries are untouched,
so the numbers already quoted elsewhere stay reproducible.

This table only ranks scores. It computes no SE - R difference: the bundle has no
Opus 5 and no GPT-6 arm, so two of the three SE rows have no same-model R to
subtract, and differencing them against gpt-5.6-sol-max would mix the evidence
effect with a model change. The SE - R contrast lives in exp_1_3b, on the arms
where both sides exist.

Reads only. Writes one new directory.
"""
from __future__ import annotations

import csv, json, os, pathlib, statistics as st, sys

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/new_stage2/paper_v2"))
import pv2_core as C                                   # noqa: E402
import pv2_registry as R                               # noqa: E402
import pv2_load as L                                   # noqa: E402

BUNDLE = C.BUNDLE
SUMMARY = ROOT / "results/new_stage2/ns2_v1/summary"
SNAPDIR = pathlib.Path(os.environ.get(
    "PV2_SNAPDIR", ROOT / "results/new_stage2/paper_v2_analysis_snap3"))
OUT = pathlib.Path(os.environ.get(
    "PV2_EXTRA_OUT", ROOT / "results/new_stage2/paper_v2_p5_full_table"))

# Opus 5.5 was here on 2026-09-23 and was withdrawn the same day: it was served
# by Opus 5 (dual-use biology classifier, see pv2_registry.QUARANTINED).
NEW_ARMS = [("Claude Opus 5 · max · SE", "pc_opus5_max_SE"),
            ("GPT-6-Astra · max · SE", "pc_gpt6_max_SE")]
def macro(per, group_of):
    by = {}
    for (oid, seed), rho in per.items():
        by.setdefault((group_of[oid], seed), []).append(rho)
    return st.mean(st.mean(v) for v in by.values()) if by else None


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    sg = json.loads((BUNDLE / "evaluator-bundle/metadata/study-group-mapping.json").read_text())
    group_of = {r["oracle_id"]: r["study_group_id"] for r in sg}
    p5 = json.loads((SUMMARY / "p5_summary.json").read_text())
    fin = json.loads((SUMMARY / "p5_summary_final.json").read_text())

    chk = p5["r_reproduction_check"]
    print(f"口径自检：bundle 全 177 题复算 gpt-5.6-sol-max = {chk['reproduced']} "
          f"（论文 {chk['published']}，差 {chk['abs_diff']}）")
    if chk["abs_diff"] > 0.0015:
        print("与论文不符，停止。", file=sys.stderr)
        return 1

    venus = next((r["score"] for r in fin["table"] if r["model"].startswith("VenusREM")), None)
    rows = []

    # --- already computed, copied verbatim ---------------------------------
    rows.append({"model": "GPT-5.6 Sol · max · SE", "condition": "SE", "source": "ours",
                 "n": p5["subset"]["n_episodes"], "score": p5["subset"]["SE"],
                 "from": "summary/p5_summary.json"})
    for name, v in p5["authors_models_on_subset"].items():
        kind = "specialist" if name in ("VespaG", "ESM2-650M") else "R"
        rows.append({"model": name, "condition": kind,
                     "source": "paper_bundle", "n": v["n"], "score": v["score"],
                     "from": "summary/p5_summary.json"})
    if venus is not None:
        rows.append({"model": "VenusREM", "condition": "specialist", "source": "ours",
                     "n": 74, "score": venus,
                     "from": "summary/p5_summary_final.json（74 题面板）"})

    # --- the two arms that did not exist when those summaries were written --
    snap = C.Snapshot.from_json(json.load(open(SNAPDIR / "snapshot_manifest.json")))
    cells = C.load_postcutoff_episodes()
    for label, key in NEW_ARMS:
        arm = R.ARMS[key]
        got, _ = L.load_postcutoff_arm(arm, snap, group_of, cells)
        d = {(r["assay"], int(r["draw"])): r["spearman"]
             for r in got if r["spearman"] is not None}
        rows.append({"model": label, "condition": "SE", "source": "ours",
                     "n": len(d), "score": round(macro(d, group_of), 4),
                     "from": f"本次计算，{arm['run_id']}"})

    rows.sort(key=lambda r: -r["score"])
    w = max(len(r["model"]) for r in rows)
    for i, r in enumerate(rows, 1):
        tag = " ←本工作" if r["source"] == "ours" else ""
        print(f"  {i:>2} {r['model']:<{w}}  {r['condition']:10s} {r['n']:>3} 题  "
              f"{r['score']:.4f}{tag}")

    with open(OUT / "p5_full_table.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
    json.dump({
        "panel": p5["subset"],
        "calibration": chk,
        "aggregation": p5["aggregation"],
        "caveats": [
            "n 列各行不同，**不可行间直接比大小**：bundle 中 Claude Opus 4.8 与 "
            "Gemini 3.5 Flash 的部分档位在原论文即未跑满（50–68 题）。",
            "本表只排分数，不做 SE − R。bundle 没有 Opus 5 也没有 GPT-6，"
            "三条 SE 里两条没有同模型的 R 可减；与 gpt-5.6-sol-max 相减会把模型差异"
            "混进证据效应。SE − R 的对比见 exp_1_3b，只在两侧都存在的臂上做。",
            "VenusREM 一行来自 74 题面板（sting1_ifn_signaling_2026 seed1 被野生型检查拒），"
            "其余行为 75 题；且其 MSA 由本工作按 Tranception 协议构建，"
            "不得与论文发表的 0.518 并排。",
            "GPT-6-Astra 臂缺 7 个 seed3，见 metadata/new_stage2/ns2_v1/n15_missing_seed3.txt。",
            "既有 summary/p5_summary.json 与 p5_summary_final.json 未被改动或覆盖。",
        ]}, open(OUT / "p5_full_table_meta.json", "w"), ensure_ascii=False, indent=1)
    print(f"\n-> {(OUT / 'p5_full_table.csv').relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
