#!/usr/bin/env python
"""Stage 1: freeze a snapshot, score every arm once, and audit what is there.

This is the only step that touches the raw result records. It writes the scored
rows to a cache so the analysis stage never re-reads the ~20 GB of JSON, and
never sees a file that landed after the snapshot was taken.

Outputs (all under results/new_stage2/paper_v2_analysis/):
  snapshot_manifest.json   every result file that existed at freeze time
  _cache/episode_rows.jsonl   one scored row per (arm, cell)
  _cache/arm_audit.json       per-arm provenance, coverage and failure facts
  _cache/environment.json     site model keys, specialist keys, bundle models
  00_audit_appendix.md        the tables that back 00_audit_and_plan.md
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pv2_core as C
import pv2_load as L
import pv2_registry as R

CACHE = C.OUT_ROOT / "_cache"


def _counter_to_dict(obj):
    if isinstance(obj, Counter):
        return dict(obj)
    if isinstance(obj, dict):
        return {k: _counter_to_dict(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_counter_to_dict(v) for v in obj]
    return obj


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reuse-snapshot", action="store_true",
                    help="读已有 snapshot_manifest.json，不重新冻结")
    args = ap.parse_args()

    C.OUT_ROOT.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)

    if args.reuse_snapshot and L.SNAPSHOT_PATH.is_file():
        snap = L.load_snapshot()
        print(f"复用快照 {snap.taken_at}，{len(snap.files)} 个文件")
    else:
        t0 = time.time()
        snap = L.build_snapshot()
        C.write_json(L.SNAPSHOT_PATH, snap.to_json())
        print(f"冻结快照 {snap.taken_at}：{len(snap.files)} 个文件，{time.time()-t0:.1f}s")

    meta = C.load_assay_meta()
    main_eps = C.load_main_episodes()
    pc_eps = C.load_postcutoff_episodes()
    group_of = L.postcutoff_meta()
    print(f"主基准 {len(main_eps)} 个 cell，post-cutoff {len(pc_eps)} 个 cell，"
          f"参考表 {len(meta)} 个 assay")

    all_rows = []
    audits = {}
    for key, arm in R.ARMS.items():
        t0 = time.time()
        if arm["benchmark"] == "main":
            rows, audit = L.load_main_arm(arm, snap, meta, main_eps)
        else:
            rows, audit = L.load_postcutoff_arm(arm, snap, group_of, pc_eps)
        all_rows += rows
        audits[key] = _counter_to_dict(audit)
        print(f"  {key:18s} {arm['run_id']:4s} 记录 {audit['finished_records']:4d}/"
              f"{arm['expected']:4d}  可评分 {audit['scored_cells']:4d}  "
              f"assay {audit['n_assays_covered']:3d}  三 draw 全 {audit['n_assays_all_three_draws']:3d}"
              f"  ({time.time()-t0:.0f}s)")

    # reference sides: site, specialists, bundle
    site_kinds = C.site_model_keys()
    spec_rows = L.specialist_episode_rows(meta)
    pc_ref = L.postcutoff_reference_rows(group_of, pc_eps)

    for name, rows in spec_rows.items():
        all_rows += rows
    for name, rows in pc_ref.items():
        all_rows += rows

    resolved_site = {}
    for logical, cands in R.SITE_ALIASES.items():
        hit = next((c for c in cands if c in site_kinds), None)
        resolved_site[logical] = hit
        if hit is None:
            print(f"  [警告] 站点条目未找到：{logical} 尝试了 {cands}")
    for logical, key in resolved_site.items():
        if key:
            all_rows += C.site_rows(key, meta)

    C.write_json(CACHE / "arm_audit.json", audits)
    C.write_json(CACHE / "environment.json", {
        "snapshot_taken_at": snap.taken_at,
        "snapshot_n_files": len(snap.files),
        "site_llm_keys": sorted(k for k, v in site_kinds.items() if v == "llm"),
        "site_base_keys_n": sum(1 for v in site_kinds.values() if v == "base"),
        "site_base_keys": sorted(k for k, v in site_kinds.items() if v == "base"),
        "site_resolved": resolved_site,
        "specialist_episode_models": {k: len(v) for k, v in sorted(spec_rows.items())},
        "postcutoff_reference_models": {k: len(v) for k, v in sorted(pc_ref.items())},
        "main_expected_cells": len(main_eps),
        "postcutoff_expected_cells": len(pc_eps),
        "quarantined_dirs": R.QUARANTINED,
        "n_boot": C.N_BOOT, "boot_seed": C.BOOT_SEED,
    })

    cols = ["arm", "run_id", "benchmark", "cell", "assay", "draw", "uniprot", "function",
            "spearman", "status", "failure_kind", "model", "effort", "condition",
            "run_label", "prompt_version", "prompt_sha", "parse_path", "n_explicit",
            "label", "source", "source_path"]
    import protdecision.utils.io as pio
    pio.write_jsonl(CACHE / "episode_rows.jsonl",
                    ({c: r.get(c) for c in cols} for r in all_rows))
    print(f"\n缓存 {len(all_rows)} 行 -> {CACHE/'episode_rows.jsonl'}")

    _appendix(audits, resolved_site, site_kinds, spec_rows, pc_ref, snap)
    return 0


def _appendix(audits, resolved_site, site_kinds, spec_rows, pc_ref, snap):
    L_ = ["# 00 审计附录 / Audit appendix",
          "",
          f"快照时间 snapshot time: `{snap.taken_at}`，冻结 {len(snap.files)} 个结果文件。",
          "",
          "## 1. 臂清单：网页 run id → 磁盘目录 → 完成度",
          "",
          "| run id | 臂 | 模型 | 档位 | 条件 | 目录 | 期望 | 已落盘 | 可评分 | assay | 三 draw 全 | 剩余 |",
          "|---|---|---|---|---|---|---:|---:|---:|---:|---:|---:|"]
    for key, arm in R.ARMS.items():
        a = audits[key]
        extra = f" (+{len(arm['roots']) - 1} 个分片)" if len(arm["roots"]) > 1 else ""
        L_.append(f"| {arm['run_id']} | {key} | {arm['model']} | {arm['effort']} | "
                  f"{arm['condition']} | `{arm['roots'][0]}`{extra}"
                  f" | {arm['expected']} | {a['finished_records']} | {a['scored_cells']} | "
                  f"{a['n_assays_covered']} | {a['n_assays_all_three_draws']} | "
                  f"{max(0, a['remaining_cells'])} |")
    L_ += ["", "## 2. 失败类型分布（不记为 0，单独统计）", "",
           "| 臂 | outcome 分布 | failure_kind 分布 | 解析失败 |", "|---|---|---|---:|"]
    for key in R.ARMS:
        a = audits[key]
        L_.append(f"| {key} | {a['outcomes']} | {a['failure_kinds']} | "
                  f"{a['finished_records'] - a['scored_cells']} |")
    L_ += ["", "## 3. 一致性检查（run_label / 模型 / 档位 / prompt 版本）", "",
           "| 臂 | run_label | model_requested | effort | prompt_version | channel | 不同 prompt 哈希 |",
           "|---|---|---|---|---|---|---:|"]
    for key in R.ARMS:
        a = audits[key]
        L_.append(f"| {key} | {a['run_labels_seen']} | {a['models_seen']} | "
                  f"{a['efforts_seen']} | {a['prompt_versions_seen']} | {a['channels_seen']} | "
                  f"{a['prompt_sha_distinct']} |")
    dups = {k: a["duplicate_cells"] for k, a in audits.items() if a["duplicate_cells"]}
    unexp = {k: a["unexpected_cells"] for k, a in audits.items() if a["unexpected_cells"]}
    L_ += ["", "## 4. 重复记录与越界 cell", "",
           f"- 重复 cell（同一 episode 在多个分片里都有记录）：{ {k: len(v) for k, v in dups.items()} }",
           f"- 不在冻结 episode 清单内的目录：{ {k: len(v) for k, v in unexp.items()} }", ""]
    L_ += ["## 5. 参考侧数据", "",
           f"- 站点 LLM 条目 {len([k for k,v in site_kinds.items() if v=='llm'])} 个，"
           f"专业预测器 {len([k for k,v in site_kinds.items() if v=='base'])} 个",
           f"- 站点键解析：`{json.dumps(resolved_site, ensure_ascii=False)}`",
           f"- episode 级专业预测器：`{json.dumps({k: len(v) for k, v in sorted(spec_rows.items())}, ensure_ascii=False)}`",
           f"- post-cutoff 参考模型：`{json.dumps({k: len(v) for k, v in sorted(pc_ref.items())}, ensure_ascii=False)}`",
           "", "## 6. 隔离目录（审计但不进任何结果）", ""]
    for d, why in R.QUARANTINED.items():
        L_.append(f"- `{d}` — {why}")
    L_.append("")
    C.write_text(C.OUT_ROOT / "00_audit_appendix.md", "\n".join(L_))
    print(f"-> {C.OUT_ROOT/'00_audit_appendix.md'}")


if __name__ == "__main__":
    raise SystemExit(main())
