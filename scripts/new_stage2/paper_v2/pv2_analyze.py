#!/usr/bin/env python
"""Stage 2: produce every table the paper's v2 plan needs, from the cache.

Two views of every experiment, never mixed:

* **own coverage** -- each arm on all of its own scorable cells. Comparable to
  the published leaderboard, not comparable arm-to-arm.
* **matched** -- the arms of a comparison restricted to the cells all of them
  answered, both sides rescored there. This is the number that carries a CI.
  A delta is never formed by subtracting two own-coverage scores.

Some comparisons can only be made at assay level, because the leaderboard site
publishes one number per assay (already averaged over the three draws) and no
per-episode detail exists for it. Those rows are marked `alignment=assay` and
their three-draw sensitivity can only constrain our side; the manifest records
exactly which comparison is which.
"""
from __future__ import annotations

import argparse
import json
import statistics as st
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pv2_core as C
import pv2_registry as R

CACHE = C.OUT_ROOT / "_cache"


# --------------------------------------------------------------------------
# loading the cache
# --------------------------------------------------------------------------

def load_cache():
    rows = [json.loads(l) for l in (CACHE / "episode_rows.jsonl").open() if l.strip()]
    by_arm: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        by_arm[r["arm"]].append(r)
    audits = json.loads((CACHE / "arm_audit.json").read_text())
    env = json.loads((CACHE / "environment.json").read_text())
    return dict(by_arm), audits, env


def resolve(name: str, by_arm: dict, env: dict) -> tuple[list[dict], str, str]:
    """(rows, display label, alignment level) for an arm name used in a pair."""
    if name.startswith("site_"):
        key = env["site_resolved"].get(name)
        if not key:
            return [], R.SITE_LABELS.get(name, name), "assay"
        return by_arm.get(f"site:{key}", []), R.SITE_LABELS.get(name, name), "assay"
    if name.startswith("spec:") or name.startswith("bundle:"):
        return by_arm.get(name, []), name.split(":", 1)[1], "episode"
    arm = R.ARMS.get(name)
    return by_arm.get(name, []), (arm["label"] if arm else name), "episode"


def to_assay_level(rows: list[dict]) -> list[dict]:
    """Collapse episode rows to one value per assay, matching the site's shape."""
    by_assay: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        if r["spearman"] is not None:
            by_assay[r["assay"]].append(r)
    out = []
    for assay, rs in by_assay.items():
        out.append({**rs[0], "cell": f"{assay}@site", "episode": assay, "draw": 0,
                    "spearman": st.mean(r["spearman"] for r in rs),
                    "n_draws_collapsed": len(rs)})
    return out


def align(a: list[dict], b: list[dict], la: str, lb: str):
    if la == "assay" or lb == "assay":
        return to_assay_level(a), to_assay_level(b), "assay"
    return a, b, "episode"


# --------------------------------------------------------------------------
# per-arm own coverage
# --------------------------------------------------------------------------

def own_row(exp: dict, name: str, rows: list[dict], audits: dict, env: dict,
            alignment: str, label: str) -> dict:
    scorable = [r for r in rows if r["spearman"] is not None]
    per_draw = C.per_draw_scores(scorable)
    arm = R.ARMS.get(name)
    a = audits.get(name, {})
    src = ("ours" if arm else ("site_v20260902" if name.startswith("site_")
                               else ("paper_bundle" if name.startswith("bundle:")
                                     else "ours_specialist")))
    return {
        "paper_section": exp["section"], "experiment": exp["id"],
        "experiment_title": exp["title"], "arm": name, "run_id": (arm or {}).get("run_id", ""),
        "arm_label": label, "model": (arm or {}).get("model", (scorable[0]["model"] if scorable else "")),
        "reasoning_effort": (arm or {}).get("effort", ""),
        "condition": (arm or {}).get("condition", (scorable[0]["condition"] if scorable else "")),
        "run_label": ";".join(sorted(a.get("run_labels_seen", {}))) or
                     (scorable[0]["run_label"] if scorable else ""),
        "result_source": src, "alignment_level": alignment,
        "prompt_version": ";".join(sorted(a.get("prompt_versions_seen", {}))),
        "n_prompt_hashes": a.get("prompt_sha_distinct", ""),
        "expected_cells": (arm or {}).get("expected", ""),
        "finished_records": a.get("finished_records", len(rows)),
        "scored_cells": len(scorable),
        "remaining_cells": max(0, a.get("remaining_cells", 0)) if arm else 0,
        "n_assays": len({r["assay"] for r in scorable}),
        "n_assays_all_three_draws": a.get("n_assays_all_three_draws", ""),
        "n_proteins": len({r["uniprot"] for r in scorable}),
        "aggregation": "PG-LLM nested macro per draw, then draw mean",
        "nested_macro_rho": C.nested_macro(scorable),
        "draw_SE": C.draw_se(scorable),
        "rho_draw1": per_draw.get(1), "rho_draw2": per_draw.get(2),
        "rho_draw3": per_draw.get(3), "rho_assay_level": per_draw.get(0),
        "snapshot_time": env["snapshot_taken_at"],
    }


# --------------------------------------------------------------------------
# comparisons
# --------------------------------------------------------------------------

def compare(exp: dict, hi: str, lo: str, by_arm, env, scope: str,
            extra_cells=None, n_boot=C.N_BOOT) -> dict:
    ra, la, aa = resolve(hi, by_arm, env)
    rb, lb, ab = resolve(lo, by_arm, env)
    ra2, rb2, level = align(ra, rb, aa, ab)
    rec = C.matched_delta(hi, ra2, lo, rb2, scope, extra_cells, n_boot=n_boot)
    arm_hi, arm_lo = R.ARMS.get(hi), R.ARMS.get(lo)
    rec.update({
        "paper_section": exp["section"], "experiment": exp["id"],
        "experiment_title": exp["title"],
        "arm_hi_label": la, "arm_lo_label": lb, "alignment": level,
        "arm_hi_source": "ours" if arm_hi else ("site_v20260902" if hi.startswith("site_") else "reference"),
        "arm_lo_source": "ours" if arm_lo else ("site_v20260902" if lo.startswith("site_") else "reference"),
        "arm_hi_run_id": (arm_hi or {}).get("run_id", ""), "arm_lo_run_id": (arm_lo or {}).get("run_id", ""),
        "arm_hi_effort": (arm_hi or {}).get("effort", ""), "arm_lo_effort": (arm_lo or {}).get("effort", ""),
        "cross_channel": bool((arm_hi is None) != (arm_lo is None)),
        "n_boot_requested": n_boot, "boot_seed": C.BOOT_SEED,
        "ci_method": "paired protein-level bootstrap, percentile 95%",
        "snapshot_time": env["snapshot_taken_at"],
    })
    return rec


def complete_cells_for(names: list[str], by_arm, env) -> set[str]:
    """Cells of assays where every episode-level arm answered all three draws."""
    ep_rows = []
    for n in names:
        rows, _l, lvl = resolve(n, by_arm, env)
        if lvl == "episode":
            ep_rows.append(rows)
    if not ep_rows:
        return set()
    return C.complete_assay_cells(ep_rows)


# --------------------------------------------------------------------------
# status
# --------------------------------------------------------------------------

def experiment_status(exp: dict, names: list[str], audits: dict, by_arm, env) -> dict:
    ours = [n for n in names if n in R.ARMS]
    exp_cells = sum(R.ARMS[n]["expected"] for n in ours)
    finished = sum(audits.get(n, {}).get("finished_records", 0) for n in ours)
    scored = sum(audits.get(n, {}).get("scored_cells", 0) for n in ours)
    empty = [n for n in ours if audits.get(n, {}).get("finished_records", 0) == 0]
    if not ours:
        status = "final_complete"
    elif empty:
        status = "blocked_invalid"
    elif finished < exp_cells:
        status = "provisional_partial"
    else:
        status = "final_complete"
    cov = {}
    for n in names:
        rows, _l, _lvl = resolve(n, by_arm, env)
        sc = [r for r in rows if r["spearman"] is not None]
        by_assay = defaultdict(set)
        for r in sc:
            by_assay[r["assay"]].add(r["draw"])
        cov[n] = {"scored_cells": len(sc), "n_assays": len(by_assay),
                  "n_assays_all_three_draws": sum(1 for v in by_assay.values() if len(v) >= 3)}
    return {"paper_section": exp["section"], "experiment": exp["id"],
            "experiment_title": exp["title"], "status": status,
            "arms_with_no_records": ";".join(empty),
            "expected_cells": exp_cells, "finished_records": finished,
            "scored_cells": scored, "remaining_cells": max(0, exp_cells - finished),
            "coverage_by_arm": cov, "snapshot_time": env["snapshot_taken_at"]}


# --------------------------------------------------------------------------
# per-experiment driver
# --------------------------------------------------------------------------

OWN_COLS = ["paper_section", "experiment", "experiment_title", "arm", "run_id", "arm_label",
            "model", "reasoning_effort", "condition", "run_label", "result_source",
            "alignment_level", "prompt_version", "n_prompt_hashes", "expected_cells",
            "finished_records", "scored_cells", "remaining_cells", "n_assays",
            "n_assays_all_three_draws", "n_proteins", "aggregation", "nested_macro_rho",
            "draw_SE", "rho_draw1", "rho_draw2", "rho_draw3", "rho_assay_level",
            "status", "snapshot_time"]

CMP_COLS = ["paper_section", "experiment", "experiment_title", "scope", "arm_hi",
            "arm_hi_label", "arm_hi_run_id", "arm_hi_effort", "arm_hi_source",
            "arm_lo", "arm_lo_label", "arm_lo_run_id", "arm_lo_effort", "arm_lo_source",
            "alignment", "cross_channel", "n_common_cells", "n_common_assays",
            "rho_hi", "rho_lo", "delta", "ci_lo", "ci_hi", "ci_excludes_zero",
            "n_proteins", "n_boot", "boot_seed", "ci_method", "note",
            "status", "snapshot_time"]


def run_experiment(exp: dict, by_arm, audits, env, n_boot) -> dict:
    d = C.OUT_ROOT / exp["id"]
    names = list(exp.get("arms", []))
    pairs = list(exp.get("pairs", []))
    if exp["kind"] == "se_minus_r":
        for _lab, se, r in exp["se_r_pairs"]:
            names += [se, r]
            pairs.append((se, r))
        for _lab, se, r in exp.get("site_fallback", []):
            names += [se, r]
            pairs.append((se, r))
    if exp["kind"] == "leaderboard":
        names += [f"spec:{s}" for s in exp["specialists"]] + exp.get("site_llm", [])
        for a in exp["arms"]:
            for s in exp["specialists"]:
                pairs.append((a, f"spec:{s}"))
            for s in exp.get("site_llm", []):
                pairs.append((a, s))
    if exp["kind"] == "postcutoff":
        names += ["bundle:gpt-5.6-sol-max", "bundle:VespaG", "bundle:ESM2-650M"]
        for a in exp["arms"]:
            pairs.append((a, "bundle:gpt-5.6-sol-max"))
            pairs.append((a, "bundle:VespaG"))
    for a, b in list(pairs):
        names += [a, b]
    names = list(dict.fromkeys(names))

    status = experiment_status(exp, names, audits, by_arm, env)

    # --- own coverage ---
    own = []
    for n in names:
        rows, lab, lvl = resolve(n, by_arm, env)
        if not rows:
            continue
        r = own_row(exp, n, rows, audits, env, lvl, lab)
        r["status"] = status["status"]
        own.append(r)
    C.write_csv(d / "own_coverage.csv", own, OWN_COLS)

    # --- matched ---
    matched = []
    for hi, lo in pairs:
        rec = compare(exp, hi, lo, by_arm, env, "matched_shared_coverage", None, n_boot)
        rec["status"] = status["status"]
        matched.append(rec)
    if exp.get("matched_all_arms") and len(names) > 2:
        cells = None
        for n in names:
            rows, _l, lvl = resolve(n, by_arm, env)
            if lvl != "episode":
                continue
            s = C.scorable_cells(rows)
            cells = s if cells is None else (cells & s)
        if cells:
            for hi, lo in pairs:
                # this common set is episode-level; an assay-level pair cannot use it
                if resolve(hi, by_arm, env)[2] != "episode" or \
                        resolve(lo, by_arm, env)[2] != "episode":
                    continue
                rec = compare(exp, hi, lo, by_arm, env, "matched_all_arms_common",
                              cells, n_boot)
                rec["status"] = status["status"]
                matched.append(rec)
            status["n_all_arms_common_cells"] = len(cells)
    C.write_csv(d / "matched_comparison.csv", matched, CMP_COLS)

    # --- three-draw sensitivity ---
    sens = []
    complete = complete_cells_for(names, by_arm, env)
    status["n_complete_three_draw_cells"] = len(complete)
    status["n_complete_three_draw_assays"] = len({c.rsplit("_n50_b", 1)[0] for c in complete})
    if exp.get("pairwise_complete_draws"):
        complete_sets = [(hi, lo, complete_cells_for([hi, lo], by_arm, env))
                         for hi, lo in pairs]
    else:
        complete_sets = [(hi, lo, complete) for hi, lo in pairs]
    for hi, lo, pair_complete in complete_sets:
        if pair_complete:
            assays = {c.rsplit("_n50_b", 1)[0] for c in pair_complete}
            _ra, _la, aa = resolve(hi, by_arm, env)
            _rb, _lb, ab = resolve(lo, by_arm, env)
            cells = pair_complete if (aa == "episode" and ab == "episode") \
                else {f"{a}@site" for a in assays}
            rec = compare(exp, hi, lo, by_arm, env, "complete_three_draw_assays",
                          cells, n_boot)
            rec["status"] = status["status"]
            sens.append(rec)
    C.write_csv(d / "complete_assays_sensitivity.csv", sens, CMP_COLS)

    # --- coverage and failures ---
    cov = []
    for n in names:
        rows, lab, _lvl = resolve(n, by_arm, env)
        if not rows:
            continue
        a = audits.get(n, {})
        counts = Counter(r["status"] for r in rows)
        for stat, k in sorted(counts.items()):
            cov.append({"paper_section": exp["section"], "experiment": exp["id"],
                        "arm": n, "arm_label": lab,
                        "run_id": R.ARMS.get(n, {}).get("run_id", ""),
                        "status_or_failure": stat, "n": k,
                        "scored_not_zero_filled": "yes",
                        "expected_cells": R.ARMS.get(n, {}).get("expected", ""),
                        "finished_records": a.get("finished_records", len(rows)),
                        "remaining_cells": max(0, a.get("remaining_cells", 0)) if n in R.ARMS else 0,
                        "snapshot_time": env["snapshot_taken_at"]})
        for fk, k in sorted(a.get("failure_kinds", {}).items()):
            cov.append({"paper_section": exp["section"], "experiment": exp["id"],
                        "arm": n, "arm_label": lab,
                        "run_id": R.ARMS.get(n, {}).get("run_id", ""),
                        "status_or_failure": f"failure_kind:{fk}", "n": k,
                        "scored_not_zero_filled": "yes",
                        "expected_cells": R.ARMS.get(n, {}).get("expected", ""),
                        "finished_records": a.get("finished_records", len(rows)),
                        "remaining_cells": max(0, a.get("remaining_cells", 0)),
                        "snapshot_time": env["snapshot_taken_at"]})
    C.write_csv(d / "coverage_and_failures.csv", cov)

    # --- episode scores ---
    eps = []
    for n in names:
        rows, _lab, _lvl = resolve(n, by_arm, env)
        eps += rows
    C.write_csv(d / "episode_scores.csv", eps,
                ["arm", "run_id", "benchmark", "cell", "assay", "draw", "uniprot",
                 "function", "spearman", "status", "failure_kind", "model", "effort",
                 "condition", "run_label", "prompt_version", "prompt_sha",
                 "parse_path", "n_explicit", "source", "source_path"])

    audit = {"experiment": exp["id"], "paper_section": exp["section"],
             "title": exp["title"], "why": exp.get("why", ""),
             "kind": exp["kind"], "benchmark": exp["benchmark"],
             "arms": names, "pairs": [list(p) for p in pairs],
             "status": status,
             "aggregation": "PG-LLM nested macro within each draw, then mean of draws",
             "failure_policy": "failures excluded from scores and counted separately; never imputed as 0",
             "ci": {"method": "paired protein-level bootstrap", "n_boot": n_boot,
                    "seed": C.BOOT_SEED, "interval": "percentile 95%",
                    "resampling_unit": "protein; all assays and all draws of a protein move together"},
             "arm_provenance": {n: audits.get(n, {}) for n in names if n in audits},
             "snapshot_time": env["snapshot_taken_at"]}
    C.write_json(d / "audit.json", audit)

    _report(exp, d, own, matched, sens, status, env)
    return {"own": own, "matched": matched, "sens": sens, "status": status,
            "names": names, "pairs": pairs}


def _report(exp, d, own, matched, sens, status, env):
    t = [f"# {exp['id']}　{exp['section']}　{exp['title']}", "",
         f"- 状态 **{status['status']}**",
         f"- 快照时间 `{env['snapshot_taken_at']}`",
         f"- 聚合口径：PG-LLM 嵌套宏平均（draw 内 assay→protein→5 类等权），再对 draw 取均值",
         f"- 失败（拒答 / safety block / overflow / timeout / 不可解析）一律排除并单独统计，不记 0",
         f"- 期望 cell {status['expected_cells']}，已落盘 {status['finished_records']}，"
         f"可评分 {status['scored_cells']}，剩余 {status['remaining_cells']}", ""]
    if exp.get("why"):
        t += [exp["why"], ""]
    if status["status"] == "provisional_partial":
        t += ["> **阶段性结果，非最终结论。** 本实验仍有 cell 未跑完，下表数字随剩余 "
              "cell 落盘会变化，不得外推最终成绩。", ""]
    t += ["## 主表 / own coverage", "",
          "| 臂 | run id | 来源 | 口径 | 可评分 | assay | 三 draw 全 | ρ (nested macro) | draw 间 SE |",
          "|---|---|---|---|---:|---:|---:|---:|---:|"]
    for r in sorted(own, key=lambda r: -(r["nested_macro_rho"] or -9)):
        t.append(f"| {r['arm_label']} | {r['run_id']} | {r['result_source']} | "
                 f"{r['alignment_level']} | {r['scored_cells']} | {r['n_assays']} | "
                 f"{r['n_assays_all_three_draws']} | {C.f4(r['nested_macro_rho'])} | "
                 f"{C.f4(r['draw_SE'])} |")
    t += ["", "## 共同集合 / matched shared coverage", "",
          "| 比较 | 口径 | 共同 cell | 共同 assay | ρ 高 | ρ 低 | 差 | 95% CI | 跨零 |",
          "|---|---|---:|---:|---:|---:|---:|---|---|"]
    for r in matched:
        if r["delta"] is None:
            t.append(f"| {r['arm_hi_label']} − {r['arm_lo_label']} | {r['alignment']} | "
                     f"{r['n_common_cells']} | {r['n_common_assays']} | — | — | — | — | "
                     f"{r['note']} |")
            continue
        ci = "—" if r["ci_lo"] is None else f"[{r['ci_lo']:+.4f}, {r['ci_hi']:+.4f}]"
        z = "—" if r["ci_excludes_zero"] is None else ("不跨零" if r["ci_excludes_zero"] else "跨零")
        t.append(f"| {r['arm_hi_label']} − {r['arm_lo_label']} | {r['alignment']}"
                 f"{' · 跨通道' if r['cross_channel'] else ''} | {r['n_common_cells']} | "
                 f"{r['n_common_assays']} | {C.f4(r['rho_hi'])} | {C.f4(r['rho_lo'])} | "
                 f"{r['delta']:+.4f} | {ci} | {z} |")
    t += ["", "## 严格敏感性：只保留各臂三个 draw 都成功的 assay", ""]
    if not sens:
        t += ["无（本实验没有 episode 级共同三 draw assay）。", ""]
    else:
        t += [f"共同三 draw assay {status.get('n_complete_three_draw_assays', 0)} 个"
              f"（{status.get('n_complete_three_draw_cells', 0)} 个 cell）。", "",
              "| 比较 | 共同 cell | 差 | 95% CI |", "|---|---:|---:|---|"]
        for r in sens:
            if r["delta"] is None:
                t.append(f"| {r['arm_hi_label']} − {r['arm_lo_label']} | "
                         f"{r['n_common_cells']} | — | {r['note']} |")
                continue
            ci = "—" if r["ci_lo"] is None else f"[{r['ci_lo']:+.4f}, {r['ci_hi']:+.4f}]"
            t.append(f"| {r['arm_hi_label']} − {r['arm_lo_label']} | {r['n_common_cells']} | "
                     f"{r['delta']:+.4f} | {ci} |")
    t += ["", "## 可追溯性", "",
          "- 每个数字的来源 episode 在 `episode_scores.csv`（含 `source_path` 指向原始 JSON）",
          "- 覆盖与失败分布在 `coverage_and_failures.csv`",
          "- 完整口径、bootstrap 参数、逐臂 provenance 在 `audit.json`", ""]
    C.write_text(d / "report.md", "\n".join(t))


# --------------------------------------------------------------------------
# experiment 1.2 extra: who received the evidence
# --------------------------------------------------------------------------

def dose_subsets(by_arm, env, out_dir: Path):
    """Score each dose arm on the evidenced and non-evidenced candidates apart.

    The all-50 column of a dose arm is close to arithmetic by construction. The
    question that is not arithmetic is whether candidates that got nothing
    improved because *other* candidates in the same question got evidence.
    """
    mf_path = C.META / "dose_gradient_manifest.json"
    if not mf_path.is_file():
        return []
    mf = json.loads(mf_path.read_text())
    meta = C.load_assay_meta()
    arms = [("0% (R)", "gpt56_med_R"), ("25%", "dose25"), ("50%", "dose50"),
            ("75%", "dose75"), ("100% (SE)", "gpt56_med_SE")]
    from audited_parser import parse_ranking_audited
    import math as _m
    from src import prompt as pg_prompt

    # the evidenced/non-evidenced split is a property of the episode's seed,
    # taken from the 50% dose so all five arms are sliced identically
    kept_of = {ep: set(rec["doses"]["50"]["kept"]) for ep, rec in mf["episodes"].items()}
    rows_out = []
    per_arm: dict[str, dict[str, list]] = {}
    for label, key in arms:
        rows = by_arm.get(key, [])
        acc = {"all": [], "evid": [], "noevid": []}
        for r in rows:
            if r["spearman"] is None or r["cell"] not in kept_of:
                continue
            path = C.ROOT / r["source_path"]
            rec = json.loads(path.read_text(encoding="utf-8"))
            text = str(rec.get("result_text") or "")
            assay, draw = r["cell"].rsplit("_n50_b", 1)
            variants, labels = C.main_truth(assay, draw)
            ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
            ranking = parse_ranking_audited(text, ids).ranking
            if ranking is None:
                continue
            pos = {m: i for i, m in enumerate(ranking)}
            truth = {m: float(labels[v["id"]]) for m, v in zip(ids, variants)}
            kept = kept_of[r["cell"]]

            def sub(sel):
                if len(sel) < 3:
                    return None
                rho = pg_prompt.spearman([-pos[m] for m in sel], [truth[m] for m in sel])
                return rho if _m.isfinite(rho) else None

            base = {k: r[k] for k in ("assay", "draw", "uniprot", "function", "cell")}
            for name, sel in (("all", ids),
                              ("evid", [m for m in ids if m in kept]),
                              ("noevid", [m for m in ids if m not in kept])):
                acc[name].append({**base, "spearman": sub(sel)})
        per_arm[key] = acc
        vals = {k: C.nested_macro([x for x in v if x["spearman"] is not None])
                for k, v in acc.items()}
        rows_out.append({"dose": label, "arm": key,
                         "n_scored": len(acc["all"]),
                         "rho_all50": vals["all"], "rho_evidenced": vals["evid"],
                         "rho_non_evidenced": vals["noevid"],
                         "split_source": "50% dose kept-set, seed derived from episode id",
                         "snapshot_time": env["snapshot_taken_at"]})
    # paired deltas of the non-evidenced subset against the 0% arm
    base = per_arm.get("gpt56_med_R", {}).get("noevid", [])
    for label, key in arms[1:]:
        cur = per_arm.get(key, {}).get("noevid", [])
        rec = C.matched_delta(key, [x for x in cur if x["spearman"] is not None],
                              "gpt56_med_R", [x for x in base if x["spearman"] is not None],
                              "non_evidenced_subset_vs_R")
        rec["dose"] = label
        rows_out.append({"dose": label, "arm": key, "n_scored": rec["n_common_cells"],
                         "rho_all50": None, "rho_evidenced": None,
                         "rho_non_evidenced": rec["rho_hi"],
                         "non_evidenced_delta_vs_R": rec["delta"],
                         "ci_lo": rec["ci_lo"], "ci_hi": rec["ci_hi"],
                         "split_source": "paired protein bootstrap on the shared cells",
                         "snapshot_time": env["snapshot_taken_at"]})
    C.write_csv(out_dir / "dose_subset_scores.csv", rows_out)
    return rows_out


# --------------------------------------------------------------------------
# cross-model sensitivity for 3.1
# --------------------------------------------------------------------------

def se_minus_r_common(exp, by_arm, env, n_boot, out_dir: Path):
    """Every model's SE-R recomputed on the assays all the models share."""
    pairs = [(lab, se, r) for lab, se, r in exp["se_r_pairs"]]
    sets = []
    for _lab, se, r in pairs:
        a = C.scorable_cells(by_arm.get(se, []))
        b = C.scorable_cells(by_arm.get(r, []))
        if a and b:
            sets.append(a & b)
    common = set.intersection(*sets) if sets else set()
    rows = []
    for lab, se, r in pairs:
        rec = compare(exp, se, r, by_arm, env, "all_models_common_assays",
                      common or None, n_boot)
        rec["model_label"] = lab
        rows.append(rec)
    C.write_csv(out_dir / "se_minus_r_all_models_common.csv", rows,
                ["model_label"] + CMP_COLS)
    return rows, common


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n-boot", type=int, default=C.N_BOOT)
    ap.add_argument("--only", nargs="*", help="只跑这些实验 id")
    args = ap.parse_args()

    by_arm, audits, env = load_cache()
    exps = [e for e in R.EXPERIMENTS if not args.only or e["id"] in args.only]

    all_own, all_cmp, all_status = [], [], []
    manifest = {"snapshot_taken_at": env["snapshot_taken_at"],
                "aggregation": "PG-LLM nested macro within each draw, then the mean of the draws",
                "failure_policy": "excluded and counted; never imputed as 0",
                "bootstrap": {"n": args.n_boot, "seed": C.BOOT_SEED,
                              "unit": "protein", "interval": "percentile 95%"},
                "site_data_version": "site_v20260902 (v=20260902gemini38)",
                "site_resolved_keys": env["site_resolved"],
                "experiments": {}}
    for exp in exps:
        t0 = time.time()
        res = run_experiment(exp, by_arm, audits, env, args.n_boot)
        if exp["kind"] == "dose":
            dose_subsets(by_arm, env, C.OUT_ROOT / exp["id"])
        if exp["kind"] == "se_minus_r":
            rows, common = se_minus_r_common(exp, by_arm, env, args.n_boot,
                                             C.OUT_ROOT / exp["id"])
            res["status"]["n_all_models_common_cells"] = len(common)
        all_own += res["own"]
        all_cmp += res["matched"] + res["sens"]
        all_status.append(res["status"])
        manifest["experiments"][exp["id"]] = {
            "section": exp["section"], "title": exp["title"], "kind": exp["kind"],
            "benchmark": exp["benchmark"], "arms": res["names"],
            "pairs": [list(p) for p in res["pairs"]],
            "status": res["status"]["status"],
            "alignment_levels": {n: resolve(n, by_arm, env)[2] for n in res["names"]},
            "directory": f"results/new_stage2/paper_v2_analysis/{exp['id']}",
        }
        print(f"{exp['id']:12s} {res['status']['status']:20s} "
              f"臂 {len(res['own'])}  比较 {len(res['matched'])}  ({time.time()-t0:.0f}s)")

    C.write_csv(C.OUT_ROOT / "paper_master_table.csv", all_own, OWN_COLS)
    C.write_csv(C.OUT_ROOT / "paper_all_paired_comparisons.csv", all_cmp, CMP_COLS)
    C.write_csv(C.OUT_ROOT / "paper_experiment_status.csv",
                [{k: (json.dumps(v, ensure_ascii=False) if isinstance(v, dict) else v)
                  for k, v in s.items()} for s in all_status])
    C.write_json(C.OUT_ROOT / "paper_alignment_manifest.json", manifest)
    _warnings(audits, all_cmp, all_own, env)
    _summary(all_own, all_cmp, all_status, env)
    return 0


def _warnings(audits, cmps, own, env):
    w = []

    def add(sev, scope, kind, detail):
        w.append({"severity": sev, "scope": scope, "warning": kind, "detail": detail,
                  "snapshot_time": env["snapshot_taken_at"]})

    for key, a in audits.items():
        for field, name in (("run_labels_seen", "run_label"), ("models_seen", "model_requested"),
                            ("efforts_seen", "reasoning_effort"),
                            ("prompt_versions_seen", "prompt_version")):
            vals = {k: v for k, v in a.get(field, {}).items() if k not in ("None", "")}
            if len(vals) > 1:
                add("high", key, f"mixed_{name}", json.dumps(vals, ensure_ascii=False))
        if a.get("duplicate_cells"):
            both = [d for d in a["duplicate_cells"]
                    if d.get("kept_scorable") and d.get("dropped_scorable")]
            add("high" if both else "medium", key, "duplicate_records",
                f"{len(a['duplicate_cells'])} 个 cell 在多个分片里都有记录，"
                f"其中 {len(both)} 个两边都可评分；保留顺序见 registry.roots")
        if a.get("unexpected_cells"):
            add("medium", key, "cells_outside_frozen_list",
                f"{len(a['unexpected_cells'])} 个目录不在冻结 episode 清单内，已排除")
        if a.get("unreadable"):
            add("high", key, "unreadable_json", f"{a['unreadable']} 个记录无法解析")
        if a.get("n_ranking_incomplete"):
            add("medium", key, "incomplete_ranking",
                f"{a['n_ranking_incomplete']} 条输出的显式排名不足 50 项，"
                f"由 audited parser 补齐并记录")
        if a.get("prompt_sha_distinct") and a.get("finished_records") and \
                a["prompt_sha_distinct"] < a["finished_records"]:
            add("medium", key, "repeated_prompt_hash",
                f"{a['finished_records']} 条记录只有 {a['prompt_sha_distinct']} 个不同的 "
                f"prompt 哈希——同一题被重复提交，或 prompt 未随 episode 变化")
        exp_n = R.ARMS.get(key, {}).get("expected")
        if exp_n and a.get("finished_records", 0) < exp_n:
            add("medium", key, "incomplete_arm",
                f"{a['finished_records']}/{exp_n} 已落盘，剩余 {exp_n - a['finished_records']}")
    for r in cmps:
        if r.get("cross_channel"):
            add("high", r["experiment"], "cross_channel_comparison",
                f"{r['arm_hi_label']} vs {r['arm_lo_label']}：一侧自跑、一侧论文站点，"
                f"通道不同，差值按已测偏差会被系统性压低，只能当下界")
        if r.get("alignment") == "assay":
            add("medium", r["experiment"], "assay_level_alignment",
                f"{r['arm_hi_label']} vs {r['arm_lo_label']}：站点只发布 assay 级分数，"
                f"无法做 episode 级配对；三 draw 敏感性只能约束我们这一侧")
        if r.get("arm_hi_effort") and r.get("arm_lo_effort") and \
                r["arm_hi_effort"] != r["arm_lo_effort"]:
            add("medium", r["experiment"], "effort_mismatch",
                f"{r['arm_hi_label']}({r['arm_hi_effort']}) vs "
                f"{r['arm_lo_label']}({r['arm_lo_effort']})：档位不同，须在文中写明")
        if r.get("note"):
            add("medium", r["experiment"], "comparison_not_reported",
                f"{r['arm_hi_label']} vs {r['arm_lo_label']}：{r['note']}")
    for r in own:
        if r["scored_cells"] and r["n_assays"] < 60 and r["result_source"] == "ours":
            add("medium", r["experiment"], "thin_assay_coverage",
                f"{r['arm_label']} 只覆盖 {r['n_assays']} 个 assay，绝对分数受子集难度影响大")
    C.write_csv(C.OUT_ROOT / "paper_data_quality_warnings.csv", w)


def _summary(own, cmps, status, env):
    t = ["# 论文 v2 全实验结果汇总", "",
         f"快照时间 `{env['snapshot_taken_at']}`。", "",
         "聚合：PG-LLM 嵌套宏平均（draw 内 assay→protein→五个功能类别等权），再对 draw 取均值。",
         "失败、拒答、safety block、overflow、timeout 与不可解析输出一律排除并单独统计，绝不记 0。",
         f"配对差值：按 protein 重采样的 bootstrap，{C.N_BOOT} 次，percentile 95% CI，"
         f"seed {C.BOOT_SEED}；同一 protein 的所有 assay 与所有 draw 一起重采样。", "",
         "## 实验状态", "",
         "| 实验 | 小节 | 名称 | 状态 | 期望 cell | 已落盘 | 可评分 | 剩余 |",
         "|---|---|---|---|---:|---:|---:|---:|"]
    for s in status:
        t.append(f"| {s['experiment']} | {s['paper_section']} | {s['experiment_title']} | "
                 f"**{s['status']}** | {s['expected_cells']} | {s['finished_records']} | "
                 f"{s['scored_cells']} | {s['remaining_cells']} |")
    t += ["", "## 主表 / own coverage（每个臂用自己全部可评分 episode）", "",
          "| 实验 | 臂 | run id | 来源 | 口径 | 可评分 | assay | ρ | draw 间 SE | 状态 |",
          "|---|---|---|---|---|---:|---:|---:|---:|---|"]
    for r in own:
        t.append(f"| {r['experiment']} | {r['arm_label']} | {r['run_id']} | "
                 f"{r['result_source']} | {r['alignment_level']} | {r['scored_cells']} | "
                 f"{r['n_assays']} | {C.f4(r['nested_macro_rho'])} | {C.f4(r['draw_SE'])} | "
                 f"{r['status']} |")
    t += ["", "## 共同集合配对差值（只列 matched_shared_coverage 口径）", "",
          "| 实验 | 比较 | 口径 | 共同 cell | 差 | 95% CI | 状态 |",
          "|---|---|---|---:|---:|---|---|"]
    for r in cmps:
        if r["scope"] != "matched_shared_coverage" or r["delta"] is None:
            continue
        ci = "—" if r["ci_lo"] is None else f"[{r['ci_lo']:+.4f}, {r['ci_hi']:+.4f}]"
        t.append(f"| {r['experiment']} | {r['arm_hi_label']} − {r['arm_lo_label']} | "
                 f"{r['alignment']}{' · 跨通道' if r['cross_channel'] else ''} | "
                 f"{r['n_common_cells']} | {r['delta']:+.4f} | {ci} | {r['status']} |")
    t += ["", "## 读法", "",
          "- `status=provisional_partial` 的行是阶段性数字，不得写成最终结论，也不得外推。",
          "- `alignment=assay` 的比较只能在 assay 层配对：排行榜站点不发布 draw 级明细。",
          "- `cross_channel` 的比较一侧自跑、一侧取自论文站点，差值是下界。",
          "- 所有数字可经各实验目录的 `episode_scores.csv` 回溯到原始 JSON。", ""]
    C.write_text(C.OUT_ROOT / "paper_results_summary.md", "\n".join(t))


if __name__ == "__main__":
    raise SystemExit(main())
