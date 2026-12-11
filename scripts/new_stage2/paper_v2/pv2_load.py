#!/usr/bin/env python
"""Turn result directories into scored rows, under a frozen snapshot.

One row per (arm, cell). A cell is an episode on the main benchmark
(`<assay>_n50_b<draw>`) or an oracle/seed pair on the post-cutoff set
(`<oracle_id>__seed<n>`). Rows that could not be scored keep `spearman=None`
and carry the reason, so coverage and failure tables are built from the same
objects the scores are.
"""
from __future__ import annotations

import json
import statistics as st
from collections import Counter, defaultdict
from pathlib import Path

import pv2_core as C
from pv2_core import ROOT, BUNDLE, sha16
import pv2_registry as R

SNAPSHOT_PATH = C.OUT_ROOT / "snapshot_manifest.json"


# --------------------------------------------------------------------------
# snapshot
# --------------------------------------------------------------------------

def all_result_roots() -> list[Path]:
    roots = []
    for arm in R.ARMS.values():
        roots += [ROOT / r for r in arm["roots"]]
    roots += [ROOT / r for r in R.QUARANTINED]
    return roots


def build_snapshot() -> C.Snapshot:
    return C.Snapshot.build(all_result_roots())


def load_snapshot() -> C.Snapshot:
    return C.Snapshot.from_json(json.loads(SNAPSHOT_PATH.read_text()))


# --------------------------------------------------------------------------
# reading one record
# --------------------------------------------------------------------------

def read_record(path: Path) -> dict | None:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def _base_row(arm: dict, cell: str, assay: str, draw: int, uni: str, fn: str) -> dict:
    return {"arm": arm["key"], "run_id": arm["run_id"], "label": arm["label"],
            "model": arm["model"], "effort": arm["effort"],
            "condition": arm["condition"], "benchmark": arm["benchmark"],
            "cell": cell, "episode": cell, "assay": assay, "draw": draw,
            "uniprot": uni, "function": fn, "spearman": None,
            "status": "missing_record", "failure_kind": "",
            "run_label": "", "prompt_version": "", "prompt_sha": "",
            "parse_path": "", "n_explicit": "", "source": "ours", "source_path": ""}


# --------------------------------------------------------------------------
# main benchmark
# --------------------------------------------------------------------------

def load_main_arm(arm: dict, snap: C.Snapshot, meta: dict, episodes: list[str]):
    """Rows for one main-benchmark arm, plus the audit facts about it."""
    audit = {"arm": arm["key"], "run_id": arm["run_id"], "label": arm["label"],
             "roots": arm["roots"], "expected_cells": arm["expected"],
             "run_labels_seen": Counter(), "models_seen": Counter(),
             "efforts_seen": Counter(), "prompt_versions_seen": Counter(),
             "channels_seen": Counter(), "outcomes": Counter(),
             "failure_kinds": Counter(), "duplicate_cells": [],
             "unexpected_cells": [], "unreadable": 0,
             "prompt_sha_distinct": 0, "n_ranking_incomplete": 0}
    known = set(episodes)
    prompt_shas = set()
    rows = {}
    for root_rel in arm["roots"]:
        root = ROOT / root_rel
        if not root.is_dir():
            continue
        for ep_dir in sorted(p for p in root.iterdir() if p.is_dir() and not p.name.startswith("_")):
            cell = ep_dir.name
            f = ep_dir / f"{arm['condition']}.json"
            if not snap.has(f):
                continue
            if cell not in known:
                audit["unexpected_cells"].append(cell)
                continue
            assay, draw = cell.rsplit("_n50_b", 1)
            uni, fn = meta[assay]
            row = _base_row(arm, cell, assay, int(draw), uni, fn)
            row["source_path"] = str(f.relative_to(ROOT))
            rec = read_record(f)
            if rec is None:
                audit["unreadable"] += 1
                row["status"] = "unreadable_json"
            else:
                audit["run_labels_seen"][str(rec.get("run_label"))] += 1
                audit["models_seen"][str(rec.get("model_requested"))] += 1
                audit["efforts_seen"][str(rec.get("reasoning_effort_requested"))] += 1
                audit["prompt_versions_seen"][str(rec.get("prompt_version"))] += 1
                audit["channels_seen"][str(rec.get("channel"))] += 1
                outcome = str(rec.get("outcome") or "call_failed")
                audit["outcomes"][outcome] += 1
                if rec.get("failure_kind"):
                    audit["failure_kinds"][str(rec["failure_kind"])] += 1
                row["run_label"] = str(rec.get("run_label") or "")
                row["prompt_version"] = str(rec.get("prompt_version") or "")
                up = rec.get("user_prompt")
                if isinstance(up, str) and up:
                    row["prompt_sha"] = sha16(up)
                    prompt_shas.add(row["prompt_sha"])
                row["failure_kind"] = str(rec.get("failure_kind") or "")
                text = str(rec.get("result_text") or rec.get("result") or "")
                if outcome != "completed":
                    row["status"] = outcome
                elif not text.strip():
                    row["status"] = "empty_output"
                else:
                    rho, diag = C.score_main_record(text, assay, draw)
                    row["parse_path"] = diag.get("parse_path", "")
                    row["n_explicit"] = diag.get("n_explicit", "")
                    if diag.get("n_explicit", 0) and diag["n_explicit"] < 50:
                        audit["n_ranking_incomplete"] += 1
                    if rho is None:
                        row["status"] = "unparseable_ranking"
                    else:
                        row["spearman"] = rho
                        row["status"] = "ok"
            if cell in rows:
                prev = rows[cell]
                audit["duplicate_cells"].append(
                    {"cell": cell, "kept": prev["source_path"], "dropped": row["source_path"],
                     "kept_scorable": prev["spearman"] is not None,
                     "dropped_scorable": row["spearman"] is not None,
                     "delta": (None if prev["spearman"] is None or row["spearman"] is None
                               else prev["spearman"] - row["spearman"])})
                if prev["spearman"] is None and row["spearman"] is not None:
                    rows[cell] = row  # an earlier shard that failed yields to one that did not
            else:
                rows[cell] = row
    audit["prompt_sha_distinct"] = len(prompt_shas)
    audit["finished_records"] = sum(audit["outcomes"].values())
    out = list(rows.values())
    audit["scored_cells"] = sum(1 for r in out if r["spearman"] is not None)
    audit["remaining_cells"] = arm["expected"] - audit["finished_records"]
    audit["n_assays_covered"] = len({r["assay"] for r in out if r["spearman"] is not None})
    by_assay = defaultdict(set)
    for r in out:
        if r["spearman"] is not None:
            by_assay[r["assay"]].add(r["draw"])
    audit["n_assays_all_three_draws"] = sum(1 for v in by_assay.values() if len(v) >= 3)
    return out, audit


# --------------------------------------------------------------------------
# post-cutoff benchmark
# --------------------------------------------------------------------------

def postcutoff_meta():
    sg = json.loads((BUNDLE / "evaluator-bundle/metadata/study-group-mapping.json").read_text())
    return {r["oracle_id"]: r["study_group_id"] for r in sg}


def _pc_truth(oid: str, seed: int):
    panel = json.loads((BUNDLE / f"evaluator-bundle/panels/seed{seed}" / f"{oid}.json").read_text())
    labels = json.loads((BUNDLE / f"answer-key/labels/seed{seed}" / f"{oid}.json").read_text())
    ids = [c["id"] for c in panel["candidates"]]
    lab = {r["id"]: float(r["fitness"]) for r in labels["labels"]}
    return ids, lab


def load_postcutoff_arm(arm: dict, snap: C.Snapshot, group_of: dict, cells: list[str]):
    audit = {"arm": arm["key"], "run_id": arm["run_id"], "label": arm["label"],
             "roots": arm["roots"], "expected_cells": arm["expected"],
             "run_labels_seen": Counter(), "models_seen": Counter(),
             "efforts_seen": Counter(), "prompt_versions_seen": Counter(),
             "channels_seen": Counter(), "outcomes": Counter(),
             "failure_kinds": Counter(), "duplicate_cells": [],
             "unexpected_cells": [], "unreadable": 0,
             "prompt_sha_distinct": 0, "n_ranking_incomplete": 0}
    rows = {}
    prompt_shas = set()
    known = set(cells)
    for root_rel in arm["roots"]:
        root = ROOT / root_rel
        if not root.is_dir():
            continue
        for ep_dir in sorted(p for p in root.iterdir() if p.is_dir() and not p.name.startswith("_")):
            cell = ep_dir.name
            f = ep_dir / f"{arm['condition']}.json"
            if not snap.has(f):
                continue
            if cell not in known:
                audit["unexpected_cells"].append(cell)
                continue
            oid, seed = cell.rsplit("__seed", 1)
            seed = int(seed)
            row = _base_row(arm, cell, oid, seed, group_of.get(oid, "?"), "postcutoff")
            row["source_path"] = str(f.relative_to(ROOT))
            rec = read_record(f)
            if rec is None:
                audit["unreadable"] += 1
                row["status"] = "unreadable_json"
            else:
                audit["run_labels_seen"][str(rec.get("run_label"))] += 1
                audit["models_seen"][str(rec.get("model_requested"))] += 1
                audit["efforts_seen"][str(rec.get("reasoning_effort_requested"))] += 1
                audit["prompt_versions_seen"][str(rec.get("prompt_version"))] += 1
                audit["channels_seen"][str(rec.get("channel"))] += 1
                outcome = str(rec.get("outcome") or "call_failed")
                audit["outcomes"][outcome] += 1
                if rec.get("failure_kind"):
                    audit["failure_kinds"][str(rec["failure_kind"])] += 1
                row["run_label"] = str(rec.get("run_label") or "")
                row["prompt_version"] = str(rec.get("prompt_version") or "")
                up = rec.get("user_prompt")
                if isinstance(up, str) and up:
                    row["prompt_sha"] = sha16(up)
                    prompt_shas.add(row["prompt_sha"])
                text = str(rec.get("result_text") or "")
                if outcome != "completed":
                    row["status"] = outcome
                elif not text.strip():
                    row["status"] = "empty_output"
                else:
                    ids, lab = _pc_truth(oid, seed)
                    from audited_parser import parse_ranking_audited
                    p = parse_ranking_audited(text, ids)
                    row["parse_path"] = p.path
                    row["n_explicit"] = p.n_explicit
                    rho = C.spearman_of_ranking(p.ranking, ids, [lab[i] for i in ids])
                    if rho is None:
                        row["status"] = "unparseable_ranking"
                    else:
                        row["spearman"] = rho
                        row["status"] = "ok"
            rows.setdefault(cell, row)
    audit["prompt_sha_distinct"] = len(prompt_shas)
    audit["finished_records"] = sum(audit["outcomes"].values())
    out = list(rows.values())
    audit["scored_cells"] = sum(1 for r in out if r["spearman"] is not None)
    audit["remaining_cells"] = arm["expected"] - audit["finished_records"]
    audit["n_assays_covered"] = len({r["assay"] for r in out if r["spearman"] is not None})
    by_assay = defaultdict(set)
    for r in out:
        if r["spearman"] is not None:
            by_assay[r["assay"]].add(r["draw"])
    audit["n_assays_all_three_draws"] = sum(1 for v in by_assay.values() if len(v) >= 3)
    return out, audit


def postcutoff_reference_rows(group_of: dict, cells: list[str]) -> dict[str, list[dict]]:
    """The paper's own per-episode outputs and the two shipped baselines."""
    known = set(cells)
    out: dict[str, list[dict]] = defaultdict(list)

    def row(model, oid, seed, rho, src):
        return {"arm": f"bundle:{model}", "run_id": "paper", "label": f"{model} (paper bundle)",
                "model": model, "effort": "", "condition": "R", "benchmark": "postcutoff",
                "cell": f"{oid}__seed{seed}", "episode": f"{oid}__seed{seed}",
                "assay": oid, "draw": int(seed), "uniprot": group_of.get(oid, "?"),
                "function": "postcutoff", "spearman": rho, "status": "ok",
                "failure_kind": "", "run_label": "temporal-bundle-v1",
                "prompt_version": "", "prompt_sha": "", "parse_path": "", "n_explicit": "",
                "source": "paper_bundle", "source_path": src}

    src = "data/pg_llm/proteingym-llm-temporal-evaluation-complete-v1/evaluator-bundle/model-outputs/episodes.jsonl"
    for line in (ROOT / src).open():
        rec = json.loads(line)
        cell = f"{rec['oracle_id']}__seed{rec['seed']}"
        if cell not in known or rec.get("spearman") is None:
            continue
        out[rec["model"]].append(row(rec["model"], rec["oracle_id"], int(rec["seed"]),
                                     float(rec["spearman"]), src))

    from scipy.stats import spearmanr
    for fname, label in (("vespag-predictions.jsonl", "VespaG"),
                         ("esm2-650m-predictions.jsonl", "ESM2-650M")):
        rel = f"data/pg_llm/proteingym-llm-temporal-evaluation-complete-v1/evaluator-bundle/baselines/{fname}"
        preds: dict[tuple[str, int], dict[str, float]] = defaultdict(dict)
        for line in (ROOT / rel).open():
            r = json.loads(line)
            cell = f"{r['oracle_id']}__seed{r['seed']}"
            if cell in known:
                preds[(r["oracle_id"], int(r["seed"]))][r["candidate_id"]] = float(r["prediction"])
        for (oid, seed), cand in preds.items():
            _ids, lab = _pc_truth(oid, seed)
            ids = sorted(set(cand) & set(lab))
            if len(ids) < 20:
                continue
            rho = float(spearmanr([cand[i] for i in ids], [lab[i] for i in ids]).statistic)
            out[label].append(row(label, oid, seed, rho, rel))
    return dict(out)


# --------------------------------------------------------------------------
# specialist predictors at episode level (main benchmark)
# --------------------------------------------------------------------------

def specialist_episode_rows(meta: dict) -> dict[str, list[dict]]:
    """Per-episode specialist scores we computed ourselves on the frozen draws."""
    sources = [
        ("results/new_stage2/ns2_v1/p7_nonllm_modality_matched/per_episode.jsonl", None),
        ("results/new_stage2/ns2_v1/venusrem_episodes_paperagg/alpha0.8/per_episode.jsonl", None),
    ]
    out: dict[str, list[dict]] = defaultdict(list)
    for rel, _ in sources:
        p = ROOT / rel
        if not p.is_file():
            continue
        for line in p.open():
            r = json.loads(line)
            if r.get("spearman") is None:
                continue
            assay = r["assay"]
            if assay not in meta:
                continue
            uni, fn = meta[assay]
            cell = f"{assay}_n50_b{int(r['draw'])}"
            out[r["model"]].append(
                {"arm": f"spec:{r['model']}", "run_id": "specialist",
                 "label": r["model"], "model": r["model"], "effort": "",
                 "condition": "predictor", "benchmark": "main", "cell": cell,
                 "episode": cell, "assay": assay, "draw": int(r["draw"]),
                 "uniprot": uni, "function": fn, "spearman": float(r["spearman"]),
                 "status": "ok", "failure_kind": "", "run_label": Path(rel).parent.name,
                 "prompt_version": "", "prompt_sha": "", "parse_path": "",
                 "n_explicit": "", "source": "ours_specialist", "source_path": rel})
    return dict(out)
