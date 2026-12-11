#!/usr/bin/env python3
"""Opus 5 fusion sensitivity using the public PG-LLM max-effort R ranking.

This does not replace the paper's same-channel medium-R control.  It computes a
same-effort/cross-channel sensitivity row and, separately, compares both R
bases on their exact triple-shared episode coverage.
"""

from __future__ import annotations

import csv
import json
import math
import pathlib
import sys


ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/new_stage2/paper_v2"))
sys.path.insert(0, str(ROOT / "scripts/new_stage2"))
sys.path.insert(0, str(ROOT / "scripts/stage0"))

import pv2_core as C  # noqa: E402
import pv2_registry as R  # noqa: E402
import pv2_fusion_baseline as F  # noqa: E402
from src import prompt as pg_prompt  # noqa: E402
from audited_parser import parse_ranking_audited  # noqa: E402


PUBLIC = ROOT / "data/pg_llm/public_rankings/claude-opus-5-max"
SNAPDIR = ROOT / "results/new_stage2/paper_v2_analysis_snap10"
OUT = ROOT / "results/new_stage2/paper_v2_fusion_opus5_site_max_snap10"
MIN_CANDIDATES = 3


def frozen_arm_rankings(key):
    """Load only scored rows in the frozen cache, checking current response scores.

    A manifest's file membership alone does not freeze response availability:
    failed files can have been retried in place since the snapshot was scored.
    """
    out = {}
    cache = SNAPDIR / "_cache/episode_rows.jsonl"
    with cache.open() as fh:
        for line in fh:
            row = json.loads(line)
            if row["arm"] != key or row["spearman"] is None:
                continue
            variants, labels = C.main_truth(row["assay"], row["draw"])
            ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
            rec = json.loads((ROOT / row["source_path"]).read_text())
            ranking = parse_ranking_audited(
                str(rec.get("result_text") or rec.get("result") or ""), ids).ranking
            truth = [float(labels[v["id"]]) for v in variants]
            rho = C.spearman_of_ranking(ranking, ids, truth)
            if rho is None or abs(rho - float(row["spearman"])) > 1e-12:
                raise ValueError(f"Response no longer matches frozen score: {row['cell']}")
            out[row["cell"]] = (ranking, row)
    return out


def public_rankings(meta: dict[str, tuple[str, str]]):
    """Return public ranking map and verify the site's reported rho locally."""
    out = {}
    rho_diffs = []
    for path in sorted(PUBLIC.glob("*_n50_b*.json")):
        rec = json.loads(path.read_text())
        if (rec.get("format") != "protdecision-public-ranking-compact"
                or rec.get("model") != "claude-opus-5"
                or rec.get("effort") != "max"
                or not rec.get("candidate_binding_verified")):
            raise ValueError(f"invalid compact public record: {path}")
        cell = rec["episode"]
        assay, draw = cell.rsplit("_n50_b", 1)
        ranking = rec["ranking"]
        ids = [f"M{i:02d}" for i in range(1, 51)]
        if len(ranking) != 50 or set(ranking) != set(ids):
            raise ValueError(f"invalid ranking: {cell}")
        variants, labels = C.main_truth(assay, draw)
        truth = [float(labels[v["id"]]) for v in variants]
        rho = C.spearman_of_ranking(ranking, ids, truth)
        if rho is None:
            raise ValueError(f"unscorable public ranking: {cell}")
        if rec.get("paper_spearman") is not None:
            rho_diffs.append(abs(rho - float(rec["paper_spearman"])))
        uni, fn = meta[assay]
        row = {"arm": "site_opus5_max_R", "cell": cell, "episode": cell,
               "assay": assay, "draw": int(draw), "uniprot": uni,
               "function": fn, "spearman": rho,
               "source": "PG-LLM site trace", "source_path": str(path.relative_to(ROOT))}
        out[cell] = (ranking, row)
    if rho_diffs and max(rho_diffs) > 5.1e-5:
        raise ValueError(f"public/local Spearman disagreement: max {max(rho_diffs)}")
    return out, {"n_public_rankings": len(out),
                 "n_reported_rho_checked": len(rho_diffs),
                 "max_abs_local_vs_reported_rho": max(rho_diffs) if rho_diffs else None}


def score_pair(se_map, r_map, ev, cells):
    acc = {"R": [], "E": [], "SE": [], "Fmax": []}
    acc.update({("F", alpha): [] for alpha in F.ALPHAS})
    candidate_counts = []
    for cell in sorted(cells):
        assay, draw = cell.rsplit("_n50_b", 1)
        variants, labels = C.main_truth(assay, draw)
        ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
        truth = {mid: float(labels[v["id"]]) for mid, v in zip(ids, variants)}
        s_e = ev[cell]
        rk_r, row_r = r_map[cell]
        rk_se, _ = se_map[cell]
        keep_set = set(s_e) & set(rk_r) & set(rk_se)
        keep = [mid for mid in ids if mid in keep_set]
        if len(keep) < MIN_CANDIDATES:
            continue
        candidate_counts.append(len(keep))
        pos_r = F.ranks_from_order([mid for mid in rk_r if mid in keep_set])
        pos_se = F.ranks_from_order([mid for mid in rk_se if mid in keep_set])
        pos_e = F.ranks_from_order(sorted(keep, key=lambda mid: (-s_e[mid], mid)))
        y = [truth[mid] for mid in keep]
        base = {key: row_r[key] for key in ("assay", "draw", "uniprot", "function", "cell")}

        def add(bucket, score):
            rho = pg_prompt.spearman([score[mid] for mid in keep], y)
            if math.isfinite(rho):
                acc[bucket].append({**base, "spearman": rho})

        add("R", {mid: -pos_r[mid] for mid in keep})
        add("SE", {mid: -pos_se[mid] for mid in keep})
        add("E", {mid: -pos_e[mid] for mid in keep})
        for alpha in F.ALPHAS:
            add(("F", alpha),
                {mid: -(alpha * pos_r[mid] + (1 - alpha) * pos_e[mid]) for mid in keep})
        add("Fmax", {mid: -max(pos_r[mid], pos_e[mid]) for mid in keep})
    return acc, candidate_counts


def summarize(label, r_name, acc):
    rho = {key: C.nested_macro(rows) for key, rows in acc.items()}
    main_f = acc[("F", F.ALPHA_MAIN)]
    d_f = C.matched_delta("opus5_max_SE", acc["SE"],
                          f"{r_name}+evidence@{F.ALPHA_MAIN}", main_f,
                          "matched shared coverage; protein bootstrap")
    d_m = C.matched_delta("opus5_max_SE", acc["SE"],
                          f"{r_name}+evidence@max-rule", acc["Fmax"],
                          "matched shared coverage; protein bootstrap")
    best_alpha = max(F.ALPHAS, key=lambda alpha: rho[("F", alpha)])
    return {
        "analysis": label,
        "r_base": r_name,
        "n_common_cells": len(acc["R"]),
        "n_assays": len({row["assay"] for row in acc["R"]}),
        "n_proteins": d_f["n_proteins"],
        "rho_R": rho["R"],
        "rho_E": rho["E"],
        "rho_F_alpha_025": rho[("F", 0.25)],
        "rho_F_alpha_050": rho[("F", 0.5)],
        "rho_F_alpha_075": rho[("F", 0.75)],
        "rho_F_best_alpha": rho[("F", best_alpha)],
        "best_alpha": best_alpha,
        "rho_F_max_rule": rho["Fmax"],
        "rho_SE": rho["SE"],
        "gain_SE_over_F_alpha_050": rho["SE"] - rho[("F", 0.5)],
        "gain_SE_over_best_F": rho["SE"] - rho[("F", best_alpha)],
        "gain_SE_over_F_max_rule": rho["SE"] - rho["Fmax"],
        "fusion_ci_lo": d_f["ci_lo"],
        "fusion_ci_hi": d_f["ci_hi"],
        "fusion_ci_excludes_zero": d_f["ci_excludes_zero"],
        "max_rule_ci_lo": d_m["ci_lo"],
        "max_rule_ci_hi": d_m["ci_hi"],
        "max_rule_ci_excludes_zero": d_m["ci_excludes_zero"],
    }


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    snap = C.Snapshot.from_json(json.loads((SNAPDIR / "snapshot_manifest.json").read_text()))
    meta, cells = C.load_assay_meta(), C.load_main_episodes()
    ev = {cell: F.evidence_scores(cell) for cell in cells}
    se_map = frozen_arm_rankings("opus5_max_SE")
    med_map = frozen_arm_rankings("opus5_med_R")
    site_map, public_audit = public_rankings(meta)
    evidence_ok = {cell for cell in cells if len(ev[cell]) >= MIN_CANDIDATES}

    site_cells = set(se_map) & set(site_map) & evidence_ok
    acc_site, counts_site = score_pair(se_map, site_map, ev, site_cells)
    rows = [summarize("own-SE vs public-max-R", "PG-LLM Opus 5 max R", acc_site)]

    # Directly compare the two possible R bases without a coverage confound.
    triple = site_cells & set(med_map)
    acc_site_common, counts_site_common = score_pair(se_map, site_map, ev, triple)
    acc_med_common, counts_med_common = score_pair(se_map, med_map, ev, triple)
    rows.append(summarize("triple-shared", "PG-LLM Opus 5 max R", acc_site_common))
    rows.append(summarize("triple-shared", "our Opus 5 medium R", acc_med_common))

    d_r = C.matched_delta("site max R", acc_site_common["R"],
                          "own medium R", acc_med_common["R"],
                          "triple-shared coverage; site max minus own medium")
    d_f = C.matched_delta("site max fusion", acc_site_common[("F", 0.5)],
                          "own medium fusion", acc_med_common[("F", 0.5)],
                          "triple-shared coverage; site max minus own medium")
    direct = {
        "n_triple_shared_cells": len(triple),
        "rho_R_site_max_minus_own_medium": rows[1]["rho_R"] - rows[2]["rho_R"],
        "rho_F_site_max_minus_own_medium": (
            rows[1]["rho_F_alpha_050"] - rows[2]["rho_F_alpha_050"]),
        "R_delta_ci_lo": d_r["ci_lo"], "R_delta_ci_hi": d_r["ci_hi"],
        "R_delta_ci_excludes_zero": d_r["ci_excludes_zero"],
        "F_delta_ci_lo": d_f["ci_lo"], "F_delta_ci_hi": d_f["ci_hi"],
        "F_delta_ci_excludes_zero": d_f["ci_excludes_zero"],
    }

    with (OUT / "fusion_opus5_site_max.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "interpretation": "same-effort/cross-channel sensitivity; not a same-channel replacement",
        "site_version": "20260902gemini38",
        "snapshot_time": snap.taken_at,
        "public_audit": public_audit,
        "candidate_counts": {
            "site_shared_min": min(counts_site),
            "site_shared_median": sorted(counts_site)[len(counts_site) // 2],
            "triple_site_min": min(counts_site_common),
            "triple_medium_min": min(counts_med_common),
        },
        "rows": rows,
        "direct_base_comparison": direct,
    }
    (OUT / "fusion_opus5_site_max_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    print(json.dumps(summary, indent=2, sort_keys=True))
    print(f"-> {(OUT / 'fusion_opus5_site_max.csv').relative_to(ROOT)}")
    print(f"-> {(OUT / 'fusion_opus5_site_max_summary.json').relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
