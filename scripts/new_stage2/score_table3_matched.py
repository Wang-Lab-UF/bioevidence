#!/usr/bin/env python
"""Reconstruct a fully episode-matched version of paper Table 3.

The ProteinGym v1.3 archive contains one variant-level prediction matrix per
assay.  This script restricts those predictions to the frozen PG-LLM N=50
draws, computes an episode Spearman rho, joins the three LLM arms already in
the paper-v2 frozen snapshot, and reports:

* a strict complete-case table on the episode intersection of all 14 entries;
* pairwise matched comparisons against GPT-6 on each pair's widest panel;
* the full per-episode specialist rows for future analyses.

Missing predictions are never imputed.  Scores use PG-LLM's stated order:
nested macro within each draw, followed by a mean over draws.  Confidence
intervals resample proteins, carrying all assays and draws of a protein.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import statistics as st
import sys
import zipfile
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts/stage0"), str(ROOT / "data/pg_llm/repo")]
from audited_parser import parse_ranking_audited  # noqa: E402

ZIP = ROOT / "data/proteingym/zero_shot_substitutions_scores.zip"
SPLITS = ROOT / "data/pg_llm/eval-v1.2/splits"
REF = ROOT / "data/pg_llm/eval-v1.2/reference/DMS_substitutions.csv"
LLM_CACHE = (ROOT / "results/new_stage2/paper_v2_analysis_snap9/_cache/"
             "episode_rows.jsonl")
OUT = ROOT / "results/new_stage2/ns2_v1/table3_matched_v13"
FUNCTIONS = ("Activity", "Binding", "Expression", "OrganismalFitness", "Stability")
GPT6 = "GPT-6 Astra · max · SE"

# Display label, archive column, published own-coverage value shown in Table 3.
SPECIALISTS = (
    ("VenusREM", "VenusREM", 0.523),
    ("ProSST-2048", "ProSST-2048", 0.512),
    ("ProSST-4096", "ProSST-4096", 0.499),
    ("S3F-MSA", "S3F_MSA", 0.494),
    ("S2F-MSA", "S2F_MSA", 0.484),
    ("ProSST-1024", "ProSST-1024", 0.483),
    ("ESCOTT", "ESCOTT", 0.477),
    ("ProSST-128", "ProSST-128", 0.472),
    ("PoET", "PoET", 0.471),
    ("S3F", "S3F", 0.469),
    ("ProSST-512", "ProSST-512", 0.469),
)

LLMS = {
    "gpt6_max_SE": GPT6,
    "opus5_max_SE": "Claude Opus 5 · max · SE",
    "gpt56_max_SE": "GPT-5.6 Sol · max · SE",
}


def read_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def load_meta() -> dict[str, tuple[str, str]]:
    with REF.open() as fh:
        return {r["DMS_id"]: (r["UniProt_ID"], r["coarse_selection_type"])
                for r in csv.DictReader(fh)}


def load_single_assays() -> set[str]:
    """ProteinGym's official assay-level Single-mutant stratum (148 assays)."""
    with REF.open() as fh:
        out = {r["DMS_id"] for r in csv.DictReader(fh)
               if r["includes_multiple_mutants"].upper() == "FALSE"}
    if len(out) != 148:
        raise RuntimeError(f"expected 148 Single-mutant assays, found {len(out)}")
    return out


def load_episodes(meta):
    """Return episode truth plus the union of candidate mutants per assay."""
    episodes = {}
    wanted = defaultdict(set)
    for assay_dir in sorted(p for p in SPLITS.iterdir() if p.is_dir()):
        assay = assay_dir.name
        if assay not in meta:
            raise RuntimeError(f"split assay absent from reference metadata: {assay}")
        for draw in (1, 2, 3):
            variants = read_json(assay_dir / f"n50_b{draw}.json")["variants"]
            labels = read_json(assay_dir / f"n50_b{draw}.labels.json")
            ids = [v["id"] for v in variants]
            missing = [m for m in ids if m not in labels]
            if missing:
                raise RuntimeError(f"{assay} draw {draw}: labels missing {missing[:3]}")
            cell = f"{assay}_n50_b{draw}"
            episodes[cell] = {"assay": assay, "draw": draw, "ids": ids,
                              "truth": [float(labels[m]) for m in ids]}
            wanted[assay].update(ids)
    if len(episodes) != 651:
        raise RuntimeError(f"expected 651 frozen episodes, found {len(episodes)}")
    return episodes, wanted


def finite_float(value: str) -> float | None:
    try:
        x = float(value)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def specialist_rows(meta, episodes, wanted):
    """Stream the 217 relevant members without extracting the full archive."""
    values: dict[str, dict[str, dict[str, float]]] = {
        label: defaultdict(dict) for label, _column, _pub in SPECIALISTS
    }
    missing_members = []
    with zipfile.ZipFile(ZIP) as zf:
        members = set(zf.namelist())
        for ai, assay in enumerate(sorted(wanted), 1):
            member = f"{assay}.csv"
            if member not in members:
                missing_members.append(assay)
                continue
            with zf.open(member) as raw, io.TextIOWrapper(raw, encoding="utf-8", newline="") as fh:
                reader = csv.reader(fh)
                header = next(reader)
                index = {name: i for i, name in enumerate(header)}
                need = ["mutant", *(column for _label, column, _pub in SPECIALISTS)]
                absent = [name for name in need if name not in index]
                if absent:
                    raise RuntimeError(f"{member}: missing columns {absent}")
                mutant_i = index["mutant"]
                model_i = [(label, index[column])
                           for label, column, _pub in SPECIALISTS]
                targets = wanted[assay]
                seen = set()
                for row in reader:
                    if mutant_i >= len(row):
                        continue
                    mutant = row[mutant_i]
                    if mutant not in targets:
                        continue
                    seen.add(mutant)
                    for label, col_i in model_i:
                        if col_i < len(row) and (x := finite_float(row[col_i])) is not None:
                            values[label][assay][mutant] = x
                # A missing variant is handled as missing coverage below, but
                # retain the count in diagnostics rather than silently hiding it.
                if ai % 25 == 0 or ai == len(wanted):
                    print(f"archive {ai:3d}/{len(wanted)} assays", flush=True)

    rows = defaultdict(list)
    single_site_rows = defaultdict(list)
    diagnostics = {"archive_members_missing": missing_members,
                   "coverage": {}}
    for label, _column, _pub in SPECIALISTS:
        partial = []
        for cell, ep in episodes.items():
            pred = values[label].get(ep["assay"], {})
            have = [m for m in ep["ids"] if m in pred]
            if len(have) != len(ep["ids"]):
                partial.append({"cell": cell, "have": len(have), "want": len(ep["ids"])})
                continue
            rho = float(spearmanr([pred[m] for m in ep["ids"]], ep["truth"]).statistic)
            if not math.isfinite(rho):
                partial.append({"cell": cell, "have": len(have), "want": len(ep["ids"]),
                                "reason": "nonfinite_spearman"})
                continue
            uni, fn = meta[ep["assay"]]
            rows[label].append({"model": label, "cell": cell, "assay": ep["assay"],
                                "draw": ep["draw"], "uniprot": uni, "function": fn,
                                "spearman": rho, "source": "ProteinGym_v1.3_archive"})
            single_ids = [m for m in ep["ids"] if len(m.split(":")) == 1]
            if len(single_ids) >= 3:
                single_truth = [ep["truth"][ep["ids"].index(m)] for m in single_ids]
                single_rho = float(spearmanr([pred[m] for m in single_ids],
                                             single_truth).statistic)
                if math.isfinite(single_rho):
                    single_site_rows[label].append({
                        "model": label, "cell": cell, "assay": ep["assay"],
                        "draw": ep["draw"], "uniprot": uni, "function": fn,
                        "spearman": single_rho, "n_candidates": len(single_ids),
                        "source": "ProteinGym_v1.3_archive_single_site"})
        diagnostics["coverage"][label] = {
            "scored_cells": len(rows[label]), "missing_or_partial": partial}
    return dict(rows), dict(single_site_rows), diagnostics


def llm_rows(meta, episodes):
    out = defaultdict(list)
    single_site = defaultdict(list)
    for line in LLM_CACHE.open():
        r = json.loads(line)
        if r.get("arm") not in LLMS or r.get("spearman") is None:
            continue
        model = LLMS[r["arm"]]
        # Preserve the cache's audited parse result, while normalizing the row
        # shape to the specialist rows built above.
        out[model].append({"model": model, "cell": r["cell"], "assay": r["assay"],
                           "draw": int(r["draw"]), "uniprot": r["uniprot"],
                           "function": r["function"], "spearman": float(r["spearman"]),
                           "source": "paper_v2_analysis_snap9"})
        ep = episodes[r["cell"]]
        single_idx = [i for i, mutant in enumerate(ep["ids"])
                      if len(mutant.split(":")) == 1]
        if len(single_idx) < 3:
            continue
        try:
            record = read_json(ROOT / r["source_path"])
        except PermissionError:
            # One historical Opus shard is mode 0600 under a UID that is no
            # longer available.  Its full-episode score survives in the frozen
            # cache, but candidate-level rescoring cannot be reconstructed.
            continue
        text = str(record.get("result_text") or record.get("result") or "")
        mids = [f"M{i:02d}" for i in range(1, len(ep["ids"]) + 1)]
        ranking = parse_ranking_audited(text, mids).ranking
        if ranking is None:
            continue
        pos = {mid: i for i, mid in enumerate(ranking)}
        selected = [mids[i] for i in single_idx]
        if any(mid not in pos for mid in selected):
            continue
        rho = float(spearmanr([-pos[mid] for mid in selected],
                              [ep["truth"][i] for i in single_idx]).statistic)
        if math.isfinite(rho):
            single_site[model].append({
                "model": model, "cell": r["cell"], "assay": r["assay"],
                "draw": int(r["draw"]), "uniprot": r["uniprot"],
                "function": r["function"], "spearman": rho,
                "n_candidates": len(single_idx),
                "source": "paper_v2_analysis_snap9_single_site"})
    return dict(out), dict(single_site)


def cells(rows):
    return {r["cell"] for r in rows if r["spearman"] is not None}


def restrict(rows, keep):
    return [r for r in rows if r["cell"] in keep and r["spearman"] is not None]


def nested_macro(rows) -> float | None:
    by_draw = defaultdict(list)
    for r in rows:
        by_draw[int(r["draw"])].append(r)
    draw_scores = []
    for draw in sorted(by_draw):
        by_pf = defaultdict(list)
        for r in by_draw[draw]:
            by_pf[(r["uniprot"], r["function"])].append(float(r["spearman"]))
        by_fn = defaultdict(list)
        for (_protein, fn), vals in by_pf.items():
            by_fn[fn].append(st.mean(vals))
        vals = [st.mean(by_fn[fn]) for fn in FUNCTIONS if by_fn.get(fn)]
        if vals:
            draw_scores.append(st.mean(vals))
    return st.mean(draw_scores) if draw_scores else None


def bootstrap_delta(hi, lo, n_boot, seed):
    """Protein bootstrap of hi-lo using the same cells on both sides."""
    proteins = sorted({r["uniprot"] for r in hi} & {r["uniprot"] for r in lo})
    rng = np.random.default_rng(seed)
    pidx = {p: i for i, p in enumerate(proteins)}
    fidx = {f: i for i, f in enumerate(FUNCTIONS)}

    def matrix(rows):
        acc = defaultdict(list)
        protein_fn = np.zeros(len(proteins), dtype=np.int8)
        for r in rows:
            if r["uniprot"] not in pidx:
                continue
            pi = pidx[r["uniprot"]]
            acc[(int(r["draw"]) - 1, pi)].append(float(r["spearman"]))
            protein_fn[pi] = fidx[r["function"]]
        value = np.zeros((3, len(proteins)), dtype=float)
        present = np.zeros((3, len(proteins)), dtype=bool)
        for (draw_i, pi), xs in acc.items():
            value[draw_i, pi] = st.mean(xs)
            present[draw_i, pi] = True
        return value, present, protein_fn

    hv, hh, hf = matrix(hi)
    lv, lh, lf = matrix(lo)
    pick = rng.integers(0, len(proteins), size=(n_boot, len(proteins)))

    def scores(value, present, protein_fn):
        result = np.zeros(n_boot, dtype=float)
        n_draws = np.zeros(n_boot, dtype=np.int8)
        picked_fn = protein_fn[pick]
        for draw_i in range(3):
            pv = value[draw_i][pick]
            ph = present[draw_i][pick]
            draw_sum = np.zeros(n_boot, dtype=float)
            n_functions = np.zeros(n_boot, dtype=np.int8)
            for function_i in range(len(FUNCTIONS)):
                mask = ph & (picked_fn == function_i)
                count = mask.sum(axis=1)
                ok = count > 0
                if ok.any():
                    draw_sum[ok] += (pv * mask).sum(axis=1)[ok] / count[ok]
                    n_functions[ok] += 1
            ok_draw = n_functions > 0
            result[ok_draw] += draw_sum[ok_draw] / n_functions[ok_draw]
            n_draws[ok_draw] += 1
        return result / n_draws

    vals = scores(hv, hh, hf) - scores(lv, lh, lf)
    lo_ci, hi_ci = np.percentile(vals, [2.5, 97.5])
    return float(lo_ci), float(hi_ci), len(proteins)


def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def strict_rank(per_model, order, eligible, n_boot, seed):
    """Rank every model on one shared eligible-cell intersection."""
    common = set.intersection(*(cells(per_model[m]) for m in order)) & set(eligible)
    gpt = restrict(per_model[GPT6], common)
    gpt_score = nested_macro(gpt)
    table = []
    for model in order:
        rs = restrict(per_model[model], common)
        score = nested_macro(rs)
        if model == GPT6:
            delta, ci_lo, ci_hi = 0.0, 0.0, 0.0
        else:
            delta = gpt_score - score
            ci_lo, ci_hi, _ = bootstrap_delta(gpt, rs, n_boot, seed)
        table.append({"model": model, "matched_rho": score,
                      "n_matched_cells": len(rs),
                      "n_assays": len({r["assay"] for r in rs}),
                      "n_proteins": len({r["uniprot"] for r in rs}),
                      "gpt6_minus_model": delta, "ci_lo": ci_lo, "ci_hi": ci_hi,
                      "ci_excludes_zero": ci_lo * ci_hi > 0})
    table.sort(key=lambda r: -r["matched_rho"])
    for rank, row in enumerate(table, 1):
        row["matched_rank"] = rank
    return table, common


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n-boot", type=int, default=10_000)
    ap.add_argument("--seed", type=int, default=20260925)
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    meta = load_meta()
    single_assays = load_single_assays()
    episodes, wanted = load_episodes(meta)
    specialist, specialist_single, diagnostics = specialist_rows(meta, episodes, wanted)
    llm, llm_single = llm_rows(meta, episodes)
    per_model = {**specialist, **llm}
    single_site_per_model = {**specialist_single, **llm_single}
    order = [label for label, _column, _pub in SPECIALISTS] + list(LLMS.values())
    missing_models = [m for m in order if not per_model.get(m)]
    if missing_models:
        raise RuntimeError(f"models with no scorable rows: {missing_models}")

    global_common = set.intersection(*(cells(per_model[m]) for m in order))
    global_rows = []
    global_gpt = restrict(per_model[GPT6], global_common)
    for model in order:
        rs = restrict(per_model[model], global_common)
        score = nested_macro(rs)
        if model == GPT6:
            delta, ci_lo, ci_hi = 0.0, 0.0, 0.0
        else:
            delta = nested_macro(global_gpt) - score
            ci_lo, ci_hi, _ = bootstrap_delta(global_gpt, rs, args.n_boot, args.seed)
        global_rows.append({"model": model, "n_matched_cells": len(rs),
                            "n_assays": len({r["assay"] for r in rs}),
                            "n_proteins": len({r["uniprot"] for r in rs}),
                            "matched_rho": score, "gpt6_minus_model": delta,
                            "ci_lo": ci_lo, "ci_hi": ci_hi,
                            "ci_excludes_zero": ci_lo * ci_hi > 0,
                            "own_cells": len(per_model[model]),
                            "own_rho": nested_macro(per_model[model])})
    global_rows.sort(key=lambda r: -r["matched_rho"])
    for rank, row in enumerate(global_rows, 1):
        row["matched_rank"] = rank

    gpt_rows = per_model[GPT6]
    pairwise = []
    for model in order:
        if model == GPT6:
            continue
        common = cells(gpt_rows) & cells(per_model[model])
        gr = restrict(gpt_rows, common)
        mr = restrict(per_model[model], common)
        gscore, mscore = nested_macro(gr), nested_macro(mr)
        ci_lo, ci_hi, n_proteins = bootstrap_delta(gr, mr, args.n_boot, args.seed)
        pairwise.append({"model": model, "n_common_cells": len(common),
                         "n_assays": len({r["assay"] for r in gr}),
                         "n_proteins": n_proteins, "gpt6_rho": gscore,
                         "model_rho": mscore, "gpt6_minus_model": gscore - mscore,
                         "ci_lo": ci_lo, "ci_hi": ci_hi,
                         "ci_excludes_zero": ci_lo * ci_hi > 0,
                         "n_boot": args.n_boot, "seed": args.seed})
    pairwise.sort(key=lambda r: -r["model_rho"])

    # Two notions of "single mutant": the official assay stratum and the
    # candidate-level subset used by the paper's evidence-gain analysis.
    single_assay_eligible = {cell for cell, ep in episodes.items()
                             if ep["assay"] in single_assays}
    single_assay_table, single_assay_common = strict_rank(
        per_model, order, single_assay_eligible, args.n_boot, args.seed)
    single_candidate_eligible = set.union(*(cells(single_site_per_model[m]) for m in order))
    single_candidate_table, single_candidate_common = strict_rank(
        single_site_per_model, order, single_candidate_eligible, args.n_boot, args.seed)

    all_episode_rows = [r for model in order for r in per_model[model]]
    for r in all_episode_rows:
        r["in_global_common"] = r["cell"] in global_common
    write_csv(args.out / "per_episode.csv", all_episode_rows,
              ["model", "cell", "assay", "draw", "uniprot", "function",
               "spearman", "source", "in_global_common"])
    write_csv(args.out / "matched_table.csv", global_rows,
              ["matched_rank", "model", "matched_rho", "n_matched_cells",
               "n_assays", "n_proteins", "gpt6_minus_model", "ci_lo", "ci_hi",
               "ci_excludes_zero", "own_rho", "own_cells"])
    write_csv(args.out / "pairwise_vs_gpt6.csv", pairwise,
              ["model", "n_common_cells", "n_assays", "n_proteins", "gpt6_rho",
               "model_rho", "gpt6_minus_model", "ci_lo", "ci_hi",
               "ci_excludes_zero", "n_boot", "seed"])
    strata_fields = ["matched_rank", "model", "matched_rho", "n_matched_cells",
                     "n_assays", "n_proteins", "gpt6_minus_model", "ci_lo", "ci_hi",
                     "ci_excludes_zero"]
    write_csv(args.out / "matched_table_single_assay.csv", single_assay_table, strata_fields)
    write_csv(args.out / "matched_table_single_candidate.csv", single_candidate_table,
              strata_fields)
    single_episode_rows = [r for model in order for r in single_site_per_model[model]]
    write_csv(args.out / "per_episode_single_candidate.csv", single_episode_rows,
              ["model", "cell", "assay", "draw", "uniprot", "function", "spearman",
               "n_candidates", "source"])

    published_check = []
    pub = {label: value for label, _column, value in SPECIALISTS}
    for row in global_rows:
        if row["model"] in pub:
            published_check.append({"model": row["model"], "computed": row["own_rho"],
                                    "published_table3": pub[row["model"]],
                                    "rounded_match": round(row["own_rho"], 3) == pub[row["model"]]})
    summary = {
        "archive": str(ZIP.relative_to(ROOT)),
        "archive_test": "unzip -t passed before scoring",
        "specialist_source_version": "ProteinGym v1.3 zero-shot substitutions scores",
        "llm_source": str(LLM_CACHE.relative_to(ROOT)),
        "aggregation": "nested macro within draw, mean across draws",
        "missing_policy": "drop incomplete episodes; never impute",
        "strict_global_panel": {"n_cells": len(global_common),
                                "n_assays": len({c.rsplit('_n50_b', 1)[0] for c in global_common}),
                                "n_models": len(order)},
        "single_mutant_panels": {
            "assay_level": {"definition": "ProteinGym includes_multiple_mutants=FALSE",
                            "n_reference_assays": len(single_assays),
                            "n_common_cells": len(single_assay_common),
                            "n_common_assays": len({episodes[c]["assay"]
                                                    for c in single_assay_common})},
            "candidate_level": {"definition": "within-episode candidates with exactly one "
                                              "substitution; episode requires >=3",
                                "n_common_cells": len(single_candidate_common),
                                "n_common_assays": len({episodes[c]["assay"]
                                                        for c in single_candidate_common}),
                                "source_cells_by_model": {
                                    m: len(single_site_per_model[m]) for m in order},
                                "caveat": "historical raw records absent or unreadable are "
                                          "excluded; inspect source_cells_by_model"}},
        "published_own_coverage_validation": published_check,
        "diagnostics": diagnostics,
        "outputs": ["matched_table.csv", "pairwise_vs_gpt6.csv", "per_episode.csv",
                    "matched_table_single_assay.csv",
                    "matched_table_single_candidate.csv",
                    "per_episode_single_candidate.csv"],
    }
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False))

    print("\nStrict all-model matched table")
    print(f"panel: {len(global_common)} cells, "
          f"{len({c.rsplit('_n50_b', 1)[0] for c in global_common})} assays")
    for r in global_rows:
        print(f"{r['matched_rank']:2d}  {r['model']:<31s} {r['matched_rho']:.4f}")
    print(f"\noutputs: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
