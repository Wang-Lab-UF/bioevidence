#!/usr/bin/env python
"""Dose gradient split by EACH dose's own kept-set.

The existing `dose_subset_scores.csv` slices every dose with the 50% dose's
kept-set. That is the right choice for measuring spill-over across doses -- the
two halves stay the same candidates -- but it means the "evidenced" column at
the 25% dose holds 12 evidenced plus 13 un-evidenced candidates, and the
"un-evidenced" column at 75% holds 12 that did receive evidence. This script
answers the other question instead: within one dose, how do the candidates that
got evidence compare with the ones that did not?

Per dose the three groups are
    all       all 50 candidates                      (the ordinary episode score)
    evidenced that dose's kept set   (0 / 12 / 25 / 37 / 50)
    non-evid. its complement         (50 / 38 / 25 / 13 / 0)
and each group is aggregated with the benchmark's own rule: a nested macro
inside each draw, then the mean of the three draw scores.

Reads only. Writes one new CSV; touches nothing that already exists.
"""
from __future__ import annotations

import csv, os, json, math, pathlib, sys
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/new_stage2/paper_v2"))
sys.path.insert(0, str(ROOT / "scripts/new_stage2"))
sys.path.insert(0, str(ROOT / "scripts/stage0"))
import pv2_core as C                                      # noqa: E402
import pv2_registry as R                                  # noqa: E402
import pv2_load as L                                      # noqa: E402
from audited_parser import parse_ranking_audited          # noqa: E402
from src import prompt as pg_prompt                       # noqa: E402

SNAPDIR = pathlib.Path(os.environ.get("PV2_SNAPDIR",
                       ROOT / "results/new_stage2/paper_v2_analysis_snap2"))
MANIFEST = ROOT / "metadata/new_stage2/ns2_v1/dose_gradient_manifest.json"
OUT = pathlib.Path(os.environ.get("PV2_EXTRA_OUT",
                   ROOT / "results/new_stage2/paper_v2_dose_own_split"))
ARMS = [("0%", "gpt56_med_R"), ("25%", "dose25"), ("50%", "dose50"),
        ("75%", "dose75"), ("100%", "gpt56_med_SE")]
DOSE_KEY = {"0%": None, "25%": "25", "50%": "50", "75%": "75", "100%": "ALL"}


def absolute_protein_bootstrap_ci(rows, n_boot=C.N_BOOT, seed=C.BOOT_SEED):
    """Percentile CI for one absolute nested-macro score, resampling proteins."""
    proteins = sorted({r["uniprot"] for r in rows if r["spearman"] is not None})
    draws = sorted({int(r["draw"]) for r in rows if r["spearman"] is not None})
    if len(proteins) < C.MIN_PROTEINS_FOR_CI:
        return None, None, len(proteins), 0
    fn_index = {f: i for i, f in enumerate(sorted({r["function"] for r in rows
                                                   if r["spearman"] is not None}))}
    val, has, fn, cells_of = C._cell_matrix(rows, proteins, draws, fn_index)
    rng = np.random.default_rng(seed)
    values = []
    for _ in range(n_boot):
        pick = rng.integers(0, len(proteins), len(proteins))
        score = C._replicate_score(val, has, fn, cells_of, pick, len(fn_index))
        if score is not None:
            values.append(score)
    if len(values) < n_boot // 2:
        return None, None, len(proteins), len(values)
    lo, hi = np.percentile(values, [2.5, 97.5])
    return float(lo), float(hi), len(proteins), len(values)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    snap = C.Snapshot.from_json(json.load(open(SNAPDIR / "snapshot_manifest.json")))
    meta = C.load_assay_meta()
    cells = C.load_main_episodes()
    mf = json.loads(MANIFEST.read_text())["episodes"]

    rows_out = []
    for label, key in ARMS:
        arm = R.ARMS[key]
        rows, _audit = L.load_main_arm(arm, snap, meta, cells)
        acc = {"all": [], "evid": [], "noevid": []}
        n_scored = 0
        for r in rows:
            if r["spearman"] is None or r["cell"] not in mf:
                continue
            rec = json.loads((ROOT / r["source_path"]).read_text(encoding="utf-8"))
            assay, draw = r["cell"].rsplit("_n50_b", 1)
            variants, labels = C.main_truth(assay, draw)
            ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
            ranking = parse_ranking_audited(str(rec.get("result_text") or ""), ids).ranking
            if ranking is None:
                continue
            n_scored += 1
            pos = {m: i for i, m in enumerate(ranking)}
            truth = {m: float(labels[v["id"]]) for m, v in zip(ids, variants)}

            dk = DOSE_KEY[label]
            if dk is None:
                kept = set()
            elif dk == "ALL":
                kept = set(ids)
            else:
                kept = set(mf[r["cell"]]["doses"][dk]["kept"])

            def sub(sel):
                # Spearman needs at least 3 points to mean anything; below that
                # the episode contributes to neither group rather than to a
                # degenerate value.
                if len(sel) < 3:
                    return None
                rho = pg_prompt.spearman([-pos[m] for m in sel], [truth[m] for m in sel])
                return rho if math.isfinite(rho) else None

            base = {k: r[k] for k in ("assay", "draw", "uniprot", "function", "cell")}
            for name, sel in (("all", ids),
                              ("evid", [m for m in ids if m in kept]),
                              ("noevid", [m for m in ids if m not in kept])):
                acc[name].append({**base, "spearman": sub(sel)})

        out = {"dose": label, "arm": key, "run_id": arm["run_id"],
               "expected_cells": arm["expected"], "scored_cells": n_scored}
        for name, col in (("all", "all50"), ("evid", "evidenced"), ("noevid", "non_evidenced")):
            good = [x for x in acc[name] if x["spearman"] is not None]
            out[f"n_episodes_{col}"] = len(good)
            out[f"n_assays_{col}"] = len({x["assay"] for x in good})
            out[f"rho_{col}"] = C.nested_macro(good)
            out[f"draw_se_{col}"] = C.draw_se(good)
            lo, hi, n_proteins, n_boot = absolute_protein_bootstrap_ci(good)
            out[f"ci_lo_{col}"] = lo
            out[f"ci_hi_{col}"] = hi
            out[f"n_proteins_{col}"] = n_proteins
            out[f"n_boot_{col}"] = n_boot
        out["n_candidates_evidenced"] = {"0%": 0, "25%": 12, "50%": 25,
                                         "75%": 37, "100%": 50}[label]
        out["n_candidates_non_evidenced"] = 50 - out["n_candidates_evidenced"]
        out["aggregation"] = "PG-LLM nested macro per draw, then draw mean"
        out["split_source"] = "this dose's own kept-set"
        out["snapshot_time"] = snap.taken_at
        rows_out.append(out)
        print(f"  {label:>5}  跑通 {n_scored:>3}/{arm['expected']}   "
              f"全50 {out['rho_all50']:.4f}   "
              f"有证据({out['n_candidates_evidenced']:>2}) "
              f"{('%.4f' % out['rho_evidenced']) if out['rho_evidenced'] is not None else '  —   '}   "
              f"无证据({out['n_candidates_non_evidenced']:>2}) "
              f"{('%.4f' % out['rho_non_evidenced']) if out['rho_non_evidenced'] is not None else '  —   '}")

    cols = list(rows_out[0])
    with open(OUT / "dose_own_split.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(rows_out)
    print(f"\n-> {(OUT / 'dose_own_split.csv').relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
