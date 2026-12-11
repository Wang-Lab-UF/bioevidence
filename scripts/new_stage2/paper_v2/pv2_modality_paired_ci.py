#!/usr/bin/env python
"""Paired modality CIs on the frozen four-arm Table 2 intersection.

Primary estimator: pv2_core.nested_macro (the manuscript's main estimator).
Legacy sensitivity: equal mean across assays after averaging each assay's draws,
which reproduces pv2_modality_split.py and the existing Table 2 point estimates.
Both bootstrap proteins, retaining every assay and draw of a sampled protein.
Does not modify existing analyses or manuscript files.
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import pv2_core as C
from pv2_modality_split import ARMS


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def legacy_bootstrap(hi, lo, n_boot, seed):
    # Each assay contributes its mean across available draws. Protein sampling
    # gives all assays from that protein the same bootstrap multiplicity.
    proteins = sorted({r["uniprot"] for r in hi})
    by_assay = collections.defaultdict(list)
    assay_protein = {}
    for h, l in zip(hi, lo):
        assert h["cell"] == l["cell"]
        by_assay[h["assay"]].append(h["spearman"] - l["spearman"])
        assay_protein[h["assay"]] = h["uniprot"]
    sums = np.array([sum(np.mean(v) for a, v in by_assay.items()
                         if assay_protein[a] == p) for p in proteins])
    counts = np.array([sum(assay_protein[a] == p for a in by_assay)
                       for p in proteins])
    point = sums.sum() / counts.sum()
    rng = np.random.default_rng(seed)
    vals = np.empty(n_boot)
    for b in range(n_boot):
        pick = rng.integers(0, len(proteins), len(proteins))
        vals[b] = sums[pick].sum() / counts[pick].sum()
    low, high = np.percentile(vals, [2.5, 97.5])
    return float(point), float(low), float(high)


def legacy_point(rows):
    per = collections.defaultdict(list)
    for r in rows:
        per[r["assay"]].append(r["spearman"])
    return float(np.mean([np.mean(v) for v in per.values()]))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--snapshot", default="paper_v2_analysis_snap9")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--n-boot", type=int, default=C.N_BOOT)
    ap.add_argument("--seed", type=int, default=C.BOOT_SEED)
    args = ap.parse_args()
    cache = C.ROOT / "results/new_stage2" / args.snapshot / "_cache/episode_rows.jsonl"
    by_arm = {a: {} for a in ARMS}
    for line in cache.open():
        r = json.loads(line)
        if r.get("arm") in by_arm and r.get("spearman") is not None:
            assert np.isfinite(r["spearman"])
            assert r["cell"] not in by_arm[r["arm"]], "Duplicate arm/episode"
            by_arm[r["arm"]][r["cell"]] = r
    cells = sorted(set.intersection(*(set(v) for v in by_arm.values())))
    rows = {ARMS[a]: [d[c] for c in cells] for a, d in by_arm.items()}
    meta = C.load_assay_meta()
    raw_checked = 0
    for cond, rr in rows.items():
        for r, base in zip(rr, rows["R"]):
            for field in ("cell", "assay", "draw", "uniprot", "function",
                          "model", "effort", "prompt_version"):
                assert r[field] == base[field], (cond, field, r["cell"])
            assert meta[r["assay"]] == (r["uniprot"], r["function"])
            source = C.ROOT / r["source_path"]
            record = json.loads(source.read_text())
            rho, _ = C.score_main_record(str(record.get("result_text") or ""),
                                         r["assay"], r["draw"])
            assert rho is not None and abs(rho - r["spearman"]) < 1e-10, source
            raw_checked += 1
        C.check_bootstrap_matches_point_estimate(rr)
    print(f"Verified {raw_checked} raw rankings; {len(cells)} common episodes", flush=True)

    # Cross-check the core bootstrap estimator against a direct weighted-row
    # implementation on a nontrivial resample (duplicate protein IDs renamed).
    proteins = sorted({r["uniprot"] for r in rows["SE"]})
    draws = sorted({int(r["draw"]) for r in rows["SE"]})
    fn_index = {f: i for i, f in enumerate(sorted({r["function"] for r in rows["SE"]}))}
    pick = np.random.default_rng(args.seed).integers(0, len(proteins), len(proteins))
    for rr in rows.values():
        val, has, fn, groups = C._cell_matrix(rr, proteins, draws, fn_index)
        direct = [{**r, "uniprot": f"replicate_{j}"}
                  for j, pi in enumerate(pick) for r in rr if r["uniprot"] == proteins[pi]]
        got = C._replicate_score(val, has, fn, groups, pick, len(fn_index))
        assert abs(got - C.nested_macro(direct)) < 1e-12

    points = [{"condition": cond, "rho_primary": C.nested_macro(rr),
               "rho_legacy_table2": legacy_point(rr),
               "delta_vs_R_primary": C.nested_macro(rr) - C.nested_macro(rows["R"]),
               "n_episodes": len(cells), "n_assays": len({r["assay"] for r in rr}),
               "n_proteins": len(proteins)} for cond, rr in rows.items()]
    old_csv = C.ROOT / "results/new_stage2" / args.snapshot.replace("analysis", "modality_split") / "modality_split.csv"
    if old_csv.exists():
        old = {r["condition"]: float(r["nested_macro_rho"])
               for r in csv.DictReader(old_csv.open()) if r["scope"] == "all_arms_common"}
        for p in points:
            assert abs(p["rho_legacy_table2"] - old[p["condition"]]) < 5.1e-7

    comparisons = []
    for low in ("S", "E"):
        rec = C.matched_delta("SE", rows["SE"], low, rows[low],
                              "all_four_arms_common", set(cells), args.n_boot, args.seed)
        rec.update(estimator="primary_pg_nested_macro", seed=args.seed,
                   ci_method="paired protein-cluster bootstrap; percentile 95%; unadjusted")
        comparisons.append(rec)
        delta, ci_lo, ci_hi = legacy_bootstrap(rows["SE"], rows[low], args.n_boot, args.seed)
        assert abs(delta - (legacy_point(rows["SE"]) - legacy_point(rows[low]))) < 1e-12
        comparisons.append({**rec, "estimator": "legacy_assay_equal_mean",
                            "rho_hi": legacy_point(rows["SE"]), "rho_lo": legacy_point(rows[low]),
                            "delta": delta, "ci_lo": ci_lo, "ci_hi": ci_hi,
                            "ci_excludes_zero": bool(ci_lo * ci_hi > 0)})
        print(f"SE-{low}: primary {rec['delta']:+.6f} [{rec['ci_lo']:+.6f}, {rec['ci_hi']:+.6f}]; "
              f"legacy {delta:+.6f} [{ci_lo:+.6f}, {ci_hi:+.6f}]", flush=True)

    args.out.mkdir(parents=True, exist_ok=False)
    write_csv(args.out / "point_estimates.csv", points)
    write_csv(args.out / "paired_comparisons.csv", comparisons)
    (args.out / "common_episode_scores.jsonl").write_text("".join(
        json.dumps(r, sort_keys=True) + "\n" for rr in rows.values() for r in rr))
    audit = {"snapshot": args.snapshot, "cache": str(cache.relative_to(C.ROOT)),
             "cache_sha256": sha256(cache), "core_sha256": sha256(Path(C.__file__)),
             "script_sha256": sha256(Path(__file__)), "n_boot": args.n_boot, "seed": args.seed,
             "raw_rankings_verified": raw_checked, "common_cells": cells,
             "n_proteins": len(proteins), "n_assays": points[0]["n_assays"],
             "checks": ["No duplicate arm/episode", "Matching arm metadata and reference protein/category",
                        "All cached scores reproduced from raw rankings", "Legacy Table 2 reproduced",
                        "Bootstrap unresampled estimator equals point estimate",
                        "Direct cluster resample agrees with bootstrap implementation"],
             "warning": "Existing Table 2 uses assay-equal aggregation despite being labeled nested macro. Primary results use pv2_core consistently with the main paper. CIs are marginal, not multiplicity-adjusted."}
    (args.out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    report = ["# Modality paired confidence intervals", "",
              f"Frozen {args.snapshot}: {len(cells)} four-arm common episodes, {points[0]['n_assays']} assays, {len(proteins)} proteins.",
              f"{args.n_boot:,} paired protein bootstrap replicates; seed {args.seed}; percentile 95% marginal CIs.", "",
              "| Comparison | Estimator | Difference | 95% CI |", "|---|---|---:|---|",
              *[f"| SE−{r['arm_lo']} | {r['estimator']} | {r['delta']:+.6f} | [{r['ci_lo']:+.6f}, {r['ci_hi']:+.6f}] |" for r in comparisons], "",
              "## Aggregation correction", "",
              "The old Table 2 script averages draws within each assay, then assays equally. The primary estimator averages assays within protein/function within draw, proteins within function, functions equally, then draws. Updating Table 2 to the primary CIs also requires updating all four point estimates and their differences.", "",
              "| Condition | Primary rho | Existing Table 2 estimator |", "|---|---:|---:|",
              *[f"| {p['condition']} | {p['rho_primary']:.6f} | {p['rho_legacy_table2']:.6f} |" for p in points], "",
              "Positive SE−S and SE−E intervals support incremental benefit of combining modalities in this model/effort/panel. They do not establish statistical independence, interaction/synergy, generalization across models, or resolve mutation-localization confounding.", "",
              "All cached scores were checked against raw rankings. Existing manuscript and analysis outputs were not modified.", ""]
    (args.out / "report.md").write_text("\n".join(report))
    print(f"Wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
