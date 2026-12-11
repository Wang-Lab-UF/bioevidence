#!/usr/bin/env python
"""A vs B vs C: is VenusREM's post-cutoff collapse the proteins or the alignment?

    A  old proteins + the authors' deep alignment     (measured, job 42538043)
    B  old proteins + this work's shallow alignment   (measured by the job that
                                                       calls this script)
    C  new proteins + this work's shallow alignment   (measured, rho 0.250)

A and B are computed on the SAME assays, the same structure tokens, the same
substitution tables and the same model; only the alignment differs. A -> B is
therefore the alignment-quality effect, cleanly. B -> C still mixes the protein
set with everything else that differs between the two panels, so it is reported
as a comparison of levels, not as an isolated effect.

A and B are paired assay by assay and bootstrapped by PROTEIN, matching the rest
of the project: 24 of the 217 assays share a protein with another, and resampling
assays independently would treat those as independent evidence.

Reads only. Writes one new directory.
"""
from __future__ import annotations

import argparse, csv, json, math, pathlib, statistics as st, sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[3]
A_SCORES = ROOT / "results/new_stage2/ns2_v1/venusrem_repro_pg/alpha0.8/scores"
N_BOOT = 10000
SEED = 20260925


def rho_of(path: pathlib.Path, col: str):
    from scipy.stats import spearmanr
    rows = list(csv.DictReader(path.open()))
    p = [float(r[col]) for r in rows]
    t = [float(r["DMS_score"]) for r in rows]
    if len(set(p)) < 2 or len(set(t)) < 2:
        return None
    v = spearmanr(p, t).statistic
    return float(v) if v is not None and math.isfinite(v) else None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--b-scores", required=True, help="arm B scores/ directory")
    ap.add_argument("--manifest",
                    default="metadata/new_stage2/ns2_v1/msactl_venusrem_manifest.json")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    man = json.loads((ROOT / args.manifest).read_text())
    B = ROOT / args.b_scores
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)

    rows = []
    for k in man["kept"]:
        a = A_SCORES / f"{k['assay']}.csv"
        b = B / f"{k['assay']}.csv"
        if not b.exists():
            print(f"  [缺 B] {k['assay']}")
            continue
        ra, rb = rho_of(a, "VenusREM"), rho_of(b, "VenusREM")
        if ra is None or rb is None:
            print(f"  [退化] {k['assay']}  A={ra} B={rb}")
            continue
        rows.append({**k, "rho_official_msa": round(ra, 4),
                     "rho_rebuilt_msa": round(rb, 4),
                     "delta": round(rb - ra, 4)})
    if not rows:
        print("没有可比的 assay", file=sys.stderr)
        return 1

    a_vals = np.array([r["rho_official_msa"] for r in rows])
    b_vals = np.array([r["rho_rebuilt_msa"] for r in rows])
    prots = sorted({r["uniprot"] for r in rows})
    idx = {p: [i for i, r in enumerate(rows) if r["uniprot"] == p] for p in prots}

    rng = np.random.default_rng(SEED)
    boot = []
    for _ in range(N_BOOT):
        pick = rng.integers(0, len(prots), len(prots))
        sel = [i for j in pick for i in idx[prots[j]]]
        boot.append(b_vals[sel].mean() - a_vals[sel].mean())
    lo, hi = np.percentile(boot, [2.5, 97.5])

    summary = {
        "n_assays": len(rows), "n_proteins": len(prots),
        "A_official_msa_mean_rho": round(float(a_vals.mean()), 4),
        "B_rebuilt_msa_mean_rho": round(float(b_vals.mean()), 4),
        "A_minus_B": round(float(a_vals.mean() - b_vals.mean()), 4),
        "B_minus_A": round(float(b_vals.mean() - a_vals.mean()), 4),
        "ci95_B_minus_A": [round(float(lo), 4), round(float(hi), 4)],
        "ci_excludes_zero": bool(lo > 0 or hi < 0),
        "n_boot": N_BOOT, "boot_seed": SEED, "resampled_unit": "protein",
        "C_postcutoff_rebuilt_msa_rho": 0.2498,
        "C_note": ("measured on the 25-assay post-cutoff panel, a different "
                   "protein set and a different panel; reported as a level, "
                   "not as an isolated effect"),
        "aggregation": ("plain mean of per-assay Spearman, matching the "
                        "acceptance test that validated arm A"),
    }
    print(f"\n可比 assay {len(rows)} / 蛋白 {len(prots)}\n")
    print(f"  A  官方深比对   rho = {summary['A_official_msa_mean_rho']:.4f}")
    print(f"  B  本工作浅比对 rho = {summary['B_rebuilt_msa_mean_rho']:.4f}")
    print(f"     B − A = {summary['B_minus_A']:+.4f}   "
          f"95% CI [{lo:+.4f}, {hi:+.4f}]   "
          f"{'显著' if summary['ci_excludes_zero'] else '跨 0'}")
    print(f"  C  post-cutoff 浅比对 rho = 0.2498（不同蛋白集，仅作水平参照）")
    print()
    worse = sum(1 for r in rows if r["delta"] < 0)
    print(f"  {worse} / {len(rows)} 个 assay 在浅比对下变差")
    print(f"  单 assay 落差 中位 {st.median([r['delta'] for r in rows]):+.4f}  "
          f"最大 {min(r['delta'] for r in rows):+.4f}")

    json.dump(summary, open(out / "summary.json", "w"), ensure_ascii=False, indent=2)
    with open(out / "per_assay.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"\n-> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
