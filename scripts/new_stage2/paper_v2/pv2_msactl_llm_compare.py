#!/usr/bin/env python
"""How much does an LLM lose from the same alignment swap that cost VenusREM 0.26?

VenusREM, scored on the authors' deep alignment and then on this work's rebuilt
one over the same assays, fell 0.5263 -> 0.2656. That is what a heavily
alignment-dependent predictor loses. The paper's claim of interest is whether
evidence-augmented ranking is more robust to evidence quality, and that cannot
be read off a cross-benchmark gap -- it has to be measured on the same swap.

So the deep side here is NOT re-run: `p1_anchor_medium_v1` already holds
GPT-5.6 Sol medium SE on these very episodes with ProteinGym's alignment, and
the shallow side used prompts spliced from those same files with only the
evolution block replaced. The pair is therefore the identical prompt except for
the evolutionary numbers, on the identical model at the identical effort.

Both arms are restricted to the episodes BOTH answered before anything is
compared, and the bootstrap resamples PROTEINS, matching the VenusREM control
and the rest of the project.

Reads only. Writes one new directory.
"""
from __future__ import annotations

import argparse, csv, json, math, pathlib, sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/new_stage2/paper_v2"))
sys.path.insert(0, str(ROOT / "scripts/new_stage2"))
sys.path.insert(0, str(ROOT / "scripts/stage0"))
import pv2_core as C                                   # noqa: E402

DEEP = ROOT / "results/new_stage2/ns2_v1/p1/p1_anchor_medium_v1/gpt-5.6-sol"
N_BOOT = 10000
SEED = 20260925


def rho_of(rec_path: pathlib.Path, cell: str):
    from audited_parser import parse_ranking_audited
    from scipy.stats import spearmanr
    rec = json.loads(rec_path.read_text(encoding="utf-8"))
    if rec.get("outcome") != "completed":
        return None, rec.get("outcome")
    assay, draw = cell.rsplit("_n50_b", 1)
    variants, labels = C.main_truth(assay, draw)
    ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
    rk = parse_ranking_audited(str(rec.get("result_text") or ""), ids).ranking
    if not rk:
        return None, "unparseable"
    pos = {m: i for i, m in enumerate(rk)}
    truth = {m: float(labels[v["id"]]) for m, v in zip(ids, variants)}
    order = [m for m in ids if m in pos]
    v = spearmanr([-pos[m] for m in order], [truth[m] for m in order]).statistic
    return (float(v) if v is not None and math.isfinite(v) else None), "ok"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--shallow",
                    default="results/new_stage2/ns2_v1/msactl/"
                            "msactl_gpt56_medium_se_shallow/gpt-5.6-sol")
    ap.add_argument("--episodes",
                    default="metadata/new_stage2/ns2_v1/msactl_episodes.txt")
    ap.add_argument("--manifest",
                    default="metadata/new_stage2/ns2_v1/msactl_venusrem_manifest.json")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    shallow = ROOT / args.shallow
    cells = [l.strip() for l in open(ROOT / args.episodes) if l.strip()]
    prot = {k["assay"]: k["uniprot"]
            for k in json.loads((ROOT / args.manifest).read_text())["kept"]}
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)

    rows, skipped = [], []
    for cell in cells:
        d, ds = rho_of(DEEP / cell / "SE.json", cell) if (DEEP / cell / "SE.json").exists() else (None, "missing")
        s, ss = rho_of(shallow / cell / "SE.json", cell) if (shallow / cell / "SE.json").exists() else (None, "missing")
        if d is None or s is None:
            skipped.append({"cell": cell, "deep": ds, "shallow": ss})
            continue
        assay = cell.rsplit("_n50_b", 1)[0]
        rows.append({"cell": cell, "assay": assay, "uniprot": prot.get(assay, "?"),
                     "rho_deep_msa": round(d, 4), "rho_shallow_msa": round(s, 4),
                     "delta": round(s - d, 4)})
    if not rows:
        print("没有两边都可评分的 episode", file=sys.stderr)
        return 1

    dv = np.array([r["rho_deep_msa"] for r in rows])
    sv = np.array([r["rho_shallow_msa"] for r in rows])
    prots = sorted({r["uniprot"] for r in rows})
    idx = {p: [i for i, r in enumerate(rows) if r["uniprot"] == p] for p in prots}
    rng = np.random.default_rng(SEED)
    boot = []
    for _ in range(N_BOOT):
        pick = rng.integers(0, len(prots), len(prots))
        sel = [i for j in pick for i in idx[prots[j]]]
        boot.append(sv[sel].mean() - dv[sel].mean())
    lo, hi = np.percentile(boot, [2.5, 97.5])

    summary = {
        "arm": "GPT-5.6 Sol · medium · SE", "n_episodes": len(rows),
        "n_assays": len({r["assay"] for r in rows}), "n_proteins": len(prots),
        "deep_msa_rho": round(float(dv.mean()), 4),
        "shallow_msa_rho": round(float(sv.mean()), 4),
        "shallow_minus_deep": round(float(sv.mean() - dv.mean()), 4),
        "ci95": [round(float(lo), 4), round(float(hi), 4)],
        "ci_excludes_zero": bool(lo > 0 or hi < 0),
        "n_boot": N_BOOT, "boot_seed": SEED, "resampled_unit": "protein",
        "skipped": skipped,
        "note": ("deep side reused from p1_anchor_medium_v1, not re-run; the two "
                 "prompt sets differ only in the evolution block"),
    }
    print(f"\nGPT-5.6 Sol · medium · SE   {len(rows)} episode / "
          f"{summary['n_assays']} assay / {len(prots)} 蛋白"
          + (f"   跳过 {len(skipped)}" if skipped else ""))
    print(f"  深比对 rho = {summary['deep_msa_rho']:.4f}")
    print(f"  浅比对 rho = {summary['shallow_msa_rho']:.4f}")
    print(f"  浅 − 深   = {summary['shallow_minus_deep']:+.4f}   "
          f"95% CI [{lo:+.4f}, {hi:+.4f}]   "
          f"{'显著' if summary['ci_excludes_zero'] else '跨 0'}")
    print(f"\n  对照 VenusREM（同样的替换，33 assay）：0.5263 -> 0.2656，−0.2607")
    json.dump(summary, open(out / "summary.json", "w"), ensure_ascii=False, indent=2)
    with open(out / "per_episode.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"\n-> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
