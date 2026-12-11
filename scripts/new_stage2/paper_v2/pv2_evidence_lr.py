#!/usr/bin/env python
"""Baselines that use the evidence without an LLM, and an LLM+evidence blend.

The read-out baseline (`pv2_readout_baseline.py`) ranks by a single number,
log(mutant frequency / wild-type frequency), and reaches rho = 0.3093. An
obvious objection is that one hand-picked ratio is a weak floor: a
trivial model fitted on ALL the evidence fields might do much better, and if it
does, part of what we attribute to "the LLM reasoning over evidence" is really
just "the evidence is predictive and anything can read it".

A second objection is sharper still. If simply blending the no-evidence LLM's
own ranking with a conservation score already reaches what LLM+evidence
reaches, then the evidence did not need the model's reasoning at all.

So this builds two floors, both scored through exactly the same episode-level
Spearman and nested-macro aggregation as every LLM arm, hence directly
comparable to them:

  LR        ridge regression on the evidence fields, no LLM anywhere
  BLEND     alpha * (no-evidence LLM rank score) + (1-alpha) * conservation

Both are FITTED, so both can leak. Two rules keep them honest:

  * Grouping is by UniProt, never by mutation or by assay. 217 assays cover 186
    proteins and 24 proteins carry several assays; splitting by assay would put
    BLAT_ECOLX in train and test at once. This mirrors the project's split rule
    and the protein-level bootstrap.
  * Every episode is scored by a model that never saw its protein
    (GroupKFold, out-of-fold predictions only).

The no-CV fit is reported beside the CV fit, not instead of it: the gap between
them is the size of the leak a careless version of this baseline would have.

Features come from parsing the SE prompt, so the floor sees EXACTLY the text the
LLM saw -- not a richer feature set computed from source files, which would make
it an unfair comparison in the other direction. A candidate with several
substitutions carries one value per site, so each field is reduced twice, by
mean and by min; the min matters because a variant tends to be governed by its
most damaging site, which an average washes out.

Reads only. Writes one new directory. No model is called.
"""
from __future__ import annotations

import argparse, csv, json, math, os, pathlib, re, sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/new_stage2/paper_v2"))
sys.path.insert(0, str(ROOT / "scripts/new_stage2"))
sys.path.insert(0, str(ROOT / "scripts/stage0"))
import pv2_core as C                                   # noqa: E402

PROMPTS = ROOT / "data/processed/new_stage2/ns2_v1/prompts"
CAND = re.compile(r"^Candidate (M\d{2})\s*$", re.M)
EPS = 1e-9

#: One regex per evidence field, matched inside a single candidate's block.
#: These are the same fields `pv2_readout_baseline.py` reads, so the two floors
#: are built from identical text.
PAT = {
    "mut_freq":  r"Mutant frequency:\s*([-\d.eE]+)",
    "wt_freq":   r"Wild-type frequency:\s*([-\d.eE]+)",
    "entropy":   r"Site entropy \(bits\):\s*([-\d.eE]+)",
    "coverage":  r"Site coverage:\s*([-\d.eE]+)",
    "rsa":       r"Relative solvent accessibility:\s*([-\d.eE]+)",
    "plddt":     r"pLDDT:\s*([-\d.eE]+)",
    "neighbors": r"Matching neighbors:\s*(\d+)",
}


def parse_sites(text: str) -> dict[str, dict[str, list[float]]]:
    """candidate id -> field -> every per-site value in that candidate's blocks.

    A candidate appears twice (structure block, evolution block) and once per
    mutated site inside each, so values accumulate into a list rather than being
    overwritten -- taking the first, as the read-out baseline does, silently
    describes only the first site of a multi-site variant.
    """
    hits = list(CAND.finditer(text))
    out: dict[str, dict[str, list[float]]] = {}
    for i, m in enumerate(hits):
        end = hits[i + 1].start() if i + 1 < len(hits) else len(text)
        body = text[m.start():end]
        d = out.setdefault(m.group(1), {})
        for name, pat in PAT.items():
            for g in re.finditer(pat, body):
                try:
                    d.setdefault(name, []).append(float(g.group(1)))
                except ValueError:
                    pass
    return out


def featurize(sites: dict[str, list[float]], n_sub: int) -> dict[str, float] | None:
    """mean and min per field, plus the log ratio and the substitution count."""
    f: dict[str, float] = {}
    for name in PAT:
        v = sites.get(name)
        if not v:
            return None                    # a field missing entirely -> unusable
        f[f"{name}_mean"] = float(np.mean(v))
        f[f"{name}_min"] = float(np.min(v))
    mut, wt = sites["mut_freq"], sites["wt_freq"]
    lr = [math.log((a + EPS) / (b + EPS)) for a, b in zip(mut, wt)]
    f["logratio_mean"] = float(np.mean(lr))
    f["logratio_min"] = float(np.min(lr))
    f["n_sites"] = float(n_sub)
    return f


def zscore(v: np.ndarray) -> np.ndarray:
    s = v.std()
    return (v - v.mean()) / s if s > 1e-12 else v * 0.0


def main() -> int:
    from scipy.stats import spearmanr
    from sklearn.linear_model import RidgeCV
    from sklearn.model_selection import GroupKFold
    from sklearn.preprocessing import StandardScaler

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, help="new output directory")
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--llm-arm", default="gpt56_med_R",
                    help="the NO-EVIDENCE arm whose ranking the blend uses")
    ap.add_argument("--snapdir", default=os.environ.get(
        "PV2_SNAPDIR", "results/new_stage2/paper_v2_analysis_snap9"))
    args = ap.parse_args()
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)

    meta = C.load_assay_meta()
    cells = C.load_main_episodes()

    # ---- 1. build the candidate table ------------------------------------
    X, y, grp, cell_of, cand_of = [], [], [], [], []
    feat_names: list[str] | None = None
    n_ok = n_skip = 0
    for cell in cells:
        f = PROMPTS / cell / "SE.txt"
        if not f.exists():
            n_skip += 1
            continue
        assay, draw = cell.rsplit("_n50_b", 1)
        variants, labels = C.main_truth(assay, draw)
        ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
        blocks = parse_sites(f.read_text(encoding="utf-8"))
        uni, _fn = meta[assay]
        rows = []
        for m, v in zip(ids, variants):
            feats = featurize(blocks.get(m, {}), len(v["id"].split(":")))
            if feats is None:
                continue
            rows.append((m, feats, float(labels[v["id"]])))
        if len(rows) < 3:
            n_skip += 1
            continue
        n_ok += 1
        if feat_names is None:
            feat_names = sorted(rows[0][1])
        # Fitness is z-scored WITHIN the episode: assays differ by orders of
        # magnitude in scale, and an unscaled fit would be dominated by whichever
        # assay happens to have the widest range.
        yz = zscore(np.array([r[2] for r in rows]))
        for (m, feats, _), t in zip(rows, yz):
            X.append([feats[k] for k in feat_names]); y.append(t)
            grp.append(uni); cell_of.append(cell); cand_of.append(m)
    X = np.asarray(X, float); y = np.asarray(y, float)
    grp = np.asarray(grp); cell_of = np.asarray(cell_of); cand_of = np.asarray(cand_of)
    print(f"候选样本 {len(y):,}   episode {n_ok}/{len(cells)}（跳过 {n_skip}）   "
          f"蛋白 {len(set(grp))}   特征 {len(feat_names)}")
    print(f"特征: {', '.join(feat_names)}\n")

    truth_cache: dict[str, dict[str, float]] = {}
    for cell in set(cell_of):
        assay, draw = cell.rsplit("_n50_b", 1)
        variants, labels = C.main_truth(assay, draw)
        truth_cache[cell] = {f"M{i:02d}": float(labels[v["id"]])
                             for i, v in enumerate(variants, 1)}

    def score_by_cell(pred: np.ndarray, tag: str):
        """Episode-level Spearman, then the project's nested-macro aggregate."""
        per = []
        for cell in sorted(set(cell_of)):
            k = cell_of == cell
            p, t = pred[k], np.array([truth_cache[cell][m] for m in cand_of[k]])
            if len(p) < 3 or len(set(p)) < 2:
                continue
            rho = spearmanr(p, t).statistic
            if rho is None or not math.isfinite(rho):
                continue
            assay, draw = cell.rsplit("_n50_b", 1)
            uni, fn = meta[assay]
            per.append({"assay": assay, "draw": int(draw), "uniprot": uni,
                        "function": fn, "cell": cell, "spearman": float(rho),
                        "n_candidates": int(k.sum())})
        rho = C.nested_macro(per)
        print(f"  {tag:34s} rho={rho:+.4f}   {len(per)} episode / "
              f"{len({x['assay'] for x in per})} assay")
        return rho, per

    # ---- 2. LR: out-of-fold, grouped by protein --------------------------
    print("=== 证据线性模型（无 LLM）===")
    oof = np.zeros_like(y)
    gkf = GroupKFold(n_splits=args.folds)
    for tr, te in gkf.split(X, y, groups=grp):
        sc = StandardScaler().fit(X[tr])
        mdl = RidgeCV(alphas=np.logspace(-3, 3, 13)).fit(sc.transform(X[tr]), y[tr])
        oof[te] = mdl.predict(sc.transform(X[te]))
    rho_cv, per_cv = score_by_cell(oof, f"LR · {args.folds}-fold 蛋白分组 CV")

    sc = StandardScaler().fit(X)
    full = RidgeCV(alphas=np.logspace(-3, 3, 13)).fit(sc.transform(X), y)
    rho_full, _ = score_by_cell(full.predict(sc.transform(X)), "LR · 全量拟合（泄漏上界）")
    coefs = dict(zip(feat_names, (float(c) for c in full.coef_)))

    # single-feature floor, recomputed here so all rows share one code path
    rho_read, _ = score_by_cell(X[:, feat_names.index("logratio_mean")],
                                "照抄线 log(mut/wt)（对照）")

    # ---- 3. BLEND: no-evidence LLM ranking + conservation -----------------
    print("\n=== 混合基线：无证据 LLM 排名 + 保守性 ===")
    import pv2_registry as R
    snapdir = ROOT / args.snapdir
    arm = R.ARMS[args.llm_arm]
    llm_rank: dict[tuple[str, str], float] = {}
    # rankings come from the frozen episode table written by Stage 1
    epi = list(csv.DictReader(open(snapdir / "exp_1_1/episode_scores.csv")))
    src = {r["cell"]: r["source_path"] for r in epi
           if r["arm"] == args.llm_arm and r["status"] == "ok"}
    from audited_parser import parse_ranking_audited
    for cell, path in src.items():
        rec = json.loads((ROOT / path).read_text(encoding="utf-8"))
        n = int(sum(cell_of == cell))
        ids = [f"M{i:02d}" for i in range(1, 51)]
        rk = parse_ranking_audited(str(rec.get("result_text") or ""), ids).ranking
        if not rk:
            continue
        for i, m in enumerate(rk):
            llm_rank[(cell, m)] = -float(i)      # earlier = better = higher score
    have = np.array([(c, m) in llm_rank for c, m in zip(cell_of, cand_of)])
    print(f"  LLM 侧覆盖 {have.sum():,} / {len(have):,} 个候选 "
          f"（{len({c for c, _ in llm_rank})} episode，臂 {args.llm_arm}）")

    llm_s = np.zeros_like(y); cons = X[:, feat_names.index("logratio_mean")]
    for cell in sorted(set(cell_of[have])):
        k = (cell_of == cell) & have
        llm_s[k] = zscore(np.array([llm_rank[(cell, m)] for m in cand_of[k]]))
        cons[k] = zscore(cons[k])
    alphas = [round(a, 2) for a in np.linspace(0, 1, 21)]
    curve = []
    for a in alphas:
        rho, _ = score_by_cell(np.where(have, a * llm_s + (1 - a) * cons, np.nan),
                               f"  alpha={a:.2f}")
        curve.append({"alpha": a, "rho": round(rho, 4)})
    # alpha is chosen out-of-fold too, so the reported blend is not the argmax
    best_oof = []
    for tr, te in gkf.split(X, y, groups=grp):
        cells_tr = set(cell_of[tr]); cells_te = sorted(set(cell_of[te]))
        best_a, best_r = None, -9
        for a in alphas:
            p = np.where(have, a * llm_s + (1 - a) * cons, np.nan)
            per = []
            for cell in sorted(cells_tr):
                k = (cell_of == cell) & have
                if k.sum() < 3:
                    continue
                t = np.array([truth_cache[cell][m] for m in cand_of[k]])
                rho = spearmanr(p[k], t).statistic
                if rho is not None and math.isfinite(rho):
                    per.append(float(rho))
            if per and np.mean(per) > best_r:
                best_a, best_r = a, float(np.mean(per))
        best_oof.append({"fold_alpha": best_a, "n_test_cells": len(cells_te)})
    sel = max(set(b["fold_alpha"] for b in best_oof),
              key=lambda a: sum(b["fold_alpha"] == a for b in best_oof))
    print(f"\n  各折选出的 alpha: {[b['fold_alpha'] for b in best_oof]}  -> 采用 {sel}")
    rho_blend, _ = score_by_cell(
        np.where(have, sel * llm_s + (1 - sel) * cons, np.nan),
        f"混合基线 alpha={sel}（折外选出）")

    json.dump({"n_candidates": int(len(y)), "n_episodes": n_ok,
               "n_proteins": int(len(set(grp))), "features": feat_names,
               "folds": args.folds, "grouping": "uniprot",
               "rho_lr_cv": round(rho_cv, 4), "rho_lr_full_fit": round(rho_full, 4),
               "rho_readout_logratio": round(rho_read, 4),
               "blend_arm": args.llm_arm, "blend_alpha_selected": sel,
               "rho_blend": round(rho_blend, 4), "blend_curve": curve,
               "ridge_coefficients_full_fit": coefs},
              open(out / "summary.json", "w"), ensure_ascii=False, indent=2)
    with open(out / "per_episode_lr_cv.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(per_cv[0])); w.writeheader(); w.writerows(per_cv)
    with open(out / "blend_curve.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["alpha", "rho"]); w.writeheader(); w.writerows(curve)
    print(f"\n-> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
