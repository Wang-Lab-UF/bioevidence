#!/usr/bin/env python
"""Feature-fusion baselines that get the SAME evidence the LLM gets -- structure too.

An objection to Table 7 is well founded: the mechanical fusion baseline
there blends the model's no-evidence ranking with the EVOLUTIONARY readout only,
while SE hands the model structure AND evolution. The comparison therefore cannot
separate "SE wins because it has structure" from "SE wins because the LLM
processes evidence better than a rank average does".

This script closes that gap by giving the mechanical side structure as well:

    S_ro    structure only, no training
    E_ro    evolution only, no training          (the existing Table 7 readout)
    SE_ro   S_ro and E_ro rank-averaged, alpha=0.5
    F_R_S   R rank-fused with S_ro,  alpha=0.5
    F_R_E   R rank-fused with E_ro,  alpha=0.5   (== the existing Table 7 fusion)
    F_R_SE  R rank-fused with SE_ro, alpha=0.5
    SE      the LLM reading both blocks          (frozen responses, no new calls)

How S_ro is defined, and why it is not an arbitrary sum of structural fields
----------------------------------------------------------------------------
Contact number -- the count of non-local CA neighbours within 8 A -- is the
single strongest structural predictor of site-specific evolutionary variability
and mutational tolerance (Yeh et al. 2014 MBE; Shahmoradi et al. 2014 JME).
Buried, highly contacting positions tolerate substitution least. So

    S_ro(i) = - sum over i's mutated positions of CN(position)

and higher means predicted fitter, matching every other score here. The count is
read from the `Matching neighbors:` line of the very prompt the model saw, so the
baseline uses exactly the information the LLM was given -- not a richer feature
set computed behind its back. `--structure-feature rsa` swaps in +sum(RSA), the
same burial concept measured a different way, as a sensitivity check.

pLDDT is deliberately NOT a term. It is the structure predictor's confidence in
its own geometry, not a statement about the mutation; using it as a fitness score
would make the baseline a measure of how well AlphaFold modelled the protein. It
keeps the only role it has upstream: below 70 the pipeline withholds the
structural fields, and those candidates simply have no S_ro here.

Summing over sites (rather than averaging) follows the convention E_ro already
uses, so multi-site candidates are treated the same way on both sides.

A structural asymmetry to report, not to hide: the structure block is
POSITION-level and says nothing about which residue was substituted, while the
evolution block's mutant frequency is substitution-specific. S_ro is therefore
weaker by construction. That is a property of the evidence, not a handicap we
imposed -- the LLM reads the same position-level structure block.

Everything is zero-shot: no labels are fitted anywhere, and alpha is fixed at 0.5
exactly as in the published fusion, never chosen against these results.

    python pv2_fusion_structure_panel.py --out <dir>
    python pv2_fusion_structure_panel.py --out <dir> --models "GPT-5.6 Sol" --limit 60
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import pathlib
import re
import sys
from typing import Dict, List, Optional, Tuple

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/new_stage2/paper_v2"))
sys.path.insert(0, str(ROOT / "scripts/new_stage2"))
sys.path.insert(0, str(ROOT / "scripts/stage0"))
sys.path.insert(0, str(ROOT / "data/pg_llm/repo"))

import pv2_core as C                                       # noqa: E402
import pv2_fusion_baseline as F                            # noqa: E402
import pv2_fusion_all_sites as A                           # noqa: E402
import pv2_fusion_opus5_site_max as P                      # noqa: E402
from pv2_readout_baseline import EPS                       # noqa: E402
from src import prompt as pg_prompt                        # noqa: E402

ALPHA = 0.5                       # the headline, fixed, never tuned against the labels
#: Sensitivity strip. It exists to answer the obvious objection to the headline:
#: at alpha=0.5 a rank average gives the much weaker structural readout equal
#: weight, so a fusion that loses to SE might be losing only because of the
#: weight we chose. Reporting the BEST alpha for each fusion -- chosen against
#: the fusion's own rho, never against SE -- makes the comparison conservative
#: in the baseline's favour rather than ours.
ALPHAS = [0.25, 0.5, 0.75]
MIN_CANDIDATES = F.MIN_CANDIDATES

CAND = re.compile(r"^Candidate (M\d{2})\s*$", re.M)
POSITION = re.compile(r"^\s*Position (\d+):\s*$", re.M)
NEIGHBOURS = re.compile(r"Matching neighbors:\s*(\d+)")
RSA = re.compile(r"Relative solvent accessibility:\s*([\d.]+)")
PLDDT = re.compile(r"pLDDT:\s*([\d.]+)")
WITHHELD = re.compile(r"withheld as unreliable")

#: The SE prompt renders structure first, then evolution. Both repeat the same
#: `Candidate`/`Position` headers, so the structure block has to be cut out by
#: its own header before parsing or the evolution block's positions leak in.
STRUCT_ANCHOR = "structural context"
EVO_ANCHOR = "evolutionary context"

PAIRS = [("Claude Haiku 4.5", "haiku_med_SE", "haiku_med_R"),
         ("Claude Opus 4.7", "opus47_med_SE", "opus47_med_R"),
         ("GPT-5.5", "gpt55_med_SE", "gpt55_med_R"),
         ("Claude Opus 4.8", "opus48_med_SE", "opus48_med_R"),
         ("GPT-5.6 Sol", "gpt56_med_SE", "gpt56_med_R"),
         ("Claude Opus 5", "opus5_max_SE", "site_opus5_max_R")]


def structure_segment(text: str) -> str:
    """The structure block alone, located by its header rather than by offset."""
    i = text.find(STRUCT_ANCHOR)
    if i < 0:
        raise ValueError("no structural context block")
    j = text.find(EVO_ANCHOR, i)
    return text[i:j if j > i else len(text)]


def parse_structure_sites(text: str, expected: Dict[str, List[int]]):
    """candidate -> position -> fields, plus a per-candidate missing reason.

    Unlike the evolution parser this must NOT hard-fail on absent fields: the
    pipeline legitimately withholds structure wherever pLDDT < 70, and DSSP does
    not always cover a residue. Those are real, reportable states. What stays a
    hard failure is structural nonsense -- an unexpected candidate, a duplicated
    position, a value outside its range -- because that means the parse is wrong
    rather than the data thin.
    """
    seg = structure_segment(text)
    out: Dict[str, Dict[int, dict]] = {mid: {} for mid in expected}
    hits = list(CAND.finditer(seg))
    for idx, m in enumerate(hits):
        mid = m.group(1)
        if mid not in expected:
            raise ValueError(f"unexpected candidate in structure block: {mid}")
        end = hits[idx + 1].start() if idx + 1 < len(hits) else len(seg)
        body = seg[m.end():end]
        positions = list(POSITION.finditer(body))
        for j, pm in enumerate(positions):
            stop = positions[j + 1].start() if j + 1 < len(positions) else len(body)
            block = body[pm.end():stop]
            pos = int(pm.group(1))
            if pos in out[mid]:
                raise ValueError(f"duplicate structural position: {mid}, {pos}")
            cn = NEIGHBOURS.search(block)
            rsa = RSA.search(block)
            plddt = PLDDT.search(block)
            rec = {"cn": int(cn.group(1)) if cn else None,
                   "rsa": float(rsa.group(1)) if rsa else None,
                   "plddt": float(plddt.group(1)) if plddt else None,
                   "withheld": bool(WITHHELD.search(block))}
            if rec["rsa"] is not None and not 0.0 <= rec["rsa"] <= 2.0:
                raise ValueError(f"RSA out of range: {mid}, {pos}, {rec['rsa']}")
            out[mid][pos] = rec
    for mid, want in expected.items():
        if set(out[mid]) != set(want):
            raise ValueError(f"structure sites mismatch for {mid}: "
                             f"expected {want}, got {sorted(out[mid])}")
    return out


def structure_score(sites: Dict[int, dict], feature: str) -> Tuple[Optional[float], str]:
    """(S_ro, reason). None whenever any mutated position lacks the feature.

    All-or-nothing per candidate on purpose: scoring a two-site mutant from the
    one site that happens to have structure would make it incomparable with a
    two-site mutant scored from both, and the difference would look like signal.
    """
    key = "cn" if feature == "cn" else "rsa"
    vals, withheld = [], False
    for rec in sites.values():
        if rec["withheld"]:
            withheld = True
        v = rec.get(key)
        if v is None:
            return None, ("plddt_below_70" if rec["withheld"] else f"{key}_not_computed")
        vals.append(v)
    if not vals:
        return None, "no_positions"
    # higher = predicted fitter: more contacts means more buried means less
    # tolerant, while more solvent exposure means more tolerant.
    score = -sum(vals) if key == "cn" else sum(vals)
    return score, ("ok_withheld_elsewhere" if withheld else "ok")


def evolution_score(sites: Dict[int, Tuple[float, float]]) -> float:
    return sum(math.log((mut + EPS) / (wt + EPS)) for wt, mut in sites.values())


def ranks(order: List[str]) -> Dict[str, int]:
    return {m: i + 1 for i, m in enumerate(order)}


def rank_by_score(keep: List[str], score: Dict[str, float]) -> Dict[str, int]:
    """1 = highest score. Ties broken by candidate id purely for determinism.

    The tie-break never reaches a reported number: every quantity below is fed
    to Spearman as a SCORE, and tied scores get averaged ranks there. The order
    only has to be reproducible.
    """
    return ranks(sorted(keep, key=lambda m: (-score[m], m)))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--snapdir", default=str(
        ROOT / "results/new_stage2/paper_v2_analysis_snap10"))
    ap.add_argument("--structure-feature", choices=["cn", "rsa"], default="cn",
                    help="cn = -sum(contact number) [headline]; rsa = +sum(RSA) [sensitivity]")
    ap.add_argument("--models", nargs="*", default=None, help="subset of model labels")
    ap.add_argument("--limit", type=int, default=0, help="first N episodes (smoke)")
    ap.add_argument("--n-boot", type=int, default=C.N_BOOT)
    ap.add_argument("--seed", type=int, default=C.BOOT_SEED)
    args = ap.parse_args()

    out_dir = pathlib.Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("PV2_SNAPDIR", args.snapdir)

    snap = C.Snapshot.from_json(json.load(
        open(pathlib.Path(args.snapdir) / "snapshot_manifest.json")))
    meta = C.load_assay_meta()
    cells = C.load_main_episodes()
    if args.limit:
        cells = cells[:args.limit]

    # ---- readouts, parsed once from the prompts the models were actually sent
    s_ro: Dict[str, Dict[str, float]] = {}
    e_ro: Dict[str, Dict[str, float]] = {}
    missing: Dict[str, int] = {}
    for cell in cells:
        path = F.PROMPTS / cell / "SE.txt"
        if not path.exists():
            missing["prompt_absent"] = missing.get("prompt_absent", 0) + 1
            continue
        text = path.read_text(encoding="utf-8")
        assay, draw = cell.rsplit("_n50_b", 1)
        variants, _ = C.main_truth(assay, draw)
        expected = {f"M{i:02d}": A.mutation_positions(v["id"])
                    for i, v in enumerate(variants, 1)}
        ev_sites = A.parse_evolution_sites(text, expected)
        st_sites = parse_structure_sites(text, expected)
        e_ro[cell] = {mid: evolution_score(s) for mid, s in ev_sites.items()}
        sc = {}
        for mid, s in st_sites.items():
            v, why = structure_score(s, args.structure_feature)
            if v is None:
                missing[why] = missing.get(why, 0) + 1
            else:
                sc[mid] = v
        s_ro[cell] = sc

    n_ok = sum(1 for c in s_ro if len(s_ro[c]) >= MIN_CANDIDATES)
    print(f"episodes parsed            : {len(s_ro)} / {len(cells)}")
    print(f"  with >= {MIN_CANDIDATES} S_ro candidates : {n_ok}")
    print(f"  candidate-level S_ro gaps: "
          f"{json.dumps(missing, ensure_ascii=False) if missing else 'none'}")

    pairs = [p for p in PAIRS if args.models is None or p[0] in args.models]
    cache: Dict[str, dict] = {}
    per_model, contrasts, skipped = [], [], []
    public_audit = None

    def rankings_for(key: str) -> dict:
        """Opus 5's headline R is the public max-effort trace, not a registry arm.

        The published panel pairs opus5_max_SE with the site's own max-R rather
        than our in-house medium-R, because comparing a max SE against a medium R
        would put an effort difference inside the evidence contrast. The registry
        has no key for it, so it is loaded the same way the panel loads it.
        """
        nonlocal public_audit
        if key != "site_opus5_max_R":
            return F.arm_rankings(key, snap, meta, cells)
        ranks_map, audit = P.public_rankings(meta)
        public_audit = audit
        return {c: v for c, v in ranks_map.items() if c in set(cells)}

    for label, se_k, r_k in pairs:
        try:
            for k in (se_k, r_k):
                if k not in cache:
                    cache[k] = rankings_for(k)
        except Exception as e:                                      # noqa: BLE001
            # One unavailable arm must not cost the other five models their
            # tables -- the previous run lost every CSV to exactly this.
            print(f"  {label}: arm unavailable ({type(e).__name__}: {e}); skipped")
            skipped.append({"model": label, "reason": f"{type(e).__name__}: {e}"})
            continue
        se_map, r_map = cache[se_k], cache[r_k]
        common = sorted(set(se_map) & set(r_map)
                        & {c for c in s_ro if len(s_ro[c]) >= MIN_CANDIDATES}
                        & {c for c in e_ro if len(e_ro[c]) >= MIN_CANDIDATES})

        buckets = ["R", "SE", "S_ro", "E_ro", "SE_ro", "F_R_S", "F_R_E", "F_R_SE"]
        strip = [f"{f}@{a}" for f in ("F_R_S", "F_R_E", "F_R_SE")
                 for a in ALPHAS if a != ALPHA]
        acc: Dict[str, list] = {b: [] for b in buckets + strip}
        kept_sizes = []

        for cell in common:
            assay, draw = cell.rsplit("_n50_b", 1)
            variants, labels = C.main_truth(assay, draw)
            ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
            truth = {m: float(labels[v["id"]]) for m, v in zip(ids, variants)}
            rk_R, row_R = r_map[cell]
            rk_SE, _ = se_map[cell]
            sS, sE = s_ro[cell], e_ro[cell]
            # ONE candidate set for every method in this cell. Letting the
            # structure-poor candidates stay in for the methods that can score
            # them would compare numbers computed on different data.
            keep = [m for m in ids
                    if m in sS and m in sE and m in set(rk_R) and m in set(rk_SE)]
            if len(keep) < MIN_CANDIDATES:
                continue
            kept_sizes.append(len(keep))

            pos_R = ranks([m for m in rk_R if m in set(keep)])
            pos_SE = ranks([m for m in rk_SE if m in set(keep)])
            pos_S = rank_by_score(keep, sS)
            pos_E = rank_by_score(keep, sE)
            # SE_ro is the mechanical counterpart of what the LLM is asked to do:
            # combine the two evidence sources. Same alpha, same rank average.
            se_ro_score = {m: -(ALPHA * pos_S[m] + (1 - ALPHA) * pos_E[m]) for m in keep}
            pos_SEro = rank_by_score(keep, se_ro_score)

            y = [truth[m] for m in keep]
            base = {k2: row_R[k2] for k2 in ("assay", "draw", "uniprot", "function", "cell")}

            def add(bucket: str, score: Dict[str, float]) -> None:
                rho = pg_prompt.spearman([score[m] for m in keep], y)
                if math.isfinite(rho):
                    acc[bucket].append({**base, "spearman": rho})

            add("R", {m: -pos_R[m] for m in keep})
            add("SE", {m: -pos_SE[m] for m in keep})
            add("S_ro", {m: -pos_S[m] for m in keep})
            add("E_ro", {m: -pos_E[m] for m in keep})
            add("SE_ro", se_ro_score)
            for name, other in (("F_R_S", pos_S), ("F_R_E", pos_E), ("F_R_SE", pos_SEro)):
                for a in ALPHAS:
                    bucket = name if a == ALPHA else f"{name}@{a}"
                    add(bucket, {m: -(a * pos_R[m] + (1 - a) * other[m]) for m in keep})

        if len(acc["R"]) < 10:
            print(f"  {label}: only {len(acc['R'])} common cells, skipped")
            continue

        for rows in acc.values():
            C.check_bootstrap_matches_point_estimate(rows)
        rho = {b: C.nested_macro(acc[b]) for b in buckets + strip}

        # Per fusion family, the alpha in the strip that is best FOR THAT FUSION.
        # SE is then compared against that, so "the fusion lost because alpha was
        # unkind to structure" is answered with a number instead of an argument.
        best_alpha, best_bucket = {}, {}
        for fam in ("F_R_S", "F_R_E", "F_R_SE"):
            cands = [(a, fam if a == ALPHA else f"{fam}@{a}") for a in ALPHAS]
            a_star, b_star = max(cands, key=lambda ab: rho[ab[1]])
            best_alpha[fam], best_bucket[fam] = a_star, b_star

        rec = {"model": label, "arm_SE": se_k, "arm_R": r_k,
               "structure_feature": args.structure_feature, "alpha": ALPHA,
               "n_common_cells": len(acc["R"]),
               "n_assays": len({x["assay"] for x in acc["R"]}),
               "n_proteins": len({x["uniprot"] for x in acc["R"]}),
               "median_candidates_kept": (sorted(kept_sizes)[len(kept_sizes) // 2]
                                          if kept_sizes else None)}
        rec.update({f"rho_{b}": rho[b] for b in buckets + strip})
        for fam in ("F_R_S", "F_R_E", "F_R_SE"):
            rec[f"best_alpha_{fam}"] = best_alpha[fam]
            rec[f"rho_{fam}_best_alpha"] = rho[best_bucket[fam]]
        per_model.append(rec)

        fixed = ["S_ro", "E_ro", "SE_ro", "F_R_S", "F_R_E", "F_R_SE", "R"]
        # A family whose best alpha IS the headline 0.5 would otherwise be
        # contrasted twice and appear as a duplicate row in the CSV.
        extra = [b for b in dict.fromkeys(best_bucket.values()) if b not in fixed]
        for b in fixed + extra:
            d = C.matched_delta(se_k, acc["SE"], b, acc[b],
                                f"matched_shared_coverage · SE vs {b}",
                                n_boot=args.n_boot, seed=args.seed)
            contrasts.append({"model": label, "baseline": b,
                              "structure_feature": args.structure_feature,
                              "rho_SE": rho["SE"], "rho_baseline": rho[b],
                              "delta_SE_minus_baseline": d["delta"],
                              "ci_lo": d["ci_lo"], "ci_hi": d["ci_hi"],
                              "ci_excludes_zero": d["ci_excludes_zero"],
                              "n_common_cells": d["n_common_cells"],
                              "n_proteins": d["n_proteins"], "n_boot": d["n_boot"]})

        print(f"\n  {label}  ({rec['n_common_cells']} cells, {rec['n_proteins']} proteins, "
              f"median {rec['median_candidates_kept']} candidates)")
        for b in buckets:
            print(f"    {b:8} {rho[b]:+.4f}")

    for name, rows in (("fusion_structure_panel.csv", per_model),
                       ("fusion_structure_contrasts.csv", contrasts)):
        if rows:
            with open(out_dir / name, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0]))
                w.writeheader()
                w.writerows(rows)
    (out_dir / "manifest.json").write_text(json.dumps(
        {"alpha": ALPHA, "epsilon": EPS, "structure_feature": args.structure_feature,
         "snapdir": args.snapdir, "n_boot": args.n_boot, "seed": args.seed,
         "n_episodes_considered": len(cells),
         "candidate_level_S_ro_gaps": missing,
         "structure_score": ("-sum(contact number over mutated positions)"
                             if args.structure_feature == "cn"
                             else "+sum(RSA over mutated positions)"),
         "note": "zero-shot throughout; alpha fixed at 0.5 and never chosen "
                 "against these results; pLDDT is a gate upstream, never a score"},
        indent=2, ensure_ascii=False))
    print(f"\nwritten: {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
