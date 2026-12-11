#!/usr/bin/env python
"""Score the additional-analysis pilot arms and bootstrap their paired differences.

Two questions, one run of four arms on claude-opus-5 / medium / Batch API:

  SE - L        how much of the evidence gain survives once R is handed the
                substituted positions -- i.e. the biological payload alone,
                with mutation localisation held constant (R1)
  table - SE    whether the gain depends on how the evidence is laid out
  card  - SE    (R2); both carry byte-identical evidence content

Scoring reuses `pv2_core` rather than reimplementing it: the nested macro
(draw -> protein x category -> category -> mean of draws) and the paired
protein-level bootstrap must be the same estimator the paper reports, or these
numbers cannot be put beside it.

Both parsers are reported. The audited parser is the paper's method and may
append ids the model omitted; the strict parser rejects any incomplete ranking.
Three of the 806 completed cells emitted 49 of 50 ids, so the two parsers
disagree there, and reporting only the generous one would hide a real failure
mode of the model.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, List

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts/new_stage2/paper_v2"))
sys.path.insert(0, str(ROOT / "data/pg_llm/repo"))

import pv2_core as C  # noqa: E402
from src.prompt import parse_ranking  # noqa: E402

RESULTS = ROOT / "results/new_stage2/ns2_v1/api_opus5_medium"
OUT = ROOT / "results/new_stage2/additional_pilot"

# arm -> (run label, condition file stem)
ARMS = {"R": ("api_opus5_medium_R_v1", "R"),
        "L": ("api_opus5_medium_L_v1", "L"),
        "SE": ("api_opus5_medium_SE_v1", "SE"),
        "table": ("api_opus5_medium_table_v1", "SE_table"),
        "card": ("api_opus5_medium_card_v1", "SE_card")}

COMPARISONS = [
    ("L", "R", "L - R", "localisation alone: positions named, no biological fields"),
    ("SE", "L", "SE - L", "biological payload with localisation held constant"),
    ("SE", "R", "SE - R", "the whole gain this pilot decomposes"),
    ("table", "SE", "table - SE", "evidence as one table instead of two blocks"),
    ("card", "SE", "card - SE", "evidence merged per candidate, beside its sequence"),
]

#: `L - R` and `SE - L` are each measured on their own common set, so they need
#: not sum to `SE - R`, which has a third. The decomposition of interest
#: is only additive on the set all three arms answered, so it is reported there
#: as well rather than inferred from the pairwise rows.
TRIPLE = ("R", "L", "SE")


def load_rows(arm: str, parser: str, meta: Dict) -> List[dict]:
    """One row per episode; `spearman` is None whenever the arm has no ranking.

    A refusal, an overflow and an unparsable answer all arrive here as None and
    are dropped by `scorable_cells`, never scored as zero -- a constant or
    missing prediction has no Spearman, and giving it one would launder a
    failure into an average result.
    """
    label, cond = ARMS[arm]
    rows = []
    for path in sorted((RESULTS / label / "claude-opus-5").glob(f"*/{cond}.json")):
        rec = json.loads(path.read_text())
        episode = rec["episode"]
        assay, draw = episode.rsplit("_n50_b", 1)
        uni, fn = meta[assay]
        rho = None
        if rec.get("outcome") == "completed":
            text = rec.get("result_text") or ""
            if parser == "audited":
                rho, _diag = C.score_main_record(text, assay, draw)
            else:
                variants, labels = C.main_truth(assay, draw)
                ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
                ranking = parse_ranking(text, ids)
                truth = [float(labels[v["id"]]) for v in variants]
                rho = C.spearman_of_ranking(ranking, ids, truth)
        rows.append({"cell": episode, "episode": episode, "assay": assay,
                     "draw": int(draw), "uniprot": uni, "function": fn,
                     "spearman": rho, "outcome": rec.get("outcome")})
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n-boot", type=int, default=C.N_BOOT)
    ap.add_argument("--seed", type=int, default=C.BOOT_SEED)
    ap.add_argument("--out-dir", default=str(OUT))
    args = ap.parse_args()

    meta = C.load_assay_meta()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    report: Dict[str, object] = {"n_boot": args.n_boot, "seed": args.seed,
                                 "model": "claude-opus-5", "effort": "medium",
                                 "channel": "anthropic-batch-api", "by_parser": {}}

    for parser in ("audited", "strict"):
        rows = {arm: load_rows(arm, parser, meta) for arm in ARMS}

        # The unresampled bootstrap replicate must reproduce the point estimate,
        # or the interval and the number it brackets come from different
        # estimators. pv2_core asserts this; running it here catches a row
        # schema mistake before any interval is reported.
        for arm, rs in rows.items():
            scorable = [r for r in rs if r["spearman"] is not None]
            if scorable:
                C.check_bootstrap_matches_point_estimate(scorable)

        arm_stats = {}
        for arm, rs in rows.items():
            scorable = [r for r in rs if r["spearman"] is not None]
            arm_stats[arm] = {
                "n_cells": len(rs),
                "n_scorable": len(scorable),
                "n_refused": sum(1 for r in rs if r["outcome"] == "safety_block"),
                "n_unparsable": sum(1 for r in rs
                                    if r["outcome"] == "completed" and r["spearman"] is None),
                "n_assays": len({r["assay"] for r in scorable}),
                "n_proteins": len({r["uniprot"] for r in scorable}),
                "own_coverage_rho": C.nested_macro(scorable),
                "draw_se": C.draw_se(scorable),
            }

        comps = []
        for hi, lo, name, why in COMPARISONS:
            rec = C.matched_delta(hi, rows[hi], lo, rows[lo],
                                  scope="matched_shared_coverage",
                                  n_boot=args.n_boot, seed=args.seed)
            rec["comparison"] = name
            rec["question"] = why
            comps.append(rec)

        # The additive decomposition, on the cells all three arms answered.
        triple = None
        if all(a in rows for a in TRIPLE):
            cells = set.intersection(*(C.scorable_cells(rows[a]) for a in TRIPLE))
            if len(cells) >= C.MIN_COMMON_CELLS:
                r3 = {a: C.restrict(rows[a], cells) for a in TRIPLE}
                rho = {a: C.nested_macro(r3[a]) for a in TRIPLE}
                gain = rho["SE"] - rho["R"]
                triple = {
                    "n_common_cells": len(cells),
                    "n_proteins": len({r["uniprot"] for r in r3["R"]}),
                    "rho": rho,
                    "localisation_L_minus_R": rho["L"] - rho["R"],
                    "payload_SE_minus_L": rho["SE"] - rho["L"],
                    "total_SE_minus_R": gain,
                    "share_localisation": (rho["L"] - rho["R"]) / gain if gain else None,
                    "share_payload": (rho["SE"] - rho["L"]) / gain if gain else None,
                }
                for hi, lo, key in (("L", "R", "localisation"), ("SE", "L", "payload"),
                                    ("SE", "R", "total")):
                    b = C.paired_protein_bootstrap(r3[hi], r3[lo], args.n_boot, args.seed)
                    triple[f"ci_{key}"] = [b["ci_lo"], b["ci_hi"]]

        report["by_parser"][parser] = {"arms": arm_stats, "comparisons": comps,
                                       "decomposition_on_triple_common": triple}

        print(f"\n######## parser = {parser}")
        print(f"{'arm':<7}{'cells':>6}{'scored':>7}{'refused':>8}{'unparsed':>9}"
              f"{'assays':>7}{'prot':>6}{'rho':>8}")
        for arm, s in arm_stats.items():
            rho = "n/a" if s["own_coverage_rho"] is None else f"{s['own_coverage_rho']:.4f}"
            print(f"{arm:<7}{s['n_cells']:>6}{s['n_scorable']:>7}{s['n_refused']:>8}"
                  f"{s['n_unparsable']:>9}{s['n_assays']:>7}{s['n_proteins']:>6}{rho:>8}")
        print(f"\n{'comparison':<13}{'cells':>6}{'prot':>6}{'rho_hi':>9}{'rho_lo':>9}"
              f"{'delta':>9}{'95% CI':>22}{'excl 0':>8}")
        for r in comps:
            if r["delta"] is None:
                print(f"{r['comparison']:<13}{r['n_common_cells']:>6}  {r['note']}")
                continue
            ci = f"[{r['ci_lo']:+.4f}, {r['ci_hi']:+.4f}]"
            print(f"{r['comparison']:<13}{r['n_common_cells']:>6}{r['n_proteins']:>6}"
                  f"{r['rho_hi']:>9.4f}{r['rho_lo']:>9.4f}{r['delta']:>+9.4f}{ci:>22}"
                  f"{'yes' if r['ci_excludes_zero'] else 'no':>8}")

        if triple:
            t = triple
            print(f"\n  decomposition on the {t['n_common_cells']} cells "
                  f"({t['n_proteins']} proteins) all of R/L/SE answered:")
            print(f"    R {t['rho']['R']:.4f}  ->  L {t['rho']['L']:.4f}  "
                  f"->  SE {t['rho']['SE']:.4f}")
            for key, lab in (("localisation", "localisation (L-R)"),
                             ("payload", "biological payload (SE-L)"),
                             ("total", "total (SE-R)")):
                val = t[{"localisation": "localisation_L_minus_R",
                         "payload": "payload_SE_minus_L",
                         "total": "total_SE_minus_R"}[key]]
                lo, hi = t[f"ci_{key}"]
                share = ("" if key == "total" else
                         f"   {t['share_' + key] * 100:5.1f}% of the total")
                print(f"    {lab:<26}{val:+.4f}  [{lo:+.4f}, {hi:+.4f}]{share}")

    path = out_dir / "additional_pilot_results.json"
    path.write_text(json.dumps(report, indent=2))
    print(f"\nwritten: {path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
