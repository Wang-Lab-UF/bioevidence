#!/usr/bin/env python
"""Check the nested-macro implementation against numbers PG-LLM published.

Two independent checks, both on the site's per-assay table, which was itself
verified against the printed paper numbers to within 0.0004:

  VenusREM        0.523   (specialist, 217 assays)
  ESM2_650M       0.411   (specialist, 217 assays)

Both targets are deterministic specialists on purpose. `per_assay.json` carries a
single spearman per (assay, model) that is ALREADY averaged over the three seeds,
so a nested macro computed from it is the draw-mean-first convention. For a
deterministic predictor the two conventions coincide and the published number is
reproducible; for an LLM they do not, and the site's headline (mean of three
per-seed nested macros) cannot be rebuilt from this file at all. claude-opus-5 is
kept below as a NON-BLOCKING probe that measures exactly that gap.

and one internal check: this module's `nested_macro` must agree exactly with
`score_p1_results.headline_paper`, the implementation every earlier New Stage 2
number was produced with. If the two ever diverge, the package refuses to run,
because the paper would then contain two incompatible aggregations.
"""
from __future__ import annotations

import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pv2_core as C

TARGETS = [("VenusREM", 0.523, 0.0015), ("ESM2_650M", 0.411, 0.0015)]
# informational only: seed-averaged input vs per-seed published headline
PROBES = [("claude-opus-5", 0.406)]


def main() -> int:
    meta = C.load_assay_meta()
    results = []
    ok = True
    for key, published, tol in TARGETS:
        rows = C.site_rows(key, meta)
        if not rows:
            print(f"{key:16s} 站点数据里没有这个键——检查 per_assay.json 的拼写",
                  file=sys.stderr)
            ok = False
            results.append({"check": f"site:{key}", "n_assays": 0,
                            "reproduced": None, "published": published,
                            "abs_diff": None, "tolerance": tol, "passed": False,
                            "note": "key not found in per_assay.json"})
            continue
        got = C.nested_macro(rows)
        diff = None if got is None else abs(got - published)
        passed = got is not None and diff <= tol
        ok &= passed
        results.append({"check": f"site:{key}", "n_assays": len(rows),
                        "reproduced": got, "published": published,
                        "abs_diff": diff, "tolerance": tol, "passed": passed})
        print(f"{key:16s} 复算 {got:.4f}  论文 {published:.3f}  差 {diff:.4f}  "
              f"assay {len(rows)}  {'通过' if passed else '不通过'}")

    for key, published in PROBES:
        rows = C.site_rows(key, meta)
        got = C.nested_macro(rows)
        gap = None if got is None else got - published
        print(f"[探针，不阻断] {key:16s} 由 seed 平均后的 per-assay 复算 {got:.4f}  "
              f"站点逐 seed 口径 {published:.3f}  相差 {gap:+.4f}")
        results.append({"check": f"probe:{key}", "n_assays": len(rows),
                        "reproduced": got, "published": published,
                        "abs_diff": abs(gap), "tolerance": None, "passed": None,
                        "note": "口径差，非错误：per_assay.json 是 seed 平均后的值，"
                                "站点 headline 是三个 seed 各自 nested-macro 的均值"})

    # internal: same rule, the implementation the project already reported with
    sys.path.insert(0, str(C.ROOT / "scripts/new_stage2"))
    from score_p1_results import headline_paper
    rng = random.Random(7)
    worst = 0.0
    for _ in range(20):
        rows = [{"assay": f"A{i%37}", "draw": rng.choice([1, 2, 3]),
                 "uniprot": f"P{i%23}", "function": rng.choice(list(C.SELECTION_TYPES)),
                 "spearman": rng.uniform(-1, 1)} for i in range(400)]
        a, b = C.nested_macro(rows), headline_paper(rows)
        worst = max(worst, abs(a - b))
    print(f"与 score_p1_results.headline_paper 的最大偏差 {worst:.2e}  "
          f"{'通过' if worst < 1e-12 else '不通过'}")
    ok &= worst < 1e-12
    results.append({"check": "nested_macro == headline_paper", "n_assays": None,
                    "reproduced": worst, "published": 0.0, "abs_diff": worst,
                    "tolerance": 1e-12, "passed": bool(worst < 1e-12)})

    C.write_json(C.OUT_ROOT / "_cache" / "validation.json",
                 {"all_passed": bool(ok), "checks": results})
    if not ok:
        print("验证未通过，分析不应继续", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
