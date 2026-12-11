#!/usr/bin/env python3
"""Recompute the manuscript's specialist contrasts from frozen episode scores.

Use the corrected category-preserving protein bootstrap, retaining the original
specialist analysis seed and episode panels. No predictions or labels are refit.
"""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import pv2_core as C

ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT / "results/new_stage2/ns2_v1/table3_matched_v13/per_episode.csv"
OUT = ROOT / "results/new_stage2/ns2_v1/table3_matched_v13_ci_snap10"
SEED = 20260925


def main() -> int:
    with SOURCE.open() as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        r["spearman"] = float(r["spearman"])
        r["draw"] = int(r["draw"])
    models = sorted({r["model"] for r in rows})
    gpt6 = next(m for m in models if "GPT-6" in m)
    opus5 = next(m for m in models if "Opus 5" in m)
    common = {r["cell"] for r in rows if r["in_global_common"] == "True"}
    assert len(common) == 254
    contrasts = []
    for hi, lo, panel in ((gpt6, "VenusREM", "strict_global_common"),
                          (gpt6, "ProSST-2048", "strict_global_common"),
                          (opus5, "VenusREM", "pairwise_common")):
        h = [r for r in rows if r["model"] == hi]
        l = [r for r in rows if r["model"] == lo]
        keep = common if panel == "strict_global_common" else None
        result = C.matched_delta(hi, h, lo, l, panel, extra_cells=keep,
                                 n_boot=10000, seed=SEED)
        matched = C.scorable_cells(h) & C.scorable_cells(l)
        if keep is not None:
            matched &= keep
        for arm in (h, l):
            C.check_bootstrap_matches_point_estimate(C.restrict(arm, matched))
        result["boot_seed"] = SEED
        contrasts.append(result)
    OUT.mkdir(parents=True, exist_ok=True)
    C.write_csv(OUT / "paired_comparisons.csv", contrasts)
    provenance = {
        "source": str(SOURCE.relative_to(ROOT)),
        "source_sha256": hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        "bootstrap_code_sha256": hashlib.sha256(Path(C.__file__).read_bytes()).hexdigest(),
        "bootstrap": "paired protein resampling preserving protein-category cells",
        "n_boot": 10000, "seed": SEED,
        "scope": "Three contrasts quoted in the manuscript; original point tables unchanged",
    }
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(json.dumps(contrasts, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
