#!/usr/bin/env python
"""Candidate-level depth split with 2-site and >=3-site candidates merged.

`pv2_depth_strata.py` splits an episode's candidates into 1 / 2 / >=3 sites.
The >=3 bin rests on 29-33 episodes, too thin to quote. This script recomputes
the same split with a single `>=2 sites` (multi-site) bin so the figure can show
one contrast per model instead of a three-bar decline with an underpowered tail.

The merged bin is NOT an average of the 2-site and >=3-site rho values -- those
are Spearmans over different candidate sets and do not pool. It is recomputed
from the rankings: within an episode, take every candidate carrying >=2
substitutions, rank them against their own truth, and aggregate as
`pv2_depth_strata` does (plain_mean, the convention that script calibrated
against the site's published depth numbers).

As a check the script also recomputes the 1 / 2 / >=3 bins and asserts they
reproduce the snap5 table, so a difference in the merged bin cannot be a
difference in how the split was done.

Read-only, ~6 arms x ~600 episodes of JSON. No SLURM needed.
"""
from __future__ import annotations

import csv, json, math, os, pathlib, statistics as st, sys

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/new_stage2/paper_v2"))
sys.path.insert(0, str(ROOT / "scripts/new_stage2"))
sys.path.insert(0, str(ROOT / "scripts/stage0"))
import pv2_core as C                                   # noqa: E402
import pv2_registry as R                               # noqa: E402
import pv2_load as L                                   # noqa: E402
from pv2_depth_strata import plain_mean                # noqa: E402
from audited_parser import parse_ranking_audited       # noqa: E402
from src import prompt as pg_prompt                    # noqa: E402

SNAPDIR = pathlib.Path(os.environ.get(
    "PV2_SNAPDIR", ROOT / "results/new_stage2/paper_v2_analysis_snap5"))
REF = ROOT / "results/new_stage2/paper_v2_depth_strata_snap5/depth_candidate_split.csv"
OUT = pathlib.Path(os.environ.get(
    "PV2_EXTRA_OUT", ROOT / "results/new_stage2/paper_v2_depth_merge_snap5"))

PAIRS = [("GPT-5.6 Sol · medium", "gpt56_med_SE", "gpt56_med_R"),
         ("Claude Opus 4.8 · medium", "opus48_med_SE", "opus48_med_R"),
         ("Claude Opus 4.7 · medium", "opus47_med_SE", "opus47_med_R"),
         ("GPT-5.5 · medium", "gpt55_med_SE", "gpt55_med_R"),
         ("Claude Haiku 4.5 · medium", "haiku_med_SE", "haiku_med_R"),
         # Opus 5 has no medium SE arm, so this pair crosses effort tiers
         ("Claude Opus 5 · SE max vs R medium", "opus5_max_SE", "opus5_med_R")]

BINS = [("1_site", lambda n: n == 1), ("ge2_sites", lambda n: n >= 2),
        ("2_sites", lambda n: n == 2), ("ge3_sites", lambda n: n >= 3)]
MIN_CANDIDATES = 3          # same floor as pv2_depth_strata: below this a
                            # Spearman inside the bin is degenerate


def bins_for_arm(key, snap, meta, cells):
    rows, _ = L.load_main_arm(R.ARMS[key], snap, meta, cells)
    acc = {b: [] for b, _ in BINS}
    for r in rows:
        if r["spearman"] is None:
            continue
        rec = json.loads((ROOT / r["source_path"]).read_text(encoding="utf-8"))
        assay, draw = r["cell"].rsplit("_n50_b", 1)
        variants, labels = C.main_truth(assay, draw)
        ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
        ranking = parse_ranking_audited(str(rec.get("result_text") or ""), ids).ranking
        if ranking is None:
            continue
        pos = {m: i for i, m in enumerate(ranking)}
        truth = {m: float(labels[v["id"]]) for m, v in zip(ids, variants)}
        nsub = {m: len(v["id"].split(":")) for m, v in zip(ids, variants)}
        base = {k: r[k] for k in ("assay", "draw", "uniprot", "function", "cell")}
        for bname, test in BINS:
            sel = [m for m in ids if test(nsub[m])]
            if len(sel) < MIN_CANDIDATES:
                continue
            rho = pg_prompt.spearman([-pos[m] for m in sel], [truth[m] for m in sel])
            if math.isfinite(rho):
                acc[bname].append({**base, "spearman": rho,
                                   "n_candidates": len(sel)})
    return acc


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    snap = C.Snapshot.from_json(json.load(open(SNAPDIR / "snapshot_manifest.json")))
    meta, cells = C.load_assay_meta(), C.load_main_episodes()
    ref = {r["arm"]: r for r in csv.DictReader(REF.open())}

    per_arm, rows_out = {}, []
    for key in dict.fromkeys(k for _, a, b in PAIRS for k in (a, b)):
        acc = bins_for_arm(key, snap, meta, cells)
        per_arm[key] = acc
        rec = {"arm": key, "label": R.ARMS[key]["label"], "aggregation": "plain_mean"}
        for bname, _ in BINS:
            rec[f"rho_{bname}"] = plain_mean(acc[bname])
            # also carried so the aggregation choice can be audited: the site's
            # published depth numbers are plain means, not nested macros, but
            # the paper's Table S2 caption says nested macro, so both are kept
            rec[f"rho_nested_{bname}"] = C.nested_macro(acc[bname])
            rec[f"n_episodes_{bname}"] = len(acc[bname])
            rec[f"n_assays_{bname}"] = len({x["assay"] for x in acc[bname]})
            rec[f"median_candidates_{bname}"] = (
                st.median([x["n_candidates"] for x in acc[bname]])
                if acc[bname] else None)
        rec["snapshot_time"] = snap.taken_at
        rows_out.append(rec)
        # the three original bins must reproduce snap5 exactly
        for bname in ("1_site", "2_sites", "ge3_sites"):
            want = float(ref[key]["rho_" + bname])
            got = rec["rho_" + bname]
            assert abs(got - want) < 1e-9, (key, bname, got, want)
        print(f"  {rec['label'][:34]:34s} "
              + "  ".join(f"{b} {rec['rho_' + b]:.4f} (n={rec['n_episodes_' + b]})"
                          for b, _ in BINS))

    with open(OUT / "depth_candidate_merged.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_out[0]))
        w.writeheader(); w.writerows(rows_out)

    print("\n  SE - R, candidate level")
    dl = []
    for name, hi, lo in PAIRS:
        for bname in ("1_site", "ge2_sites"):
            h = per_arm[hi][bname]
            l = per_arm[lo][bname]
            rec = C.matched_delta(hi, h, lo, l,
                                  f"matched_shared_coverage · candidate {bname}")
            rec.update({"pair": name, "depth_bin": bname,
                        "snapshot_time": snap.taken_at})
            dl.append(rec)
            ci = ("—" if rec["ci_lo"] is None
                  else f"[{rec['ci_lo']:+.4f}, {rec['ci_hi']:+.4f}]")
            print(f"  {name[:34]:34s} {bname:10s} Δ {rec['delta']:+.4f} {ci}  "
                  f"n={rec['n_common_cells']:>3}/{rec['n_common_assays']:>3}")
    with open(OUT / "depth_candidate_merged_delta.csv", "w", newline="") as fh:
        cols = sorted({k for r in dl for k in r})
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(dl)
    print(f"\n-> {(OUT / 'depth_candidate_merged.csv').relative_to(ROOT)}")
    print(f"-> {(OUT / 'depth_candidate_merged_delta.csv').relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
