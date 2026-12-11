#!/usr/bin/env python
"""Export the candidate-level inputs the fusion and depth analyses consume.

Those analyses re-read the raw per-episode model responses (hundreds of GB) to
recover each arm's ordering of the 50 candidates. That makes them impossible to
re-run from a code release. Everything they actually need is small: the ordering
itself, the evidence readout score, and the measured fitness.

Compact tables, all gzipped CSV:

  rankings.csv.gz    arm, cell, candidate, rank        (1 = predicted best)
  candidates.csv.gz  variant, depth, all-site/first-site evidence scores, fitness
  evolution_sites.csv.gz  cell, candidate, position, wt_frequency, mutant_frequency

`s_evidence` sums log((mutant freq + eps) / (wild-type freq + eps)) over all
mutated sites in the SE prompt. `s_evidence_first_site` retains the historical
readout only for archival comparisons. `fitness` is
the measured DMS value from the benchmark's own split file.

With these, the fused rankings, the depth strata and the weight regression are
all reproducible without a single raw response. Read-only; a few minutes.
"""
from __future__ import annotations

import argparse, csv, gzip, json, math, os, pathlib, sys

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/new_stage2/paper_v2"))
sys.path.insert(0, str(ROOT / "scripts/new_stage2"))
sys.path.insert(0, str(ROOT / "scripts/stage0"))
import pv2_core as C                                      # noqa: E402
import pv2_registry as R                                  # noqa: E402
import pv2_load as L                                      # noqa: E402
from pv2_readout_baseline import parse_blocks, EPS        # noqa: E402
from pv2_fusion_all_sites import parse_evolution_sites, mutation_positions  # noqa: E402
from audited_parser import parse_ranking_audited          # noqa: E402

PROMPTS = ROOT / "data/processed/new_stage2/ns2_v1/prompts"
SNAPDIR = pathlib.Path(os.environ.get(
    "PV2_SNAPDIR", ROOT / "results/new_stage2/paper_v2_analysis_snap10"))
OUT = pathlib.Path(os.environ.get(
    "PV2_EXTRA_OUT", ROOT / "results/new_stage2/paper_v2_candidate_level"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(OUT))
    ap.add_argument("--candidates-only", action="store_true",
                    help="Update evidence/fitness exports while preserving frozen ranking exports")
    a = ap.parse_args()
    out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True)
    snap = C.Snapshot.from_json(json.load(open(SNAPDIR / "snapshot_manifest.json")))
    meta, cells = C.load_assay_meta(), C.load_main_episodes()

    # ---- per-candidate truth and evidence, one row per (episode, candidate)
    n_ev = 0
    with gzip.open(out / "candidates.csv.gz", "wt", newline="") as fh, \
            gzip.open(out / "evolution_sites.csv.gz", "wt", newline="") as site_fh:
        w = csv.writer(fh)
        sw = csv.writer(site_fh)
        w.writerow(["cell", "candidate", "variant", "n_sites", "s_evidence", "s_evidence_first_site", "fitness"])
        sw.writerow(["cell", "candidate", "position", "wt_frequency", "mutant_frequency"])
        for cell in cells:
            assay, draw = cell.rsplit("_n50_b", 1)
            variants, labels = C.main_truth(assay, draw)
            p = PROMPTS / cell / "SE.txt"
            text = p.read_text(encoding="utf-8")
            expected = {f"M{i:02d}": mutation_positions(v["id"]) for i, v in enumerate(variants, 1)}
            sites = parse_evolution_sites(text, expected)
            blocks = parse_blocks(text)
            for i, v in enumerate(variants, 1):
                m = f"M{i:02d}"
                b = blocks.get(m, {})
                terms = []
                for position, (wt, mut) in sites[m].items():
                    sw.writerow([cell, m, position, repr(wt), repr(mut)])
                    terms.append(math.log((mut + EPS) / (wt + EPS)))
                first = math.log((b["mut_freq"] + EPS) / (b["wt_freq"] + EPS))
                assert terms[0] == first
                s = repr(sum(terms))
                n_ev += 1
                # repr(), not %g: a 10-significant-digit round trip moves the
                # largest fitness values by up to 0.05 and reorders candidates
                # in two episodes, so the exported table would not reproduce the
                # scores it is meant to certify
                w.writerow([cell, m, v["id"], len(v["id"].split(":")), s, repr(first),
                            repr(float(labels[v["id"]]))])
    print("candidates.csv.gz  %d episodes, %d candidates with an evidence score"
          % (len(cells), n_ev))

    # ---- each arm's ordering
    n_rows = n_arms = 0
    if not a.candidates_only:
        export_rankings(out, snap, meta, cells)

    (out / "provenance.json").write_text(json.dumps({
        "snapshot_dir": str(SNAPDIR.relative_to(ROOT)),
        "snapshot_time": snap.taken_at,
        "evidence_readout": "sum over all mutated sites of log((mutant_freq + 1e-9) / (wild_type_freq + 1e-9))",
        "multi_site_convention": "all positions validated against mutation labels; no omitted sites",
        "legacy_field": "s_evidence_first_site is only for historical first-site panels",
        "site_table": "evolution_sites.csv.gz supports independent readout reconstruction",
        "rank_convention": "1 = predicted best",
        "rankings_preserved": a.candidates_only,
    }, indent=1))
    for f in ("candidates.csv.gz", "evolution_sites.csv.gz", "rankings.csv.gz", "provenance.json"):
        if (out / f).exists():
            print("-> %s  %.1f MB" % (f, (out / f).stat().st_size / 1e6))
    return 0


def export_rankings(out, snap, meta, cells):
    n_rows = n_arms = 0
    with gzip.open(out / "rankings.csv.gz", "wt", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["arm", "cell", "candidate", "rank"])
        for key, arm in R.ARMS.items():
            if arm["benchmark"] != "main" or arm.get("source") != "ours":
                continue
            rows, _ = L.load_main_arm(arm, snap, meta, cells)
            n_this = 0
            for r in rows:
                if r["spearman"] is None:
                    continue
                rec = json.loads((ROOT / r["source_path"]).read_text(encoding="utf-8"))
                assay, draw = r["cell"].rsplit("_n50_b", 1)
                variants, _ = C.main_truth(assay, draw)
                ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
                rk = parse_ranking_audited(
                    str(rec.get("result_text") or ""), ids).ranking
                if rk is None:
                    continue
                for pos, m in enumerate(rk, 1):
                    w.writerow([key, r["cell"], m, pos])
                n_this += 1
            n_arms += 1; n_rows += n_this
            print("  %-18s %4d episodes" % (key, n_this))
    print("rankings.csv.gz    %d arms, %d episode orderings" % (n_arms, n_rows))



if __name__ == "__main__":
    raise SystemExit(main())
