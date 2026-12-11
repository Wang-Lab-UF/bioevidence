#!/usr/bin/env python3
"""Step 3: turn the P5 jackhmmer alignments into per-site evolution evidence.

Weighting, N_eff and the site frequencies all come from ProteinGym's own
`MSA_processing` (vendored verbatim under data/proteingym/msa/official_code), so
the numbers are produced by the same code that produced the 217's. Only the
alignment differs, and every way in which it differs is recorded in
p5_protocol_frozen.json: UniRef90 rather than UniRef100, a fixed 0.5 bits per
residue rather than a sweep, and the whole parent protein rather than an
official MSA_start/MSA_end window.

Entropy is log2 over the 20 standard amino acids with gaps excluded from the
denominator, matching the 217 (user decision 2026-09-14, item 6).

A site that cannot be scored gets an explicit status and NO numbers. Writing a
zero frequency where the alignment has no information would be worse than
writing nothing, because a zero reads as "never observed in evolution", which is
a strong claim.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "data/proteingym/msa/official_code"))

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"

#: Below this effective depth an alignment carries no evolutionary information,
#: and reporting frequencies from it would actively mislead: an MSA reduced to
#: the query alone yields "wild-type frequency 1.0, entropy 0.0" at every site,
#: which reads as perfect conservation. The threshold is not invented — across
#: the 217 ProteinGym assays the smallest MSA_N_eff is 2.2 and none is below 2,
#: so an N_eff under 2 lies outside anything the benchmark ever shipped.
MIN_NEFF = 2.0
VIRAL_THETA = 0.01
DEFAULT_THETA = 0.2


def site_blocks(proc, wt: str) -> dict:
    """One block per 1-based position of the query, using weighted counts."""
    import numpy as np

    seqs = list(proc.seq_name_to_sequence.values())
    weights = np.asarray(proc.weights, dtype=float)
    neff = float(proc.Neff)
    depth = len(seqs)
    if neff < MIN_NEFF:
        return {pos: {"status": "insufficient_alignment_depth",
                      "msa_depth": depth, "effective_depth": round(neff, 4)}
                for pos in range(1, len(wt) + 1)}

    # focus columns are the query's own residues, in order
    cols = [i for i, c in enumerate(seqs[0]) if c.isupper() or c == "-"]
    out = {}
    for pos in range(1, len(wt) + 1):
        if pos - 1 >= len(cols):
            out[pos] = {"status": "outside_msa_range"}
            continue
        col = cols[pos - 1]
        wsum = 0.0
        counts = Counter()
        for s, w in zip(seqs, weights):
            aa = s[col].upper() if col < len(s) else "-"
            if aa in ALPHABET:
                counts[aa] += w
                wsum += w
        if wsum <= 0:
            out[pos] = {"status": "no_standard_residue"}
            continue
        wt_aa = wt[pos - 1]
        freqs = {a: counts[a] / wsum for a in ALPHABET if counts[a] > 0}
        ent = -sum(p * math.log2(p) for p in freqs.values() if p > 0)
        ent = abs(ent)          # a single-residue column gives -0.0, which prints ugly
        out[pos] = {"status": "ok",
                    "msa_depth": depth,
                    "effective_depth": round(neff, 4),
                    "site_coverage": round(wsum / float(weights.sum()), 4),
                    "wt_frequency": round(freqs.get(wt_aa, 0.0), 4),
                    "site_entropy": round(ent, 4),
                    "_freqs": {a: round(p, 4) for a, p in freqs.items()}}
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--a2m", default="data/processed/new_stage2/ns2_v1/p5_msa/a2m")
    ap.add_argument("--weights", default="data/processed/new_stage2/ns2_v1/p5_msa/weights")
    ap.add_argument("--out", default="data/processed/new_stage2/ns2_v1/p5_msa/evidence")
    ap.add_argument("--num-cpus", type=int, default=1)
    args = ap.parse_args()

    from msa_utils import MSA_processing

    umap = json.loads((ROOT / "metadata/new_stage2/ns2_v1/p5_uniprot_map.json").read_text())
    # A parent is viral if any assay mapped to it is; theta follows the 217 rule.
    viral = set()
    for a in umap["assays"]:
        acc = a.get("uniprot")
        if acc and any(k in a["oracle_id"].lower() or k in a["target"].lower()
                       for k in ("tev", "phage", "virus", "viral", "gp44", "t4 ")):
            viral.add(acc)

    a2m_dir, out_dir = ROOT / args.a2m, ROOT / args.out
    out_dir.mkdir(parents=True, exist_ok=True)
    (ROOT / args.weights).mkdir(parents=True, exist_ok=True)

    report = {}
    for f in sorted(a2m_dir.glob("*.a2m")):
        acc = f.stem
        theta = VIRAL_THETA if acc in viral else DEFAULT_THETA
        wt = "".join(f.read_text().split("\n")[1])
        try:
            proc = MSA_processing(
                MSA_location=str(f), theta=theta, use_weights=True,
                weights_location=str(ROOT / args.weights / f"{acc}_theta{theta}.npy"),
                preprocess_MSA=True, threshold_sequence_frac_gaps=0.5,
                threshold_focus_cols_frac_gaps=1.0,
                remove_sequences_with_indeterminate_AA_in_focus_cols=True,
                weights_calc_method="eve", num_cpus=args.num_cpus,
                skip_one_hot_encodings=True)
            sites = site_blocks(proc, wt)
            ok = sum(1 for v in sites.values() if v["status"] == "ok")
            (out_dir / f"{acc}.json").write_text(json.dumps(
                {"uniprot": acc, "theta": theta, "n_sequences": proc.num_sequences,
                 "neff": round(float(proc.Neff), 4), "length": len(wt),
                 "sites": {str(k): v for k, v in sites.items()}}, ensure_ascii=False))
            report[acc] = {"ok": True, "theta": theta, "n_sequences": proc.num_sequences,
                           "neff": round(float(proc.Neff), 4),
                           "sites_ok": ok, "sites_total": len(sites)}
            print(f"  ok  {acc:10s} theta={theta}  seqs={proc.num_sequences:7d}  "
                  f"Neff={proc.Neff:10.2f}  sites {ok}/{len(sites)}", flush=True)
        except Exception as exc:                   # noqa: BLE001
            report[acc] = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
            print(f"  FAIL {acc}: {exc}", file=sys.stderr, flush=True)

    (ROOT / "metadata/new_stage2/ns2_v1/p5_msa_evidence_report.json").write_text(
        json.dumps({"n": len(report),
                    "n_ok": sum(1 for v in report.values() if v["ok"]),
                    "theta_rule": "viral 0.01 else 0.2 (same as the 217)",
                    "entropy": "log2 over the 20 standard amino acids, gaps excluded",
                    "parents": report}, ensure_ascii=False, indent=2))
    n_ok = sum(1 for v in report.values() if v["ok"])
    print(f"\nevidence built {n_ok}/{len(report)}")
    return 0 if n_ok == len(report) else 1


if __name__ == "__main__":
    raise SystemExit(main())
