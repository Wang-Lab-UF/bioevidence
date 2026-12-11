"""Evolution evidence from the official ProteinGym MSAs (New Stage 2 §4.3).

This reproduces ProteinGym's own `MSAProcessing` pipeline exactly, because the
official sequence weights are only meaningful against the sequence set that
pipeline produces. Getting the filtering order wrong silently misaligns every
weight — `len(weights)` equals the count *after* filtering, not `MSA_num_seqs`
(measured: only 4/217 assays have those equal).

Pipeline, in order (`proteingym/utils/msa_utils.py`):

  1. parse a2m into an ordered map header -> sequence (duplicate headers
     concatenate, as the official `defaultdict(str) +=` does);
  2. `.` -> `-`, upper-case everything — **the a2m's own casing is discarded
     here**, so it must not be read as focus-column information;
  3. drop columns where the focus sequence is a gap;
  4. drop sequences whose gap fraction exceeds 0.5;
  5. re-lower-case columns whose gap fraction exceeds
     `threshold_focus_cols_frac_gaps`; at the official substitutions setting of
     **1.0** the condition is always true, so nothing is lowered and every
     remaining column is a focus column;
  6. drop sequences carrying a character outside `ACDEFGHIKLMNPQRSTVWY` that is
     not a gap;
  7. the official weight vector aligns with what survives, in order.

Because step 3 removes exactly the WT-gap columns and step 5 removes none, focus
column `j` corresponds to target position `MSA_start + j`.

Frequency convention is fixed by the user's decision 6: weighted frequencies over
the 20 standard amino acids only, gaps and non-standard characters excluded from
the denominator, `site_coverage` reported separately, entropy in log2, continuous
values rounded to 4 decimals.
"""

from __future__ import annotations

import io
import math
import zipfile
from dataclasses import dataclass
from typing import Dict, Iterator, List, Optional, Tuple

import numpy as np

__all__ = ["ALPHABET", "SiteEvidence", "MSAEvidence", "load_msa_evidence",
           "evidence_for_mutation",
           "THRESHOLD_SEQUENCE_FRAC_GAPS", "THRESHOLD_FOCUS_COLS_FRAC_GAPS"]

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
GAP = "-"
THRESHOLD_SEQUENCE_FRAC_GAPS = 0.5
#: Official substitutions setting, from `scripts/scoring_DMS_zero_shot/
#: training_EVE_models.sh:22` (`--threshold_focus_cols_frac_gaps 1`). NOT the
#: class docstring's 0.3.
THRESHOLD_FOCUS_COLS_FRAC_GAPS = 1.0
ROUND = 4


@dataclass
class SiteEvidence:
    position: int                  # 1-based, in target_seq coordinates
    status: str                    # ok | outside_msa_range | wt_mismatch
    wt: Optional[str] = None
    site_coverage: Optional[float] = None
    site_entropy: Optional[float] = None
    wt_frequency: Optional[float] = None
    frequencies: Optional[Dict[str, float]] = None


@dataclass
class MSAEvidence:
    msa_filename: str
    msa_start: int
    msa_end: int
    n_sequences_raw: int
    n_sequences_after_filtering: int
    msa_depth: int
    effective_depth: float
    weights_aligned: bool
    focus_len: int
    sites: Dict[int, SiteEvidence]

    def for_variant(self, position: int, wt: str, mt: str) -> dict:
        """The evidence block for one substitution. Never returns None silently."""
        s = self.sites.get(position)
        if s is None:
            return {"position": position, "status": "outside_msa_range",
                    "msa_range": [self.msa_start, self.msa_end]}
        out = {"position": position, "status": s.status,
               "msa_depth": self.msa_depth,
               "effective_depth": round(self.effective_depth, ROUND),
               "site_coverage": s.site_coverage,
               "site_entropy": s.site_entropy,
               "wt_frequency": s.wt_frequency}
        if s.status == "ok":
            if s.wt != wt:
                out["status"] = "wt_mismatch"
                out["msa_wt"] = s.wt
            out["mutant_frequency"] = round(float((s.frequencies or {}).get(mt, 0.0)), ROUND)
        return out


def _parse_a2m(handle) -> Tuple[str, Dict[str, str]]:
    """Ordered header -> sequence. Duplicate headers concatenate, as upstream does."""
    seqs: Dict[str, str] = {}
    focus_name = ""
    name = ""
    for i, raw in enumerate(handle):
        line = raw.rstrip("\n").rstrip()
        if line.startswith(">"):
            name = line
            if i == 0:
                focus_name = name
            seqs.setdefault(name, "")
        elif name:
            seqs[name] = seqs[name] + line
    return focus_name, seqs


def load_msa_evidence(msa_zip: str, member: str, weights: np.ndarray,
                      target_seq: str, msa_start: int, msa_end: int,
                      sites: Optional[List[int]] = None) -> MSAEvidence:
    """Build per-site evolution evidence for one assay.

    `weights` must be the official vector for this MSA. Whether it lines up is
    reported as `weights_aligned` rather than assumed; a misaligned vector makes
    every frequency wrong without raising, so the caller must check it.
    """
    zf = zipfile.ZipFile(msa_zip)
    with zf.open(member) as fh:
        focus_name, seqs = _parse_a2m(io.TextIOWrapper(fh, encoding="utf-8", errors="replace"))
    n_raw = len(seqs)

    names = list(seqs.keys())
    # step 2: '.' -> '-', upper-case everything
    arr = np.array([list(seqs[n].replace(".", GAP).upper()) for n in names], dtype="U1")
    focus_row = names.index(focus_name)

    # step 3: drop columns where the focus sequence is a gap
    keep_cols = arr[focus_row] != GAP
    arr = arr[:, keep_cols]

    # step 4: drop sequences with gap fraction above the threshold
    gaps = arr == GAP
    keep_seqs = gaps.mean(axis=1) <= THRESHOLD_SEQUENCE_FRAC_GAPS
    # step 5: at threshold 1.0 every column stays a focus column
    col_gap_frac = gaps[keep_seqs].mean(axis=0)
    focus_mask = col_gap_frac <= THRESHOLD_FOCUS_COLS_FRAC_GAPS
    arr = arr[keep_seqs][:, focus_mask]
    names = [n for n, k in zip(names, keep_seqs) if k]

    # step 6: drop sequences with a character outside the alphabet that is not a gap
    allowed = set(ALPHABET) | {GAP}
    ok = np.array([set(row).issubset(allowed) for row in arr])
    arr = arr[ok]
    names = [n for n, k in zip(names, ok) if k]
    n_after = len(names)

    aligned = bool(weights is not None and len(weights) == n_after)
    w = weights if aligned else np.ones(n_after)

    focus_seq = "".join(arr[names.index(focus_name)]) if focus_name in names else ""
    # focus column j <-> target position msa_start + j (step 3 removed WT gaps,
    # step 5 removed nothing)
    want = set(sites) if sites is not None else None
    out: Dict[int, SiteEvidence] = {}
    total_w = float(w.sum())
    idx = {a: i for i, a in enumerate(ALPHABET)}
    for j in range(arr.shape[1]):
        pos = msa_start + j
        if want is not None and pos not in want:
            continue
        col = arr[:, j]
        counts = np.zeros(len(ALPHABET))
        for a, i in idx.items():
            counts[i] = w[col == a].sum()
        denom = counts.sum()
        cov = denom / total_w if total_w else 0.0
        if denom <= 0:
            out[pos] = SiteEvidence(pos, "no_standard_residue", wt=focus_seq[j] if focus_seq else None,
                                    site_coverage=round(float(cov), ROUND))
            continue
        f = counts / denom
        # `+ 0.0` normalises the -0.0 that negating a zero sum produces,
        # so a fully conserved site reports 0.0 rather than -0.0
        ent = float(-(f[f > 0] * np.log2(f[f > 0])).sum()) + 0.0
        wt_aa = focus_seq[j] if focus_seq else None
        out[pos] = SiteEvidence(
            position=pos, status="ok", wt=wt_aa,
            site_coverage=round(float(cov), ROUND),
            site_entropy=round(ent, ROUND),
            wt_frequency=round(float(f[idx[wt_aa]]), ROUND) if wt_aa in idx else None,
            frequencies={a: float(f[i]) for a, i in idx.items()},
        )
    return MSAEvidence(msa_filename=member.split("/")[-1], msa_start=msa_start,
                       msa_end=msa_end, n_sequences_raw=n_raw,
                       n_sequences_after_filtering=n_after, msa_depth=n_raw,
                       effective_depth=total_w, weights_aligned=aligned,
                       focus_len=arr.shape[1], sites=out)


def evidence_for_mutation(ev: "MSAEvidence", mutation: str) -> List[dict]:
    """One evidence block **per substituted site** (decision 9).

    A multi-site mutant such as `A16C:D40E` gets a list of two blocks, never a
    single averaged one — averaging conservation across sites would invent a
    quantity that describes no position, and would hide the case where one site
    is strictly conserved and the other is free.
    """
    from ..schema import parse_mutation

    return [ev.for_variant(p["position"], p["wt"], p["mt"]) for p in parse_mutation(mutation)]
