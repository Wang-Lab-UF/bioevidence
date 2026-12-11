"""New Stage 2 condition assembly: R / S / E / SE under strict variable control.

Differs deliberately from New Stage 1's `cards.py`. There, arms B and C carried
the mutation shorthand and WT/mutant sequence windows, so `C - B` isolated
structure *given* an explicit mutation annotation. Here (user decision,
2026-09-14) the conditions must differ by **exactly one thing each**:

    R  = the official PG-LLM prompt, byte-identical
    S  = R + structure block
    E  = R + evolution block
    SE = R + the same structure block + the same evolution block

So no mutation shorthand and no sequence windows appear anywhere. Evidence rows
attach to a candidate only through its official identifier (M01..M50); the model
still has to diff the sequences itself, exactly as in R.

Multi-substitution candidates (measured: 69/217 assays, 18.4 % of candidates in
one draw, up to 44 sites) carry one labelled row per site. The position number
is the only locator, and it is information the model can already derive from R
by comparing the two sequences — unlike the wild-type/mutant residue identities
and windows, which would be a genuine addition.

`SE`'s two blocks are the *same strings* used for `S` and `E`, asserted byte for
byte, because `SE - S` and `SE - E` are only interpretable if they are.
"""

from __future__ import annotations

from typing import Dict, List, Optional

from .cards import PromptAssemblyError, render_evolution_lines
from .variant_diff import VariantDiff
from .structure import StructureEvidence, render_structure_lines

__all__ = ["CONDITIONS", "render_structure_block", "render_evolution_block",
           "build_condition", "strip_block"]

CONDITIONS = ("R", "S", "E", "SE")

_FINAL_INSTRUCTION_PREFIX = "\n\nRank all "

_STRUCT_HEADER = ("**Per-candidate wild-type structural context** (computed from the "
                  "wild-type structure; no experimental fitness labels used):")
_EVO_HEADER = ("**Per-candidate evolutionary context** (weighted amino-acid frequencies "
               "from the ProteinGym alignment; no experimental fitness labels used):")


def _positions(diff: VariantDiff) -> List[int]:
    return [m.position for m in diff.mutations]


def render_structure_block(diffs: List[VariantDiff],
                           structures: Dict[str, Dict[int, StructureEvidence]]) -> str:
    """One labelled row per substituted site, keyed by candidate id only."""
    out = [_STRUCT_HEADER]
    for d in diffs:
        lines = [f"Candidate {d.candidate_id}"]
        by_pos = structures.get(d.candidate_id) or {}
        for pos in _positions(d):
            lines.append(f"  Position {pos}:")
            ev = by_pos.get(pos)
            if ev is None:
                lines.append("    Structure evidence unavailable: no structural "
                             "feature computed for this position")
            else:
                lines.extend("  " + ln for ln in render_structure_lines(ev))
        out.append("\n".join(lines))
    return "\n\n".join(out)


def render_evolution_block(diffs: List[VariantDiff],
                           evolution: Dict[str, Dict[int, dict]]) -> str:
    """Same shape as the structure block, so the two are directly comparable."""
    out = [_EVO_HEADER]
    for d in diffs:
        lines = [f"Candidate {d.candidate_id}"]
        by_pos = evolution.get(d.candidate_id) or {}
        for pos in _positions(d):
            lines.append(f"  Position {pos}:")
            blk = by_pos.get(pos)
            if blk is None:
                lines.append("    Evolutionary evidence unavailable: no MSA column "
                             "mapped to this position")
            else:
                lines.extend("  " + ln for ln in render_evolution_lines(blk))
        out.append("\n".join(lines))
    return "\n\n".join(out)


def build_condition(official: str, condition: str, *, structure_block: Optional[str] = None,
                    evolution_block: Optional[str] = None) -> str:
    """Insert the required block(s) before the official final instruction.

    Self-checks that removing what was inserted restores `official` exactly; that
    reversibility is what makes `S - R`, `E - R` and `SE - R` attributable to the
    evidence rather than to formatting.
    """
    if condition not in CONDITIONS:
        raise ValueError(f"unknown condition {condition!r}")
    if condition == "R":
        return official

    parts = []
    if condition in ("S", "SE"):
        if structure_block is None:
            raise ValueError(f"{condition} needs a structure block")
        parts.append(structure_block)
    if condition in ("E", "SE"):
        if evolution_block is None:
            raise ValueError(f"{condition} needs an evolution block")
        parts.append(evolution_block)

    idx = official.rfind(_FINAL_INSTRUCTION_PREFIX)
    if idx < 0:
        raise PromptAssemblyError(
            f"official prompt has no final-instruction marker "
            f"{_FINAL_INSTRUCTION_PREFIX!r}; the upstream renderer may have changed "
            "and must be re-checked before anything is inserted")
    inserted = "\n\n" + "\n\n".join(parts)
    out = official[:idx] + inserted + official[idx:]
    if strip_block(out, inserted) != official:
        raise PromptAssemblyError("inserted block is not reversibly removable")
    return out


def strip_block(text: str, inserted: str) -> str:
    i = text.find(inserted)
    if i < 0:
        raise PromptAssemblyError("inserted block not found")
    return text[:i] + text[i + len(inserted):]
