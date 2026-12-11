"""Alternative renderings of the *same* S+E evidence, for the representation pilot.

A natural question is whether BioEvidence's gain comes from the biological content
or from our particular layout, which calls for alternatives compared at matched
backbone, evidence content and inference budget. These renderings answer the
representation half: every number, every unit and every explanatory sentence is
carried over verbatim from the frozen SE prompt; only the encoding changes.

Two variants, chosen because each gives up something the shipped layout keeps:

  table  one markdown table, every field label written once in the header
         instead of once per position (44,593 times). Pure re-encoding.
  card   one merged card per candidate, placed directly after that candidate's
         own sequence. The shipped layout *cannot* do this: `build_all_prompts`
         asserts that SE embeds the S-arm and E-arm blocks byte for byte, so
         structure and evolution must stay in two separate blocks or `SE - S`
         and `SE - E` stop being interpretable. Merging buys locality at the
         cost of field-level ablation, which is a real design choice rather
         than a rearrangement of ours.

Column labels in the table are the shipped field labels in full, not
abbreviations: a legend would make the model decode "RSA", and that is a change
in content, not in representation.

`fingerprint` is what makes the comparison defensible -- it reduces a rendering
to the multiset of facts it carries, so a variant can be asserted to carry
exactly SE's facts before it is ever sent to a model.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Dict, List, Sequence, Tuple

__all__ = ["PositionEvidence", "CandidateEvidence", "parse_se_blocks",
           "render_table_block", "render_merged_cards", "fingerprint",
           "TABLE_HEADER", "CARD_NOTE", "STRUCT_LABELS", "EVO_LABELS"]

STRUCT_HEADER = "**Per-candidate wild-type structural context**"
EVO_HEADER = "**Per-candidate evolutionary context**"
FINAL_INSTRUCTION_PREFIX = "\n\nRank all "

STRUCT_LABELS = ("Secondary structure", "Relative solvent accessibility", "pLDDT",
                 "Observed non-local CA neighbors within 8 A", "Matching neighbors",
                 "Structure evidence unavailable")
EVO_LABELS = ("MSA depth", "Site coverage", "Wild-type frequency",
              "Mutant frequency", "Site entropy (bits)")

TABLE_HEADER = ("**Per-candidate wild-type structural and evolutionary context** "
                "(computed from the wild-type structure and from weighted amino-acid "
                "frequencies in the ProteinGym alignment; no experimental fitness "
                "labels used):")
CARD_NOTE = ("(Each candidate below is followed by its wild-type structural and "
             "evolutionary context for every substituted position, computed from the "
             "wild-type structure and from weighted amino-acid frequencies in the "
             "ProteinGym alignment; no experimental fitness labels used.)")

_CANDIDATE_RE = re.compile(r"^Candidate (M\d+)$")
_POSITION_RE = re.compile(r"^  Position (\d+):$")
_FIELD_RE = re.compile(r"^    ([^:]+): (.*)$")


class RepresentationError(RuntimeError):
    """Raised instead of emitting a variant that does not carry SE's facts."""


@dataclass
class PositionEvidence:
    position: int
    struct: List[Tuple[str, str]] = field(default_factory=list)
    evo: List[Tuple[str, str]] = field(default_factory=list)
    # Lines that are prose rather than `label: value` -- currently only the
    # pLDDT<70 withholding sentence. Kept verbatim and never summarised: it is
    # what tells the model a field is missing on purpose.
    notes: List[str] = field(default_factory=list)


@dataclass
class CandidateEvidence:
    candidate_id: str
    positions: List[PositionEvidence] = field(default_factory=list)


def _parse_block(block: str, which: str) -> Dict[str, List[Tuple[int, List[Tuple[str, str]], List[str]]]]:
    out: Dict[str, List[Tuple[int, List[Tuple[str, str]], List[str]]]] = {}
    for entry in block.split("\n\n")[1:]:
        lines = entry.split("\n")
        m = _CANDIDATE_RE.match(lines[0])
        if not m:
            raise RepresentationError(f"{which} entry does not open with a candidate id: {lines[0]!r}")
        rows: List[Tuple[int, List[Tuple[str, str]], List[str]]] = []
        for ln in lines[1:]:
            mp = _POSITION_RE.match(ln)
            if mp:
                rows.append((int(mp.group(1)), [], []))
                continue
            if not rows:
                raise RepresentationError(f"{which} field line precedes any position: {ln!r}")
            mf = _FIELD_RE.match(ln)
            if mf:
                rows[-1][1].append((mf.group(1), mf.group(2)))
            elif ln.strip():
                rows[-1][2].append(ln.strip())
        out[m.group(1)] = rows
    return out


def parse_se_blocks(se_text: str) -> List[CandidateEvidence]:
    """Read the shipped SE prompt back into the facts it renders.

    Order is taken from the structure block, which is the order the candidates
    are listed in, so every variant presents them in the same order.
    """
    i_s, i_e = se_text.find(STRUCT_HEADER), se_text.find(EVO_HEADER)
    i_f = se_text.rfind(FINAL_INSTRUCTION_PREFIX)
    if not (0 <= i_s < i_e < i_f):
        raise RepresentationError("SE does not carry both evidence blocks ahead of "
                                  "the final instruction")
    s_by_cand = _parse_block(se_text[i_s:i_e].rstrip("\n"), "structure")
    e_by_cand = _parse_block(se_text[i_e:i_f].rstrip("\n"), "evolution")
    if list(s_by_cand) != list(e_by_cand):
        raise RepresentationError("structure and evolution blocks list different candidates")

    out: List[CandidateEvidence] = []
    for cid, s_rows in s_by_cand.items():
        e_rows = e_by_cand[cid]
        if [p for p, _, _ in s_rows] != [p for p, _, _ in e_rows]:
            raise RepresentationError(f"{cid}: the two blocks disagree about positions")
        cand = CandidateEvidence(cid)
        for (pos, s_fields, s_notes), (_, e_fields, e_notes) in zip(s_rows, e_rows):
            if e_notes:
                raise RepresentationError(f"{cid} position {pos}: unexpected prose in "
                                          "the evolution block")
            cand.positions.append(PositionEvidence(pos, s_fields, e_fields, s_notes))
        out.append(cand)
    return out


def fingerprint(cands: Sequence[CandidateEvidence]) -> List[Tuple]:
    """The facts a rendering carries, independent of how it lays them out."""
    rows: List[Tuple] = []
    for c in cands:
        for p in c.positions:
            for label, value in p.struct:
                rows.append((c.candidate_id, p.position, "S", label, value))
            for label, value in p.evo:
                rows.append((c.candidate_id, p.position, "E", label, value))
            for note in p.notes:
                rows.append((c.candidate_id, p.position, "S", "<note>", note))
    return sorted(rows)


def render_table_block(cands: Sequence[CandidateEvidence]) -> str:
    """One row per (candidate, position); labels appear once, in the header."""
    columns = ["Candidate", "Position", *STRUCT_LABELS[:5], *EVO_LABELS, "Notes"]
    lines = [TABLE_HEADER, "",
             "| " + " | ".join(columns) + " |",
             "|" + "|".join(["---"] * len(columns)) + "|"]
    for c in cands:
        for p in c.positions:
            cells = {label: value for label, value in p.struct}
            cells.update({label: value for label, value in p.evo})
            row = [c.candidate_id, str(p.position)]
            row += [cells.get(col, "") for col in columns[2:-1]]
            # "Structure evidence unavailable" fires on 450 of 44,593 positions.
            # A column of its own would be empty on every other row, so it joins
            # the withholding sentence in Notes -- both say why a field is absent,
            # and the label travels with the value so nothing is lost.
            notes = list(p.notes)
            if STRUCT_LABELS[5] in cells:
                notes.insert(0, f"{STRUCT_LABELS[5]}: {cells[STRUCT_LABELS[5]]}")
            row.append(" ".join(notes))
            # A stray pipe would silently split a cell and move a value into the
            # wrong column, so it is a failure rather than something to escape.
            for cell in row:
                if "|" in cell:
                    raise RepresentationError(
                        f"{c.candidate_id} position {p.position}: a value contains "
                        "'|' and cannot be written into a pipe table")
            lines.append("| " + " | ".join(row) + " |")
    return "\n".join(lines)


def render_merged_cards(cands: Sequence[CandidateEvidence]) -> Dict[str, str]:
    """Per candidate, one card holding both modalities, indented under the id.

    Structure fields keep their shipped order and come first, then the
    withholding note if there is one, then the evolution fields -- the same
    order a reader of the two blocks would meet them in.
    """
    out: Dict[str, str] = {}
    for c in cands:
        lines: List[str] = []
        for p in c.positions:
            lines.append(f"  Position {p.position}:")
            lines += [f"    {label}: {value}" for label, value in p.struct]
            lines += [f"    {note}" for note in p.notes]
            lines += [f"    {label}: {value}" for label, value in p.evo]
        out[c.candidate_id] = "\n".join(lines)
    return out
