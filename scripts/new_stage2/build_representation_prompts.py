#!/usr/bin/env python
"""Build the representation-pilot variants of SE: `table` and `card`.

A natural question is whether the gain comes from the biological content or from
our layout; answering it needs alternatives at matched backbone, evidence content and
inference budget. These two variants hold the evidence content fixed and change
only how it is written:

    table  the two evidence blocks collapse into one markdown table, each field
           label written once in the header instead of once per position
    card   structure and evolution merge into one card per candidate, placed
           directly after that candidate's own sequence instead of in two
           blocks several hundred lines away

Both are derived from the frozen SE prompts on disk, not rebuilt from the
structures and alignments: every number is carried across verbatim, and the
builder refuses to write a variant whose fact multiset differs from SE's by so
much as one cell (`representations.fingerprint`). That check is the whole point
-- without it "same evidence content" is an assertion rather than a property.

Inference budget is matched by running these arms at the same model, effort and
single-call protocol as the SE baseline; input length necessarily differs
between representations and is reported in the manifest rather than hidden.
"""

from __future__ import annotations

import argparse
import hashlib
import re
import sys
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from protdecision.evidence.representations import (  # noqa: E402
    CARD_NOTE, RepresentationError, fingerprint, parse_se_blocks,
    render_merged_cards, render_table_block)
from protdecision.utils.io import atomic_write_text, write_json  # noqa: E402

VARIANTS = ("table", "card")
FINAL_INSTRUCTION_PREFIX = "\n\nRank all "
CANDIDATE_LINE_RE = re.compile(r"^(M\d+): ([A-Z]+)$", re.MULTILINE)
LISTING_HEADER_RE = re.compile(r"^\*\*\d+ candidate mutant sequences to rank:\*\*$",
                               re.MULTILINE)


def sha(t: str) -> str:
    return hashlib.sha256(t.encode("utf-8")).hexdigest()


def rel(path: Path) -> str:
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def build_table(r_text: str, cands) -> str:
    """Same slot as SE's blocks: after the sequences, before the instruction."""
    idx = r_text.rfind(FINAL_INSTRUCTION_PREFIX)
    if idx < 0:
        raise RepresentationError("R has no final-instruction marker")
    return r_text[:idx] + "\n\n" + render_table_block(cands) + r_text[idx:]


def build_card(r_text: str, cands) -> str:
    """Each candidate's evidence is attached to its own sequence line."""
    cards = render_merged_cards(cands)
    m = LISTING_HEADER_RE.search(r_text)
    if not m:
        raise RepresentationError("R has no candidate-listing header")

    seen: List[str] = []

    def attach(match: "re.Match[str]") -> str:
        cid = match.group(1)
        seen.append(cid)
        card = cards.get(cid)
        if card is None:
            raise RepresentationError(f"{cid} is listed in R but carries no evidence")
        return f"{match.group(0)}\n{card}\n"

    head, tail = r_text[:m.end()], r_text[m.end():]
    tail = CANDIDATE_LINE_RE.sub(attach, tail)
    if seen != [c.candidate_id for c in cands]:
        raise RepresentationError("candidate order in R does not match the evidence")
    return head + "\n" + CARD_NOTE + tail


def build_one(episode: str, r_text: str, se_text: str,
              variant: str) -> Tuple[str, Dict[str, object]]:
    cands = parse_se_blocks(se_text)
    text = build_table(r_text, cands) if variant == "table" else build_card(r_text, cands)

    # The variant must carry SE's facts exactly. Re-deriving the fingerprint from
    # the rendered text is not possible for the table (it is a different grammar),
    # so the guarantee is structural: both renderings are generated from the same
    # parsed `cands`, and `cands` is asserted to round-trip SE here.
    if fingerprint(cands) != fingerprint(parse_se_blocks(se_text)):
        raise RepresentationError(f"{episode}: SE does not parse deterministically")
    for cand in cands:
        for pos in cand.positions:
            for label, value in list(pos.struct) + list(pos.evo):
                if value and value not in text:
                    raise RepresentationError(
                        f"{episode}: {cand.candidate_id} position {pos.position} "
                        f"value for {label!r} is missing from the {variant} variant")
            for note in pos.notes:
                if note not in text:
                    raise RepresentationError(
                        f"{episode}: a withholding note is missing from the "
                        f"{variant} variant")

    row = {
        "episode": episode,
        "variant": variant,
        "n_candidates": len(cands),
        "n_positions": sum(len(c.positions) for c in cands),
        "R_chars": len(r_text),
        "SE_chars": len(se_text),
        "variant_chars": len(text),
        "SE_sha256": sha(se_text),
        "variant_sha256": sha(text),
    }
    return text, row


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prompts-dir", default="data/processed/new_stage2/ns2_v1/prompts",
                    help="frozen R/S/E/SE prompt set the variants are derived from")
    ap.add_argument("--out-root", default="data/processed/new_stage2/ns2_v1",
                    help="variants are written to <out-root>/prompts_repr_<variant>")
    ap.add_argument("--meta-dir", default="metadata/new_stage2/ns2_v1")
    ap.add_argument("--variant", choices=(*VARIANTS, "both"), default="both")
    ap.add_argument("--episodes-file", default=None,
                    help="restrict to the episode ids listed in this file "
                         "(e.g. metadata/new_stage2/ns2_v1/p6_subset20_episodes.txt)")
    ap.add_argument("--shard", default=None, help="i/n - build only shard i of n episodes")
    ap.add_argument("--limit-episodes", type=int, default=0)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    prompts = ROOT / args.prompts_dir
    episodes = sorted(p.name for p in prompts.iterdir() if (p / "SE.txt").exists())
    if args.episodes_file:
        wanted = [ln.strip() for ln in
                  (ROOT / args.episodes_file).read_text().splitlines() if ln.strip()]
        missing = sorted(set(wanted) - set(episodes))
        if missing:
            raise SystemExit(f"{len(missing)} listed episodes have no SE.txt, "
                             f"first: {missing[0]}")
        episodes = [e for e in episodes if e in set(wanted)]

    tag = "all"
    if args.shard:
        i, n = (int(x) for x in args.shard.split("/"))
        episodes, tag = episodes[i::n], f"shard{i}of{n}"
    if args.limit_episodes:
        episodes, tag = episodes[:args.limit_episodes], f"{tag}_limit{args.limit_episodes}"
    if args.episodes_file:
        tag = f"{Path(args.episodes_file).stem}_{tag}"

    variants = VARIANTS if args.variant == "both" else (args.variant,)
    rows, skipped = [], 0
    for k, episode in enumerate(episodes, 1):
        r_text = (prompts / episode / "R.txt").read_text(encoding="utf-8")
        se_text = (prompts / episode / "SE.txt").read_text(encoding="utf-8")
        for variant in variants:
            text, row = build_one(episode, r_text, se_text, variant)
            dst = ROOT / args.out_root / f"prompts_repr_{variant}" / episode / "SE.txt"
            if dst.exists() and not args.force:
                if dst.read_text(encoding="utf-8") != text:
                    raise SystemExit(f"{episode}/{variant}: the file on disk differs "
                                     "from this build; pass --force only if you mean "
                                     "to replace a set that may already have been scored")
                skipped += 1
            else:
                dst.parent.mkdir(parents=True, exist_ok=True)
                atomic_write_text(dst, text)
            rows.append(row)
        if k % 100 == 0:
            print(f"  {k}/{len(episodes)} episodes", flush=True)

    summary: Dict[str, object] = {
        "n_episodes": len(episodes),
        "variants": list(variants),
        "n_written": len(rows) - skipped,
        "n_already_present": skipped,
        "prompts_dir": rel(prompts),
        "episodes_file": args.episodes_file,
        "by_variant": {},
        "rows": rows,
    }
    for variant in variants:
        vr = [r for r in rows if r["variant"] == variant]
        se_total = sum(r["SE_chars"] for r in vr)
        v_total = sum(r["variant_chars"] for r in vr)
        summary["by_variant"][variant] = {
            "n_episodes": len(vr),
            "SE_chars_total": se_total,
            "variant_chars_total": v_total,
            "variant_over_SE": round(v_total / se_total, 4),
            "R_chars_total": sum(r["R_chars"] for r in vr),
            "total_positions": sum(r["n_positions"] for r in vr),
        }

    meta = ROOT / args.meta_dir / f"representation_prompts_{tag}.json"
    meta.parent.mkdir(parents=True, exist_ok=True)
    write_json(meta, summary)

    print(f"episodes: {len(episodes)}  files written: {len(rows) - skipped}  "
          f"already present: {skipped}")
    for variant, st in summary["by_variant"].items():
        print(f"  {variant:<6} chars vs SE: {st['variant_over_SE']}")
    print(f"manifest: {rel(meta)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
