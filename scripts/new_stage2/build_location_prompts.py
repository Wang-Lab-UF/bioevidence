#!/usr/bin/env python
"""Build the L (location-only) condition for the 651 main-benchmark episodes.

L answers an obvious objection to `SE - R`. The S and E blocks open each row
with the substituted position, so SE hands the model a localisation that R makes
it derive from the two sequences; `SE - R` therefore mixes the biological
payload with that localisation. L supplies the localisation and nothing else:

    L = R + the candidate/position skeleton of S and E, with no evidence fields

so the gain splits into `L - R` (localisation) and `SE - L` (payload), and the
two sum back to `SE - R`.

L is derived from the frozen prompts on disk rather than rebuilt from the
structures and alignments. That is deliberate and is the stronger provenance:
R is reused byte for byte, and the positions are read out of the very SE text
that was sent to the models, so L cannot drift from the arms it is differenced
against. No DSSP, no MSA, no GPU -- this runs on the login node in seconds.

Nothing is dropped and nothing is defaulted: an episode whose two SE blocks
disagree about a candidate's positions is a hard failure, not a repaired row.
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

from protdecision.evidence.cards_ns2 import (  # noqa: E402
    EVO_HEADER, STRUCT_HEADER, build_condition, render_location_block)
from protdecision.utils.io import atomic_write_text, write_json  # noqa: E402

FINAL_INSTRUCTION_PREFIX = "\n\nRank all "
CANDIDATE_RE = re.compile(r"^Candidate (M\d+)$")
POSITION_RE = re.compile(r"^  Position (\d+):$")
R_CANDIDATE_RE = re.compile(r"^(M\d+): [A-Z]", re.MULTILINE)


def sha(t: str) -> str:
    return hashlib.sha256(t.encode("utf-8")).hexdigest()


def rel(path: Path) -> str:
    """Project-relative where possible, absolute for a scratch path outside it."""
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def parse_evidence_block(block: str, episode: str, which: str) -> List[Tuple[str, List[int]]]:
    """Read the candidate -> position map out of one rendered evidence block.

    Returns pairs in the order the block lists them, because L must present the
    candidates in the same order S and E do.
    """
    entries = block.split("\n\n")
    if not entries or not entries[0].startswith("**"):
        raise SystemExit(f"{episode}: {which} block does not start with its header")
    out: List[Tuple[str, List[int]]] = []
    for entry in entries[1:]:
        lines = entry.split("\n")
        m = CANDIDATE_RE.match(lines[0])
        if not m:
            raise SystemExit(f"{episode}: {which} entry does not open with a "
                             f"candidate id: {lines[0]!r}")
        positions = [int(p.group(1)) for p in
                     (POSITION_RE.match(ln) for ln in lines[1:]) if p]
        if not positions:
            raise SystemExit(f"{episode}: {which} candidate {m.group(1)} has no "
                             "position row; L would then give less localisation "
                             "than SE")
        out.append((m.group(1), positions))
    return out


def slice_blocks(se_text: str, episode: str) -> Tuple[str, str]:
    i_struct = se_text.find(STRUCT_HEADER)
    i_evo = se_text.find(EVO_HEADER)
    i_final = se_text.rfind(FINAL_INSTRUCTION_PREFIX)
    if i_struct < 0 or i_evo < 0 or i_final < 0 or not (i_struct < i_evo < i_final):
        raise SystemExit(f"{episode}: SE does not carry both evidence blocks "
                         "ahead of the final instruction; the prompt set may "
                         "have been rebuilt and must be re-checked")
    return se_text[i_struct:i_evo].rstrip("\n"), se_text[i_evo:i_final].rstrip("\n")


def build_one(episode: str, r_text: str, se_text: str) -> Tuple[str, Dict[str, object]]:
    struct_block, evo_block = slice_blocks(se_text, episode)
    struct_map = parse_evidence_block(struct_block, episode, "structure")
    evo_map = parse_evidence_block(evo_block, episode, "evolution")

    # The two blocks are rendered from the same `diffs`, so they must agree. If
    # they ever do not, L has no single defensible position set and the episode
    # is a failure rather than a row to patch.
    if struct_map != evo_map:
        raise SystemExit(f"{episode}: structure and evolution blocks disagree "
                         "about the candidate/position map")

    r_ids = R_CANDIDATE_RE.findall(r_text)
    block_ids = [cid for cid, _ in struct_map]
    if r_ids != block_ids:
        raise SystemExit(f"{episode}: candidates listed in R ({len(r_ids)}) do not "
                         f"match those carrying evidence in SE ({len(block_ids)})")

    location_block = render_location_block(struct_map)
    text = build_condition(r_text, "L", location_block=location_block)

    # build_condition already self-checks reversibility; this re-checks against
    # the R actually on disk, which is what every paired score is computed on.
    inserted = "\n\n" + location_block
    if text.replace(inserted, "", 1) != r_text:
        raise SystemExit(f"{episode}: removing the location block does not "
                         "restore R byte for byte")

    row = {
        "episode": episode,
        "n_candidates": len(block_ids),
        "n_positions": sum(len(p) for _, p in struct_map),
        "R_chars": len(r_text),
        "L_chars": len(text),
        "SE_chars": len(se_text),
        "location_block_chars": len(location_block),
        "R_sha256": sha(r_text),
        "L_sha256": sha(text),
        "SE_sha256": sha(se_text),
    }
    return text, row


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prompts-dir", default="data/processed/new_stage2/ns2_v1/prompts",
                    help="frozen R/S/E/SE prompt set L is derived from")
    ap.add_argument("--out-dir", default="data/processed/new_stage2/ns2_v1/prompts_L",
                    help="where L.txt is written, one directory per episode")
    ap.add_argument("--meta-dir", default="metadata/new_stage2/ns2_v1",
                    help="where the manifest is written")
    ap.add_argument("--shard", default=None, help="i/n - build only shard i of n episodes")
    ap.add_argument("--limit-episodes", type=int, default=0, help="stop after N episodes (smoke test)")
    ap.add_argument("--force", action="store_true", help="rewrite episodes that already have L.txt")
    args = ap.parse_args()

    prompts = ROOT / args.prompts_dir
    out_dir = ROOT / args.out_dir
    episodes = sorted(p.name for p in prompts.iterdir() if (p / "SE.txt").exists())
    if not episodes:
        raise SystemExit(f"no episodes with SE.txt under {prompts}")

    tag = "all"
    if args.shard:
        i, n = (int(x) for x in args.shard.split("/"))
        episodes = episodes[i::n]
        tag = f"shard{i}of{n}"
    if args.limit_episodes:
        episodes = episodes[:args.limit_episodes]
        tag = f"{tag}_limit{args.limit_episodes}"

    rows, skipped = [], 0
    for k, episode in enumerate(episodes, 1):
        dst = out_dir / episode / "L.txt"
        r_text = (prompts / episode / "R.txt").read_text(encoding="utf-8")
        se_text = (prompts / episode / "SE.txt").read_text(encoding="utf-8")
        text, row = build_one(episode, r_text, se_text)
        if dst.exists() and not args.force:
            if dst.read_text(encoding="utf-8") != text:
                raise SystemExit(f"{episode}: L.txt on disk differs from what this "
                                 "build produces; pass --force only if you mean to "
                                 "replace a set that has already been scored")
            skipped += 1
        else:
            dst.parent.mkdir(parents=True, exist_ok=True)
            atomic_write_text(dst, text)
        rows.append(row)
        if k % 100 == 0:
            print(f"  {k}/{len(episodes)} episodes", flush=True)

    n = len(rows)
    summary = {
        "n_episodes": n,
        "n_written": n - skipped,
        "n_already_present": skipped,
        "prompts_dir": rel(prompts),
        "out_dir": rel(out_dir),
        "candidates_per_episode": sorted({r["n_candidates"] for r in rows}),
        "total_positions": sum(r["n_positions"] for r in rows),
        "chars": {
            "R_total": sum(r["R_chars"] for r in rows),
            "L_total": sum(r["L_chars"] for r in rows),
            "SE_total": sum(r["SE_chars"] for r in rows),
            "location_block_total": sum(r["location_block_chars"] for r in rows),
        },
        "episodes": rows,
    }
    summary["chars"]["L_over_R"] = round(
        summary["chars"]["L_total"] / summary["chars"]["R_total"], 4)
    summary["chars"]["L_over_SE"] = round(
        summary["chars"]["L_total"] / summary["chars"]["SE_total"], 4)

    meta = ROOT / args.meta_dir / f"location_prompts_{tag}.json"
    meta.parent.mkdir(parents=True, exist_ok=True)
    write_json(meta, summary)

    print(f"episodes: {n}  written: {n - skipped}  already present: {skipped}")
    print(f"L/R chars: {summary['chars']['L_over_R']}   "
          f"L/SE chars: {summary['chars']['L_over_SE']}")
    print(f"manifest: {rel(meta)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
