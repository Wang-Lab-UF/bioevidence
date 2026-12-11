#!/usr/bin/env python
"""Build P2 SH prompts from the frozen R/S/E prompts without reading labels.

Candidate ids and true Position headers stay fixed.  Within each episode,
candidates are grouped by number of substituted sites; structure/evolution
payloads are deterministically deranged within each group.  A singleton group
is intentionally left unchanged and explicitly recorded in the manifest.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from protdecision.evidence.cards_ns2 import build_condition  # noqa: E402
from protdecision.utils.io import atomic_write_text, write_json  # noqa: E402

STRUCT_HEADER = "**Per-candidate wild-type structural context**"
EVO_HEADER = "**Per-candidate evolutionary context**"
FINAL = "\n\nRank all "
CARD_RE = re.compile(r"(?:^|\n\n)Candidate (M\d{2})\n(.*?)(?=\n\nCandidate M\d{2}\n|\Z)", re.S)
SITE_RE = re.compile(r"  Position (\d+):\n(.*?)(?=\n  Position \d+:\n|\Z)", re.S)


def sha(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def extract_block(prompt: str, header_prefix: str) -> str:
    start = prompt.index(header_prefix)
    # A combined SE/SH prompt has evolution immediately after structure; stop
    # the structure slice there rather than swallowing both evidence blocks.
    evo_start = prompt.find("\n\n" + EVO_HEADER, start + len(header_prefix))
    end = evo_start if header_prefix == STRUCT_HEADER and evo_start >= 0 else prompt.rfind(FINAL)
    if end <= start:
        raise ValueError(f"cannot isolate block {header_prefix!r}")
    return prompt[start:end]


def parse_block(block: str) -> tuple[str, dict[str, list[tuple[int, str]]]]:
    header, sep, rest = block.partition("\n\n")
    if not sep:
        raise ValueError("evidence block has no candidate cards")
    cards: dict[str, list[tuple[int, str]]] = {}
    for m in CARD_RE.finditer(rest):
        cid = m.group(1)
        sites = [(int(s.group(1)), s.group(2).rstrip()) for s in SITE_RE.finditer(m.group(2))]
        if not sites:
            raise ValueError(f"{cid}: no Position payloads")
        cards[cid] = sites
    if len(cards) != 50:
        raise ValueError(f"expected 50 cards, parsed {len(cards)}")
    return header, cards


def donor_map(episode: str, cards: dict[str, list[tuple[int, str]]], seed: int):
    groups: dict[int, list[str]] = defaultdict(list)
    for cid, sites in cards.items():
        groups[len(sites)].append(cid)
    mapping: dict[str, str] = {}
    singleton: list[str] = []
    group_sizes = {}
    for nsites, ids in sorted(groups.items()):
        ordered = sorted(ids, key=lambda cid: sha(f"{seed}|{episode}|{nsites}|{cid}"))
        group_sizes[str(nsites)] = len(ordered)
        if len(ordered) == 1:
            mapping[ordered[0]] = ordered[0]
            singleton.extend(ordered)
            continue
        offset = 1 + int(sha(f"{seed}|{episode}|{nsites}|offset")[:8], 16) % (len(ordered) - 1)
        for i, target in enumerate(ordered):
            mapping[target] = ordered[(i + offset) % len(ordered)]
    return mapping, singleton, group_sizes


def shuffled_block(header: str, target_cards: dict[str, list[tuple[int, str]]],
                   donor_cards: dict[str, list[tuple[int, str]]], mapping: dict[str, str]) -> str:
    out = [header]
    for cid in sorted(target_cards):
        target = target_cards[cid]
        donor = donor_cards[mapping[cid]]
        if len(target) != len(donor):
            raise AssertionError(f"site-count mismatch: {cid} <- {mapping[cid]}")
        lines = [f"Candidate {cid}"]
        for (target_pos, _), (_, donor_payload) in zip(target, donor):
            lines.append(f"  Position {target_pos}:")
            lines.append(donor_payload)
        out.append("\n".join(lines))
    return "\n\n".join(out)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prompts", default="data/processed/new_stage2/ns2_v1/prompts")
    ap.add_argument("--manifest", default="metadata/new_stage2/ns2_v1/shuffle_manifest.json")
    ap.add_argument("--seed", type=int, default=20260915)
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()

    root = ROOT / args.prompts
    episodes = []
    singleton_total = 0
    for epdir in sorted(p for p in root.iterdir() if p.is_dir()):
        r = (epdir / "R.txt").read_text()
        s = (epdir / "S.txt").read_text()
        e = (epdir / "E.txt").read_text()
        sh_path = epdir / "SH.txt"
        if sh_path.exists() and not args.overwrite:
            raise FileExistsError(f"refusing to overwrite {sh_path}; pass --overwrite")

        shdr, scards = parse_block(extract_block(s, STRUCT_HEADER))
        ehdr, ecards = parse_block(extract_block(e, EVO_HEADER))
        if {k: len(v) for k, v in scards.items()} != {k: len(v) for k, v in ecards.items()}:
            raise AssertionError(f"{epdir.name}: S/E card shapes differ")
        mapping, singleton, sizes = donor_map(epdir.name, scards, args.seed)
        sb = shuffled_block(shdr, scards, scards, mapping)
        eb = shuffled_block(ehdr, ecards, ecards, mapping)
        sh_prompt = build_condition(r, "SE", structure_block=sb, evolution_block=eb)
        atomic_write_text(sh_path, sh_prompt)
        singleton_total += len(singleton)
        episodes.append({
            "episode": epdir.name,
            "mapping": mapping,
            "singleton_unshuffled": singleton,
            "group_sizes_by_site_count": sizes,
            "R_sha256": sha(r),
            "SH_sha256": sha(sh_prompt),
        })

    manifest = {
        "protocol": "ns2-p2-position-preserving-payload-derangement-v1",
        "seed": args.seed,
        "scope": "within episode and exact mutation-site-count group",
        "singleton_rule": "leave unchanged and report",
        "n_episodes": len(episodes),
        "n_singleton_unshuffled_candidates": singleton_total,
        "episodes": episodes,
    }
    manifest["manifest_content_sha256"] = sha(json.dumps(manifest, sort_keys=True))
    write_json(ROOT / args.manifest, manifest)
    print(json.dumps({k: v for k, v in manifest.items() if k != "episodes"}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
