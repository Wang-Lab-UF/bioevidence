#!/usr/bin/env python
"""Build the dose-gradient prompts for experiment 1.2 (N1 / N2 / N3).

Within one episode, a fraction of the 50 candidates keeps its structural AND
evolutionary evidence; the rest are reduced to the R condition's information.
Scoring then reads three numbers per episode -- all 50, the evidenced subset,
and the non-evidenced subset -- so the run answers whether evidence spills over
onto candidates that did not receive any, not just whether partial evidence
gives partial gain.

Three decisions are baked in, each for a reason:

* **Nested subsets.** The 12 candidates at 25% are a subset of the 25 at 50%,
  which are a subset of the 37 at 75%. Drawing each dose independently would
  put sampling noise between the doses, so part of any monotone trend would be
  luck rather than dose.
* **Selection is random, seeded from the episode id.** Picking "important"
  sites would confound dose with selection: a gain could come from choosing
  well rather than from giving more. The seed makes it reproducible and
  independent across the three draws of an assay.
* **Missing evidence is stated, not silently omitted.** A blank would let the
  model read absence as a hint ("these must be the unimportant ones"). The
  placeholder says explicitly that absence carries no information.

The evidence text for retained candidates is copied byte-for-byte out of the SE
prompt, so a dose arm differs from the SE arm only by removal.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import random
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "data/processed/new_stage2/ns2_v1/prompts"

STRUCT_HDR = "**Per-candidate wild-type structural context**"
EVO_HDR = "**Per-candidate evolutionary context**"
CAND = re.compile(r"^Candidate (M\d{2})$", re.M)

NOTE = ("  Evidence for this candidate was not included. Absence carries no "
        "information about the candidate: the subset receiving evidence was "
        "chosen at random.\n")


def split_blocks(section: str) -> tuple[str, dict[str, str]]:
    """Split one evidence section into its preamble and per-candidate blocks."""
    hits = list(CAND.finditer(section))
    if not hits:
        return section, {}
    preamble = section[: hits[0].start()]
    blocks: dict[str, str] = {}
    for i, m in enumerate(hits):
        end = hits[i + 1].start() if i + 1 < len(hits) else len(section)
        blocks[m.group(1)] = section[m.start(): end]
    return preamble, blocks


def rebuild(section: str, keep: set[str]) -> str:
    pre, blocks = split_blocks(section)
    if not blocks:
        return section
    out = [pre]
    for cid, body in blocks.items():
        out.append(body if cid in keep else f"Candidate {cid}\n{NOTE}\n")
    return "".join(out)


def pick(episode: str, ids: list[str], n: int) -> list[str]:
    """Deterministic shuffle from the episode id; nested by construction."""
    seed = int(hashlib.sha256(episode.encode()).hexdigest()[:16], 16)
    order = list(ids)
    random.Random(seed).shuffle(order)
    return order[:n]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--doses", nargs="+", type=int, default=[25, 50, 75])
    ap.add_argument("--out-prefix", default="data/processed/new_stage2/ns2_v1/prompts_dose")
    ap.add_argument("--manifest",
                    default="metadata/new_stage2/ns2_v1/dose_gradient_manifest.json")
    ap.add_argument("--limit", type=int, default=0, help="只建前 N 个 episode，用于自检")
    args = ap.parse_args()

    eps = sorted(p.name for p in SRC.iterdir() if p.is_dir())
    if args.limit:
        eps = eps[: args.limit]

    manifest: dict[str, dict] = {}
    counts = {d: 0 for d in args.doses}
    for ep in eps:
        se = (SRC / ep / "SE.txt").read_text()
        i_s, i_e = se.index(STRUCT_HDR), se.index(EVO_HDR)
        head, struct, evo = se[:i_s], se[i_s:i_e], se[i_e:]

        ids = sorted(set(CAND.findall(struct)) | set(CAND.findall(evo)))
        if len(ids) != 50:
            print(f"[skip] {ep}: 证据块里只有 {len(ids)} 个候选，预期 50")
            continue

        seed = int(hashlib.sha256(ep.encode()).hexdigest()[:16], 16)
        order = list(ids)
        random.Random(seed).shuffle(order)

        per_ep = {"order": order, "doses": {}}
        for d in args.doses:
            n = (50 * d) // 100            # 向下取整：25%->12, 50%->25, 75%->37
            keep = set(order[:n])
            text = head + rebuild(struct, keep) + rebuild(evo, keep)
            dst = ROOT / f"{args.out_prefix}{d}" / ep
            dst.mkdir(parents=True, exist_ok=True)
            (dst / "SE.txt").write_text(text)
            per_ep["doses"][str(d)] = {"n_kept": n, "kept": sorted(keep)}
            counts[d] += 1
        manifest[ep] = per_ep

    # 嵌套性自检：低剂量的集合必须是高剂量的子集
    bad = []
    for ep, rec in manifest.items():
        ds = sorted(int(k) for k in rec["doses"])
        for a, b in zip(ds, ds[1:]):
            if not set(rec["doses"][str(a)]["kept"]) <= set(rec["doses"][str(b)]["kept"]):
                bad.append((ep, a, b))
    print(f"episode {len(manifest)}   各剂量写出 {counts}")
    print(f"嵌套性自检: {'通过' if not bad else f'失败 {len(bad)} 处 {bad[:3]}'}")

    mp = ROOT / args.manifest
    mp.parent.mkdir(parents=True, exist_ok=True)
    mp.write_text(json.dumps({"rounding": "floor", "nested": not bad,
                              "seed_source": "sha256(episode_id)",
                              "n_per_dose": {str(d): (50 * d) // 100 for d in args.doses},
                              "episodes": manifest}, ensure_ascii=False))
    print(f"-> {mp}")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
