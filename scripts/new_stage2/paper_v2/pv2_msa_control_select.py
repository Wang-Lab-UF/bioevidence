#!/usr/bin/env python
"""Pick the proteins for the MSA-quality control, before any of them is scored.

VenusREM scores 0.523 on the 217-assay main benchmark and 0.250 on the
post-cutoff panel. Two explanations are entangled there: the post-cutoff
proteins are new to the model, AND their alignments were rebuilt by this work at
a median effective depth of 223 against ProteinGym's 5,102. Nothing in the
current data separates them.

The control breaks the tie by rebuilding alignments for OLD proteins under the
post-cutoff protocol, giving three cells:

    A  old proteins + ProteinGym's official deep MSA      (already measured)
    B  old proteins + this work's rebuilt shallow MSA     (what this selects for)
    C  new proteins + this work's rebuilt shallow MSA     (already measured)

A -> B is the alignment-quality effect with the proteins held fixed; B -> C is
the new-protein effect with the protocol held fixed.

Only the alignment changes between A and B: structure tokens, parent sequences
and substitution tables are reused untouched, so nothing else can move.

The sample is drawn HERE, written to disk, and never revised. Selection is
stratified by functional category and by official alignment depth, because a
sample that happened to be shallow-aligned to begin with would show no A -> B
gap for reasons that have nothing to do with the protocol.

Reads only. Writes one manifest.
"""
from __future__ import annotations

import argparse, io, json, pathlib, statistics as st, sys, zipfile

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/new_stage2/paper_v2"))
import pv2_core as C                                   # noqa: E402

#: jackhmmer cost grows fast with length and the longest main-benchmark protein
#: is 3,423 aa, where a five-iteration search would dominate the whole job. The
#: cap keeps 173 of 186 proteins and must be disclosed: the control speaks for
#: proteins up to 1,000 aa, not for the longest ones.
MAX_LEN = 1000
SEED = 20260924


def main() -> int:
    import numpy as np
    import pandas as pd

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n", type=int, default=30, help="proteins to draw")
    ap.add_argument("--out", default="metadata/new_stage2/ns2_v1/msa_control_selection.json")
    args = ap.parse_args()

    ref = pd.read_csv(ROOT / "data/pg_llm/eval-v1.2/reference/DMS_substitutions.csv")
    splits = ROOT / "data/pg_llm/eval-v1.2/splits"
    assays = sorted(p.name for p in splits.iterdir() if p.is_dir())
    ref = ref[ref.DMS_id.isin(assays)]

    # official alignment depth, straight from the shipped a2m files
    z = zipfile.ZipFile(ROOT / "data/proteingym/msa/DMS_msa_files.zip")
    mem = {n.split("/")[-1]: n for n in z.namelist() if n.endswith(".a2m")}
    depth = {}
    for _, r in ref.iterrows():
        f = str(r["MSA_filename"])
        if f in mem:
            depth[str(r["DMS_id"])] = z.read(mem[f]).count(b">")

    prot: dict[str, dict] = {}
    for _, r in ref.iterrows():
        u = str(r["UniProt_ID"])
        d = depth.get(str(r["DMS_id"]))
        if d is None:
            continue
        p = prot.setdefault(u, {"uniprot": u, "seq_len": int(r["seq_len"]),
                                "taxon": str(r["taxon"]), "assays": [],
                                "msa_depth": d, "msa_filename": f'{r["MSA_filename"]}'})
        p["assays"].append(str(r["DMS_id"]))
        p["category"] = str(r["coarse_selection_type"])

    pool = [p for p in prot.values() if p["seq_len"] <= MAX_LEN]
    print(f"蛋白总数 {len(prot)}   长度 <= {MAX_LEN} aa 的 {len(pool)}   "
          f"（排除 {len(prot)-len(pool)} 个更长的，须披露）")

    # stratify: category x depth tertile
    d = sorted(p["msa_depth"] for p in pool)
    t1, t2 = d[len(d)//3], d[2*len(d)//3]
    def tert(x): return "low" if x <= t1 else ("mid" if x <= t2 else "high")
    for p in pool:
        p["depth_tertile"] = tert(p["msa_depth"])
        p["stratum"] = f'{p["category"]}|{p["depth_tertile"]}'

    rng = np.random.default_rng(SEED)
    by: dict[str, list] = {}
    for p in pool:
        by.setdefault(p["stratum"], []).append(p)
    order = sorted(by)
    picked: list[dict] = []
    # round-robin over strata so no category or depth band dominates
    idx = {s: rng.permutation(len(by[s])).tolist() for s in order}
    while len(picked) < args.n and any(idx[s] for s in order):
        for s in order:
            if len(picked) >= args.n:
                break
            if idx[s]:
                picked.append(by[s][idx[s].pop()])
    picked.sort(key=lambda p: p["uniprot"])

    dep = [p["msa_depth"] for p in picked]
    print(f"\n抽中 {len(picked)} 个蛋白，覆盖 "
          f"{len({p['category'] for p in picked})} 个功能类别、"
          f"{sum(len(p['assays']) for p in picked)} 个 assay")
    print(f"  长度 中位 {st.median([p['seq_len'] for p in picked])}  "
          f"最长 {max(p['seq_len'] for p in picked)}")
    print(f"  官方比对深度 中位 {st.median(dep):,.0f}  最小 {min(dep):,}  最大 {max(dep):,}")
    print(f"  深度分档 {dict((t, sum(1 for p in picked if p['depth_tertile']==t)) for t in ('low','mid','high'))}")
    print()
    print(f"{'uniprot':16s} {'aa':>5} {'官方深度':>9} {'档':>4} {'类别':14s} assay")
    for p in picked:
        print(f"{p['uniprot']:16s} {p['seq_len']:>5} {p['msa_depth']:>9,} "
              f"{p['depth_tertile']:>4} {p['category'][:14]:14s} {len(p['assays'])}")

    out = ROOT / args.out
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({
        "purpose": "separate the new-protein effect from the alignment-quality effect",
        "seed": SEED, "max_len": MAX_LEN, "n_requested": args.n,
        "stratified_by": "coarse_selection_type x official depth tertile",
        "depth_tertile_cuts": [t1, t2],
        "n_proteins_total": len(prot), "n_pool_after_length_cap": len(pool),
        "disclosure": (f"proteins longer than {MAX_LEN} aa are excluded for jackhmmer "
                       f"cost; the control therefore speaks for proteins up to that "
                       f"length only"),
        "selected": picked}, ensure_ascii=False, indent=2))
    print(f"\n-> {out.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
