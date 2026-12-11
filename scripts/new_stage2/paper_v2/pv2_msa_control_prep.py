#!/usr/bin/env python
"""Write the jackhmmer inputs for the MSA-quality control.

The control rebuilds alignments for OLD (main-benchmark) proteins under the
POST-CUTOFF protocol, so that the alignment is the only thing that differs from
the arm we already measured. Everything jackhmmer needs is derived here from the
frozen selection written by `pv2_msa_control_select.py`; nothing is chosen at
this stage.

The protocol is not re-specified here -- it is the one already frozen in
`metadata/new_stage2/ns2_v1/p5_protocol_frozen.json`: UniRef90, five
iterations, an inclusion threshold of 0.5 bits per residue, full-length parent.
The only per-protein quantity is that threshold, which is 0.5 x length, and it
is written into the task table exactly as the P5 run did, so the two jobs差异
只有输入清单。

Query sequences are the `target_seq` column of the frozen PG-LLM reference, i.e.
the same wild-type the prompts and the official MSAs use; taking them from
anywhere else would let a sequence mismatch masquerade as an alignment effect.

Reads only. Writes query FASTAs and one task table.
"""
from __future__ import annotations

import argparse, json, pathlib, sys

ROOT = pathlib.Path(__file__).resolve().parents[3]


def main() -> int:
    import pandas as pd

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selection",
                    default="metadata/new_stage2/ns2_v1/msa_control_selection.json")
    ap.add_argument("--out", default="data/processed/new_stage2/ns2_v1/msactl_msa")
    ap.add_argument("--tasks",
                    default="metadata/new_stage2/ns2_v1/msactl_msa_tasks.tsv")
    args = ap.parse_args()

    sel = json.loads((ROOT / args.selection).read_text())["selected"]
    ref = pd.read_csv(ROOT / "data/pg_llm/eval-v1.2/reference/DMS_substitutions.csv")
    seq = {}
    for _, r in ref.iterrows():
        seq.setdefault(str(r["UniProt_ID"]), str(r["target_seq"]))

    out = ROOT / args.out
    (out / "queries").mkdir(parents=True, exist_ok=True)
    (out / "sto").mkdir(parents=True, exist_ok=True)
    (out / "logs").mkdir(parents=True, exist_ok=True)

    lines = ["#acc\tlength\tbits"]
    for p in sel:
        acc = p["uniprot"]
        s = seq.get(acc)
        if s is None:
            print(f"  [缺] {acc} 在 reference 表里没有 target_seq", file=sys.stderr)
            return 1
        if len(s) != p["seq_len"]:
            print(f"  [不一致] {acc} 选择清单 {p['seq_len']} aa，"
                  f"reference 表 {len(s)} aa", file=sys.stderr)
            return 1
        (out / "queries" / f"{acc}.fasta").write_text(f">{acc}\n{s}\n")
        lines.append(f"{acc}\t{len(s)}\t{round(0.5 * len(s))}")

    (ROOT / args.tasks).write_text("\n".join(lines) + "\n")
    print(f"写出 {len(sel)} 个 query FASTA -> {(out / 'queries').relative_to(ROOT)}")
    print(f"任务表 {len(lines)-1} 行 -> {args.tasks}")
    print(f"提交时用 --array=1-{len(sel)}%16")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
