#!/usr/bin/env python
"""Lay out VenusREM's inputs for arm B: old proteins, this work's shallow MSA.

Arm A is already measured and validated (job 42538043, rho 0.5179 against the
paper's 0.518) using the authors' own alignments. Arm B must differ from it in
exactly one place, so the residue sequences, the structure tokens and the
substitution tables are SYMLINKED from the authors' unpacked inputs and only
`aa_seq_aln_a2m/` is replaced with the alignments this work rebuilt under the
post-cutoff protocol. Copying the other three instead of linking would let a
stale copy drift; rebuilding them would reintroduce exactly the confound the
control exists to remove.

The authors key every input by DMS_id, while an alignment is per protein, so one
rebuilt a2m is linked once per assay of that protein -- the same file the deep
arm would have used, only shallower.

An assay is dropped, loudly, if the authors' reproduction has no score for it
(three of the 217 are missing for a ProteinGym version difference) or if its
protein produced no alignment. Dropping is reported rather than silently
skipped, because the comparison is paired and a missing cell on one side must
not quietly change the panel.

Reads only apart from the work directory it creates.
"""
from __future__ import annotations

import argparse, json, pathlib, sys

ROOT = pathlib.Path(__file__).resolve().parents[3]
AUTH = ROOT / "data/processed/new_stage2/ns2_v1/venusrem/repro_pg"
A_SCORES = ROOT / "results/new_stage2/ns2_v1/venusrem_repro_pg/alpha0.8/scores"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--a2m-dir",
                    default="data/processed/new_stage2/ns2_v1/msactl_msa/a2m")
    ap.add_argument("--selection",
                    default="metadata/new_stage2/ns2_v1/msa_control_selection.json")
    ap.add_argument("--work",
                    default="data/processed/new_stage2/ns2_v1/venusrem/msactl_shallow")
    ap.add_argument("--manifest",
                    default="metadata/new_stage2/ns2_v1/msactl_venusrem_manifest.json")
    args = ap.parse_args()

    a2m = ROOT / args.a2m_dir
    work = ROOT / args.work
    sel = json.loads((ROOT / args.selection).read_text())["selected"]

    for d in ("aa_seq", "struc_seq/2048", "substitutions", "aa_seq_aln_a2m"):
        (work / d).mkdir(parents=True, exist_ok=True)

    kept, dropped = [], []
    for p in sel:
        acc = p["uniprot"]
        src_a2m = a2m / f"{acc}.a2m"
        if not src_a2m.exists():
            dropped.append({"uniprot": acc, "assays": p["assays"],
                            "reason": "rebuilt alignment missing"})
            continue
        for assay in p["assays"]:
            need = {"aa_seq": AUTH / "aa_seq" / f"{assay}.fasta",
                    "struc_seq/2048": AUTH / "struc_seq/2048" / f"{assay}.fasta",
                    "substitutions": AUTH / "substitutions" / f"{assay}.csv"}
            miss = [k for k, v in need.items() if not v.exists()]
            if miss:
                dropped.append({"uniprot": acc, "assays": [assay],
                                "reason": f"authors' input missing: {miss}"})
                continue
            if not (A_SCORES / f"{assay}.csv").exists():
                dropped.append({"uniprot": acc, "assays": [assay],
                                "reason": "no arm-A score (one of the 3 assays "
                                          "absent from the 214/217 reproduction)"})
                continue
            for k, v in need.items():
                dst = work / k / v.name
                if dst.is_symlink() or dst.exists():
                    dst.unlink()
                dst.symlink_to(v)
            dst = work / "aa_seq_aln_a2m" / f"{assay}.a2m"
            if dst.is_symlink() or dst.exists():
                dst.unlink()
            dst.symlink_to(src_a2m)
            kept.append({"assay": assay, "uniprot": acc,
                         "seq_len": p["seq_len"],
                         "official_msa_depth": p["msa_depth"],
                         "depth_tertile": p["depth_tertile"],
                         "category": p["category"]})

    print(f"布好 {len(kept)} 个 assay / {len({k['uniprot'] for k in kept})} 个蛋白")
    for d in ("aa_seq", "struc_seq/2048", "substitutions", "aa_seq_aln_a2m"):
        print(f"  {d:18s} {len(list((work / d).iterdir()))}")
    if dropped:
        print(f"\n剔除 {len(dropped)} 项（如实记录，不静默跳过）：")
        for d in dropped:
            print(f"  {d['uniprot']:16s} {d['reason']}")
    (ROOT / args.manifest).write_text(json.dumps(
        {"work_dir": args.work, "n_assays": len(kept),
         "n_proteins": len({k['uniprot'] for k in kept}),
         "kept": kept, "dropped": dropped,
         "note": ("aa_seq / struc_seq / substitutions are symlinks to the authors' "
                  "unpacked ProteinGym inputs; only aa_seq_aln_a2m differs")},
        ensure_ascii=False, indent=2))
    print(f"\n-> {args.manifest}")
    return 0 if kept else 1


if __name__ == "__main__":
    raise SystemExit(main())
