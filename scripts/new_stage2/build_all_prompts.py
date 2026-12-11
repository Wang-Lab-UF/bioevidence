#!/usr/bin/env python
"""New Stage 2 P0 item 8: build all 651 x 4 R/S/E/SE prompts and budget the tokens.

Conditions (plan §4.1 as revised 2026-09-14; M is not a scored arm):
  R  = the official PG-LLM prompt, byte-identical
  S  = R + structure block
  E  = R + evolution block
  SE = R + the same structure block + the same evolution block

Strict variable control (user decision 2026-09-14): no mutation shorthand and no
sequence windows anywhere. Evidence rows attach to candidates through the
official identifier only, with a position label per substituted site — a locator
the model can already derive from R.

Every condition is assembled by inserting one evidence block into the official
string, and each insertion self-checks that removing the block restores R
exactly — that reversibility is what makes S-R, E-R and SE-R attributable to the
evidence rather than to our formatting.

Nothing is dropped. Per decisions 5 and 8, a candidate whose structure or MSA
evidence cannot be computed keeps its card and carries an explicit unavailable
status; no fabricated zero frequency is ever written.

Labels are never opened: candidates come through `guards.load_candidates`.
"""

from __future__ import annotations

import argparse
import collections
import hashlib
import io
import json
import sys
import tempfile
import time
import zipfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
for _p in ("src", "data/pg_llm/repo", "scripts/preprocess"):
    sys.path.insert(0, str(ROOT / _p))

from protdecision.evidence.cards_ns2 import (  # noqa: E402
    build_condition, render_evolution_block, render_structure_block,
)
from protdecision.evidence.evolution import load_msa_evidence  # noqa: E402
from protdecision.evidence.guards import load_candidates  # noqa: E402
from protdecision.evidence.variant_diff import diff_variant  # noqa: E402
from protdecision.evidence.wt_structure import compute_features  # noqa: E402

# Biopython's DSSP wrapper warns "does not seem to be an mmCIF file" on PDB input.
# New Stage 1 produced usable RSA/SSE from the same files, so the warning is
# noise — but it is left visible rather than suppressed, because silencing it
# would also hide a real parse failure.
from protdecision.utils.io import write_json  # noqa: E402
from src.prompt import build_user_prompt  # noqa: E402

CONDITIONS = ("R", "S", "E", "SE")
ENCODINGS = ("o200k_base", "cl100k_base")


def sha(t: str) -> str:
    return hashlib.sha256(t.encode("utf-8")).hexdigest()


def _require_dssp() -> None:
    """Fail loudly when DSSP is absent instead of writing empty evidence.

    `compute_features` reports a missing structural feature with the same
    "unavailable" line whether the position genuinely has no structure or the
    DSSP binary simply is not on PATH. A build run without DSSP therefore
    produces a complete-looking prompt set in which every structural row is
    blank -- that happened on 2026-09-17 and was caught only by diffing against
    the previous build. Refusing to start is the only way to tell the two apart.
    """
    import shutil
    if shutil.which("mkdssp") or shutil.which("dssp"):
        return
    raise SystemExit(
        "ERROR: mkdssp/dssp not on PATH. Structure evidence would silently be "
        "written as 'unavailable' for every position. On a module-based cluster:\n"
        "    export PATH=/path/to/dssp/4.5.3/bin:$PATH\n"
        "then rebuild.")


def main() -> int:
    _require_dssp()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", default="data/processed/new_stage2/ns2_v1/prompts")
    ap.add_argument("--meta-dir", default="metadata/new_stage2/ns2_v1")
    ap.add_argument("--shard", default=None, help="i/n — build only shard i of n assays")
    ap.add_argument("--limit-assays", type=int, default=0)
    ap.add_argument("--no-write", action="store_true", help="budget only, do not write prompts")
    args = ap.parse_args()

    import pandas as pd
    import tiktoken
    encs = {n: tiktoken.get_encoding(n) for n in ENCODINGS}

    ref = pd.read_csv(ROOT / "data/proteingym/stage3/reference/"
                      "62eab5b3c83a3727b5b57bfbe377b24ef7545ccc/DMS_substitutions.csv")
    pgm = pd.read_csv(ROOT / "data/pg_llm/eval-v1.2/reference/DMS_substitutions.csv")
    man = pd.read_csv(ROOT / "data/pg_llm/eval-v1.2/splits/manifest.csv")
    ref_by = {str(r["DMS_id"]): r for _, r in ref.iterrows()}
    pgm_by = {str(r["DMS_id"]): r for _, r in pgm.iterrows()}
    man_by = {str(r["assay"]): r for _, r in man.iterrows()}

    msa_zip = str(ROOT / "data/proteingym/msa/DMS_msa_files.zip")
    mz = zipfile.ZipFile(msa_zip)
    msa_mem = {n.split("/")[-1]: n for n in mz.namelist() if n.endswith(".a2m")}
    wz = zipfile.ZipFile(ROOT / "data/proteingym/msa/DMS_msa_weights.zip")
    wmem = {n.split("/")[-1]: n for n in wz.namelist()
            if n.endswith(".npy") and "MSA_Transformer" not in n}
    sz = zipfile.ZipFile(ROOT / "data/proteingym/ProteinGym_AF2_structures.zip")
    pdbs = {Path(n).stem: n for n in sz.namelist() if n.endswith(".pdb")}

    splits = ROOT / "data/pg_llm/eval-v1.2/splits"
    assays = sorted(p.name for p in splits.iterdir() if p.is_dir())
    if args.shard:
        i, n = (int(x) for x in args.shard.split("/"))
        assays = [a for k, a in enumerate(assays) if k % n == i]
    if args.limit_assays:
        assays = assays[: args.limit_assays]

    out_dir = ROOT / args.out_dir
    tmpd = Path(tempfile.mkdtemp())
    rows, qc = [], collections.Counter()
    t0 = time.time()

    for k, assay in enumerate(assays, 1):
        r, pr, mm = ref_by[assay], pgm_by[assay], man_by[assay]
        wt = str(r["target_seq"])
        # These three keys must come from the columns the official builder reads
        # (proteingym-llm src/assays.py:68-72), or the rendered header differs
        # from the published benchmark's. An earlier version took `target_name`
        # from the manifest's function label and `fitness_description` from the
        # `selection_assay` column; that replaced the protein's identity with
        # one of five category words and truncated the assay description, so all
        # 651 R prompts differed from the official text. Paired differences were
        # unaffected — every condition shared the same header — but the absolute
        # scores were not comparable with the published leaderboard.
        # `pr` is the frozen PG-LLM reference (eval-v1.2 DMS_substitutions.csv),
        # which is the table the official builder reads; `r` is the Stage-3 copy
        # and `mm` the split manifest, and neither carries these fields.
        meta = {"target_name": str(pr["UniProt_ID"] or assay),
                "organism": str(pr["source_organism"] or pr["taxon"]),
                "fitness_description": str(pr["fitness_description"])}

        # ---- evolution, once per assay ----
        evo = None
        try:
            wname = str(r["weight_file_name"])
            w = np.load(io.BytesIO(wz.read(wmem[wname]))) if wname in wmem else None
            evo = load_msa_evidence(msa_zip, msa_mem[str(r["MSA_filename"])], w, wt,
                                    int(r["MSA_start"]), int(r["MSA_end"]))
            qc["evo_ok" if evo.weights_aligned else "evo_weights_misaligned"] += 1
        except Exception as e:                       # a status, never a crash
            qc["evo_failed"] += 1
            print(f"  [evo-fail] {assay}: {str(e)[:100]}", flush=True)

        # ---- structure, once per assay ----
        struct_pdb = tmpd / f"{r['UniProt_ID']}.pdb"
        if str(r["UniProt_ID"]) in pdbs and not struct_pdb.exists():
            struct_pdb.write_bytes(sz.read(pdbs[str(r["UniProt_ID"])]))

        for f in sorted((splits / assay).glob("n50_b?.json")):
            _, _, draw, variants = load_candidates(f)
            episode = f"{assay}_{f.stem}"
            mutants = [(v["id"], v["seq"], 0.0) for v in variants]
            official, ids = build_user_prompt(meta, wt, mutants)

            diffs = [diff_variant(wt, v["seq"], variant_id=v["id"], candidate_id=cid)
                     for cid, v in zip(ids, variants)]
            positions = sorted({m.position for d in diffs for m in d.mutations})

            struct_by_cand = {}
            if struct_pdb.exists():
                try:
                    ev, _ = compute_features(wt, struct_pdb, positions)
                    struct_by_cand = {d.candidate_id:
                                      {m.position: ev[m.position] for m in d.mutations
                                       if m.position in ev} for d in diffs}
                    qc["struct_ok"] += 1
                except Exception as e:
                    qc["struct_failed"] += 1
                    print(f"  [struct-fail] {assay}: {str(e)[:100]}", flush=True)
            else:
                qc["struct_missing_pdb"] += 1

            evo_by_cand = {}
            if evo is not None:
                evo_by_cand = {d.candidate_id:
                               {m.position: evo.for_variant(m.position, m.wt_aa, m.mut_aa)
                                for m in d.mutations} for d in diffs}

            # the blocks are built ONCE and reused, so SE literally contains the
            # same bytes as S and E rather than a re-render that might drift
            sblock = render_structure_block(diffs, struct_by_cand)
            eblock = render_evolution_block(diffs, evo_by_cand)
            texts = {
                "R": official,
                "S": build_condition(official, "S", structure_block=sblock),
                "E": build_condition(official, "E", evolution_block=eblock),
                "SE": build_condition(official, "SE", structure_block=sblock,
                                      evolution_block=eblock),
            }
            # hard check: SE must embed S's and E's blocks byte for byte, or
            # SE-S and SE-E are not interpretable
            if sblock not in texts["SE"] or eblock not in texts["SE"]:
                raise AssertionError(f"{episode}: SE does not embed the S/E blocks verbatim")
            if sblock not in texts["S"] or eblock not in texts["E"]:
                raise AssertionError(f"{episode}: S/E do not embed their own blocks")

            row = {"episode": episode, "assay": assay, "draw": draw}
            for c in CONDITIONS:
                t = texts[c]
                row[f"{c}_chars"] = len(t)
                row[f"{c}_sha256"] = sha(t)
                for en, e in encs.items():
                    row[f"{c}_{en}"] = len(e.encode(t))
                if not args.no_write:
                    d = out_dir / episode
                    d.mkdir(parents=True, exist_ok=True)
                    (d / f"{c}.txt").write_text(t, encoding="utf-8")
            rows.append(row)
        if k % 20 == 0:
            print(f"  {k}/{len(assays)} assays  {time.time() - t0:.0f}s", flush=True)

    # ---- budget ----
    budget = {"n_episodes": len(rows), "n_assays": len(assays),
              "conditions": list(CONDITIONS),
              "token_counts_are_estimates": True,
              "estimator": f"tiktoken {tiktoken.__version__}",
              "estimator_caveat": "tiktoken approximates OpenAI tokenisation. Anthropic "
                                  "and Google use different tokenisers; their true counts "
                                  "are only known from returned usage.",
              "qc": dict(qc), "by_condition": {}}
    for c in CONDITIONS:
        for en in ENCODINGS:
            v = sorted(r[f"{c}_{en}"] for r in rows)
            budget["by_condition"].setdefault(c, {})[en] = {
                "total": int(sum(v)), "median": int(v[len(v) // 2]),
                "min": int(v[0]), "max": int(v[-1]),
            }
        budget["by_condition"][c]["chars_median"] = int(
            sorted(r[f"{c}_chars"] for r in rows)[len(rows) // 2])
    budget["input_tokens_all_conditions_o200k"] = int(
        sum(budget["by_condition"][c]["o200k_base"]["total"] for c in CONDITIONS))

    md = ROOT / args.meta_dir
    md.mkdir(parents=True, exist_ok=True)
    tag = f"_shard{args.shard.replace('/', 'of')}" if args.shard else ""
    write_json(md / f"prompt_budget{tag}.json", {"budget": budget, "episodes": rows})
    print(json.dumps(budget, ensure_ascii=False, indent=2)[:2600])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
