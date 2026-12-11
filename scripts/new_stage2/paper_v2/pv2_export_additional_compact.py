#!/usr/bin/env python
"""Export the compact, offline-checkable inputs behind the additional-analysis numbers.

This is the step that turns raw per-episode model records (full response text,
prompts, batch identifiers -- none of which are distributed) into the small
tables `pv2_reproduce_additional.py` reads. It needs the raw records and the
benchmark files; the reproduction script does not.

Tables written under --out (one per additional analysis):

  r1r2_rankings.csv.gz        arm,cell,candidate,rank   (audited parser; 1 = best)
  r1r2_outcomes.csv           arm,cell,outcome,scorable
  r3_usage.csv                arm,cell,outcome,input_tokens,output_tokens,thinking_tokens
  r3_latency_probe.csv        arm,cell,outcome,latency_s,input_tokens,output_tokens
  r3_preprocessing.csv        panel,step,state,counted,alloc_cpus,elapsed_s,cpu_time_s
  r4_episode_scores.csv       arm,oracle_id,seed,study_group,spearman
  r4_assays.csv               oracle_id,study_group,first_public_date
  r5_structure_sites.csv.gz   cell,candidate,position,contact_number,rsa,plddt,withheld
  r6_episode_scores.csv       arm,oracle_id,seed,study_group,spearman   (frozen scores)

Post-cutoff fitness labels are NOT exported: the original 25-assay panel's labels
are a sealed answer key whose terms forbid redistribution, so R4 ships per-episode
Spearman only. R6 likewise ships the frozen per-episode scores the reported
numbers were computed from.

`r3_preprocessing.csv` is a frozen copy of scheduler accounting (`sacct`); pass it
in with --sacct (pipe-separated: JobID|JobName|State|AllocCPUS|ElapsedRaw|CPUTimeRAW).
"""
from __future__ import annotations

import argparse
import collections
import csv
import glob
import gzip
import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
os.environ.setdefault("PV2_EXTRA_OUT", str(ROOT / "results/new_stage2/_pv2_scratch"))
for p in ("scripts/new_stage2/paper_v2", "scripts/new_stage2", "scripts/stage0",
          "data/pg_llm/repo", "src"):
    sys.path.insert(0, str(ROOT / p))

import pv2_core as C                                     # noqa: E402
from audited_parser import parse_ranking_audited         # noqa: E402
from src import prompt as pg_prompt                      # noqa: E402

NS2 = ROOT / "results/new_stage2/ns2_v1"
MED = NS2 / "api_opus5_medium"
IDS = [f"M{i:02d}" for i in range(1, 51)]

# R1/R2: arm -> (run label, condition file stem)
PILOT = {"opus5_api_med_R": ("api_opus5_medium_R_v1", "R"),
         "opus5_api_med_L": ("api_opus5_medium_L_v1", "L"),
         "opus5_api_med_SE": ("api_opus5_medium_SE_v1", "SE"),
         "opus5_api_med_table": ("api_opus5_medium_table_v1", "SE_table"),
         "opus5_api_med_card": ("api_opus5_medium_card_v1", "SE_card")}

# R4: arm -> (record root, condition file stem)
P5 = {"qwen3_235b_R": (NS2 / "openrouter/p5_qwen3-235b-a22b-thinking-2507_R_v1", "R"),
      "qwen3_235b_SE": (NS2 / "openrouter/p5_qwen3-235b-a22b-thinking-2507_SE_v1", "SE"),
      "kimi_k25_R": (NS2 / "openrouter/p5_kimi-k25_R_v1", "R"),
      "kimi_k25_SE": (NS2 / "openrouter/p5_kimi-k25_SE_v1", "SE"),
      "opus48_max_R": (NS2 / "api_opus48_max/api_opus48_max_R_p5_v1/claude-opus-4-8", "R"),
      "opus48_max_SE": (NS2 / "api_opus48_max/api_opus48_max_SE_p5_v1/claude-opus-4-8", "SE"),
      "opus5_max_R": (NS2 / "api_opus5_max/api_opus5_max_R_p5_v1/claude-opus-5", "R"),
      "opus5_max_SE": (NS2 / "api_opus5_max/api_opus5_max_SE_p5_v1/claude-opus-5", "SE")}

V2 = ROOT / "data/processed/new_stage2/ns2_v2"


def write_csv(path: Path, header, rows) -> int:
    opener = gzip.open if path.suffix == ".gz" else open
    tmp = path.with_name(path.name + ".tmp")
    n = 0
    with opener(tmp, "wt", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow(r)
            n += 1
    tmp.replace(path)
    print(f"  {path.name}: {n} rows", flush=True)
    return n


def records(label: str, cond: str):
    for path in sorted((MED / label / "claude-opus-5").glob(f"*/{cond}.json")):
        yield json.loads(path.read_text())


def export_r1r2(out: Path) -> None:
    ranks, outcomes = [], []
    for arm, (label, cond) in PILOT.items():
        for rec in records(label, cond):
            cell = rec["episode"]
            assay, draw = cell.rsplit("_n50_b", 1)
            ranking = None
            if rec.get("outcome") == "completed":
                text = rec.get("result_text") or ""
                ranking = parse_ranking_audited(text, IDS).ranking
                rho, _ = C.score_main_record(text, assay, draw)
                if ranking is not None:
                    # The exported ranking plus exact labels must give the scorer's rho.
                    variants, labels = C.main_truth(assay, draw)
                    # M01..M50 are the split's variants in file order
                    assert len(variants) == len(IDS), cell
                    truth = [float(labels[v["id"]]) for v in variants]
                    pos = {m: i for i, m in enumerate(ranking)}
                    check = pg_prompt.spearman([-pos[m] for m in IDS], truth)
                    assert rho is not None and abs(check - rho) < 1e-12, (arm, cell)
                    for i, m in enumerate(ranking):
                        ranks.append((arm, cell, m, i + 1))
                else:
                    assert rho is None, (arm, cell)
            outcomes.append((arm, cell, rec.get("outcome"), int(ranking is not None)))
    write_csv(out / "r1r2_rankings.csv.gz", ("arm", "cell", "candidate", "rank"), ranks)
    write_csv(out / "r1r2_outcomes.csv", ("arm", "cell", "outcome", "scorable"), outcomes)


def usage_row(rec):
    u = rec.get("usage") or {}
    think = (u.get("output_tokens_details") or {}).get("thinking_tokens") or 0
    for k in ("cache_creation_input_tokens", "cache_read_input_tokens"):
        assert not u.get(k), ("cache tokens would change the charge", k)
    return u.get("input_tokens") or 0, u.get("output_tokens") or 0, think


def export_r3(out: Path, sacct: Path | None) -> None:
    rows = []
    for arm in ("opus5_api_med_R", "opus5_api_med_SE"):
        label, cond = PILOT[arm]
        for rec in records(label, cond):
            rows.append((arm, rec["episode"], rec.get("outcome"), *usage_row(rec)))
    write_csv(out / "r3_usage.csv", ("arm", "cell", "outcome", "input_tokens",
                                     "output_tokens", "thinking_tokens"), rows)
    rows = []
    for arm, label, cond in (("opus5_direct_med_R", "api_opus5_medium_R_v1_spread12_direct", "R"),
                             ("opus5_direct_med_SE", "api_opus5_medium_SE_v1_spread12_direct", "SE")):
        for rec in records(label, cond):
            i, o, _ = usage_row(rec)
            rows.append((arm, rec["episode"], rec.get("outcome"), rec["latency_s"], i, o))
    write_csv(out / "r3_latency_probe.csv", ("arm", "cell", "outcome", "latency_s",
                                             "input_tokens", "output_tokens"), rows)
    if sacct is None:
        print("  r3_preprocessing.csv: skipped (no --sacct)")
        return
    # job name -> (panel, step); the first prompt array was superseded and is not counted
    step = {"ns2_prompts": ("main", "prompt construction"),
            "ns2_structaud": ("main", "structure-mapping audit"),
            "ns2_p5_msa": ("temporal25", "MSA search"),
            "ns2_p5_dssp": ("temporal25", "DSSP"),
            "ns2_p5_evid": ("temporal25", "evidence assembly and prompts")}
    superseded = {"42161686"}
    rows = []
    for line in sacct.read_text().splitlines():
        if not line.strip():
            continue
        jobid, name, state, cpus, elapsed, cputime = line.split("|")
        panel, what = step[name]
        counted = int(jobid.split("_")[0] not in superseded)
        rows.append((panel, what, state.split()[0], counted, cpus, elapsed, cputime))
    write_csv(out / "r3_preprocessing.csv", ("panel", "step", "state", "counted", "alloc_cpus",
                                             "elapsed_s", "cpu_time_s"), rows)


def collect_p5(root: Path, cond: str, panels: Path, answers: Path) -> dict:
    """Same rule as score_p5_arms.collect: audited parser, completed records only."""
    out = {}
    for d in sorted(p for p in root.iterdir() if p.is_dir() and not p.name.startswith("_")):
        f = d / f"{cond}.json"
        if not f.is_file():
            continue
        rec = json.loads(f.read_text())
        if rec.get("outcome") != "completed":
            continue
        oid, seed = d.name.rsplit("__seed", 1)
        panel = json.loads((panels / f"seed{seed}" / f"{oid}.json").read_text())
        labels = json.loads((answers / f"seed{seed}" / f"{oid}.json").read_text())
        lab = {r["id"]: float(r["fitness"]) for r in labels["labels"]}
        ids = [c["id"] for c in panel["candidates"]]
        ranking = parse_ranking_audited(rec.get("result_text") or "", ids).ranking
        if ranking is None:
            continue
        pos = {m: i for i, m in enumerate(ranking)}
        rho = pg_prompt.spearman([-pos[m] for m in ids], [lab[m] for m in ids])
        if rho == rho:
            out[(oid, int(seed))] = rho
    return out


def export_r4(out: Path) -> None:
    import score_p5_arms as S
    sg = json.loads((S.BUNDLE / "evaluator-bundle/metadata/study-group-mapping.json").read_text())
    group = {r["oracle_id"]: r["study_group_id"] for r in sg}
    date = {r["oracle_id"]: r["first_public_date"] for r in sg}
    rows, panel = [], set()
    for arm, (root, cond) in P5.items():
        scores = collect_p5(root, cond, S.PANELS, S.ANSWERS)
        assert scores == S.collect(root, cond), arm   # identical to the scorer used
        episodes = sorted({(d.name.rsplit("__seed", 1)[0], int(d.name.rsplit("__seed", 1)[1]))
                           for d in root.iterdir() if d.is_dir() and "__seed" in d.name})
        panel |= {o for o, _ in episodes}
        for oid, seed in episodes:
            rho = scores.get((oid, seed))
            rows.append((arm, oid, seed, group[oid], "" if rho is None else repr(rho)))
    write_csv(out / "r4_episode_scores.csv",
              ("arm", "oracle_id", "seed", "study_group", "spearman"), rows)
    write_csv(out / "r4_assays.csv", ("oracle_id", "study_group", "first_public_date"),
              [(o, group[o], date[o]) for o in sorted(panel)])


def export_r5(out: Path) -> None:
    import pv2_fusion_structure_panel as S
    import pv2_fusion_all_sites as A
    variants = collections.defaultdict(dict)
    for cell, mid, variant in C_candidates():
        variants[cell][mid] = variant
    rows = []
    for cell, cm in sorted(variants.items()):
        text = (S.F.PROMPTS / cell / "SE.txt").read_text()
        expected = {mid: A.mutation_positions(v) for mid, v in cm.items()}
        sites = S.parse_structure_sites(text, expected)
        for mid in sorted(sites):
            for pos, r in sorted(sites[mid].items()):
                rows.append((cell, mid, pos,
                             "" if r["cn"] is None else r["cn"],
                             "" if r["rsa"] is None else repr(r["rsa"]),
                             "" if r["plddt"] is None else repr(r["plddt"]),
                             int(r["withheld"])))
    write_csv(out / "r5_structure_sites.csv.gz", ("cell", "candidate", "position",
                                                  "contact_number", "rsa", "plddt",
                                                  "withheld"), rows)


def C_candidates():
    """(cell, candidate, variant) for the 651 main episodes, from the bundled table."""
    path = ROOT / "results/new_stage2/paper_v2_candidate_level/candidates.csv.gz"
    with gzip.open(path, "rt", newline="") as f:
        for r in csv.DictReader(f):
            yield r["cell"], r["candidate"], r["variant"]


def export_r6(out: Path) -> None:
    group = {}
    for f in glob.glob(str(V2 / "panels/seed*/*.json")):
        j = json.loads(Path(f).read_text())
        group[(j["oracle_id"], int(j["seed"]))] = j["study_group_id"]
    frozen = json.loads((V2 / "llm_panel_spearman.json").read_text())
    rows = []
    for arm, key in (("opus5_max_R", "R"), ("opus5_max_SE", "SE")):
        scores = frozen[key]
        for (oid, seed), g in sorted(group.items()):
            rho = scores.get(f"{oid}__seed{seed}")
            rows.append((arm, oid, seed, g, "" if rho is None else repr(float(rho))))
    write_csv(out / "r6_episode_scores.csv",
              ("arm", "oracle_id", "seed", "study_group", "spearman"), rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True, help="output directory")
    ap.add_argument("--sacct", type=Path, help="frozen sacct export for r3_preprocessing.csv")
    ap.add_argument("--only", nargs="+", choices=("r1r2", "r3", "r4", "r5", "r6"),
                    default=("r1r2", "r3", "r4", "r5", "r6"))
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for part in args.only:
        print(part, flush=True)
        if part == "r3":
            export_r3(args.out, args.sacct)
        else:
            globals()[f"export_{part}"](args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
