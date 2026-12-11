#!/usr/bin/env python
"""Export bound public Opus 5 rankings without response text or fitness labels.

Requires the original compact public records; the exported CSV is bundled so
users need not download those records to run pv2_recompute_offline.py.
"""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path,
                    default=ROOT / "data/pg_llm/public_rankings/claude-opus-5-max")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "results/new_stage2/paper_v2_candidate_level")
    args = ap.parse_args()
    records = []
    source_hashes = {}
    cells = set()
    ids = {f"M{i:02d}" for i in range(1, 51)}
    for path in sorted(args.input.glob("*_n50_b*.json")):
        rec = json.loads(path.read_text())
        if (rec.get("format") != "protdecision-public-ranking-compact"
                or rec.get("model") != "claude-opus-5"
                or rec.get("effort") != "max"
                or rec.get("candidate_binding_verified") is not True):
            raise ValueError(f"Invalid public record: {path.name}")
        ranking, cell = rec["ranking"], rec["episode"]
        if len(ranking) != 50 or set(ranking) != ids or cell in cells:
            raise ValueError(f"Invalid or duplicate ranking: {cell}")
        cells.add(cell)
        source_hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        records.extend(("site_opus5_max_R", cell, candidate, rank)
                       for rank, candidate in enumerate(ranking, 1))
    if not records:
        raise ValueError("No bound public ranking records found")
    args.out.mkdir(parents=True, exist_ok=True)
    target = args.out / "public_opus5_rankings.csv.gz"
    with gzip.open(target, "wt", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["arm", "cell", "candidate", "rank"])
        writer.writerows(records)
    provenance = {
        "source": "PG-LLM public max-effort Opus 5 rankings",
        "site_version": "20260902gemini38",
        "n_episodes": len(cells), "n_rows": len(records),
        "candidates_per_episode": 50,
        "candidate_binding_verified": True,
        "reasoning_retained": False, "public_fitness_retained": False,
        "source_record_sha256": source_hashes,
        "export_sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
    }
    (args.out / "public_opus5_provenance.json").write_text(
        json.dumps(provenance, indent=2) + "\n")
    print(f"Exported {len(cells)} rankings ({len(records)} candidate rows)")


if __name__ == "__main__":
    main()
