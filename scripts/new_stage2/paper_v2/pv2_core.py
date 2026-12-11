#!/usr/bin/env python
"""Shared machinery for the paper-v2 analysis package.

Everything the package reports goes through this module so that a number can
only be produced one way. Three rules are enforced here rather than left to the
callers:

1. **A failure is never a zero.** An episode that was refused, blocked, cut off
   or produced an unparseable ranking is dropped from the score and counted in
   `coverage_and_failures.csv`. Imputing 0 would launder a broken arm into a
   mediocre one.
2. **Aggregation is PG-LLM's, verbatim.** Within one draw: average the repeated
   assays of a (protein, functional-category) cell, average those cells within a
   protein, average proteins within a functional category, then take the
   equal-weight mean of the five categories. The three draw-specific scores are
   averaged last. This is `score_p1_results.headline_paper`, re-implemented here
   only so the bootstrap can share its internals; `pv2_validate.py` checks the
   two agree and checks both against the published VenusREM / Opus-5 numbers.
3. **A difference is computed on a common set, never by subtracting two
   own-coverage numbers.** `matched_delta` takes the intersection first and
   rescores both sides on it.

The bootstrap resamples *proteins*, carrying every assay and every draw of a
protein together, because episodes within a protein are not independent.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import statistics as st
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts/new_stage2"),
                str(ROOT / "data/pg_llm/repo"), str(ROOT / "scripts/stage0")]

from audited_parser import parse_ranking_audited  # noqa: E402
from src import prompt as pg_prompt  # noqa: E402
from protdecision.utils import io as pio  # noqa: E402

SELECTION_TYPES = ("Activity", "Binding", "Expression", "OrganismalFitness", "Stability")
FN_INDEX = {f: i for i, f in enumerate(SELECTION_TYPES)}

SPLITS = ROOT / "data/pg_llm/eval-v1.2/splits"
SITE = ROOT / "data/pg_llm/site_v20260902"
BUNDLE = ROOT / "data/pg_llm/proteingym-llm-temporal-evaluation-complete-v1"
META = ROOT / "metadata/new_stage2/ns2_v1"
# Output root. Overridable with PV2_OUT so a re-run on a newer snapshot lands in
# its own directory instead of overwriting the previous run's tables: every
# number in those tables is already quoted elsewhere, and a silent overwrite
# would make "where did that number come from" unanswerable.
OUT_ROOT = Path(os.environ["PV2_OUT"]) if os.environ.get("PV2_OUT") \
    else ROOT / "results/new_stage2/paper_v2_analysis"

N_BOOT = 10_000
BOOT_SEED = 20260922
#: a protein-level bootstrap on fewer than this many proteins is not reported
MIN_PROTEINS_FOR_CI = 8
#: a matched comparison on fewer than this many episodes is not reported
MIN_COMMON_CELLS = 10


# --------------------------------------------------------------------------
# reference metadata
# --------------------------------------------------------------------------

def load_assay_meta() -> dict[str, tuple[str, str]]:
    """DMS_id -> (UniProt_ID, coarse_selection_type) for the 217 main assays."""
    import csv
    out = {}
    with (ROOT / "data/pg_llm/eval-v1.2/reference/DMS_substitutions.csv").open() as fh:
        for row in csv.DictReader(fh):
            out[row["DMS_id"]] = (row["UniProt_ID"], row["coarse_selection_type"])
    return out


def load_main_episodes() -> list[str]:
    """The frozen 651 main-benchmark cells, in the order the runs used."""
    eps = json.loads((META / "prompt_budget.json").read_text())["episodes"]
    return [e["episode"] for e in eps]


def load_postcutoff_episodes() -> list[str]:
    return [ln.strip() for ln in (META / "p5_episodes_se_both.txt").read_text().splitlines()
            if ln.strip()]


# --------------------------------------------------------------------------
# episode scoring
# --------------------------------------------------------------------------

_SPLIT_CACHE: dict[tuple[str, str], tuple[list[dict], dict]] = {}


def main_truth(assay: str, draw: str | int):
    key = (assay, str(draw))
    if key not in _SPLIT_CACHE:
        sp = SPLITS / assay
        variants = json.loads((sp / f"n50_b{draw}.json").read_text())["variants"]
        labels = json.loads((sp / f"n50_b{draw}.labels.json").read_text())
        _SPLIT_CACHE[key] = (variants, labels)
    return _SPLIT_CACHE[key]


def spearman_of_ranking(ranking: list[str] | None, ids: list[str],
                        truth: list[float]) -> float | None:
    if ranking is None:
        return None
    pos = {mid: i for i, mid in enumerate(ranking)}
    if any(mid not in pos for mid in ids):
        return None
    rho = pg_prompt.spearman([-pos[mid] for mid in ids], truth)
    return rho if math.isfinite(rho) else None


def score_main_record(text: str, assay: str, draw: str | int):
    """(rho, parse diagnostics) for one main-benchmark episode's output text."""
    variants, labels = main_truth(assay, draw)
    ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
    p = parse_ranking_audited(text, ids)
    diag = {"parse_path": p.path, "n_explicit": p.n_explicit,
            "n_appended": p.n_appended, "duplicates_dropped": p.n_duplicates_dropped}
    truth = [float(labels[v["id"]]) for v in variants]
    return spearman_of_ranking(p.ranking, ids, truth), diag


# --------------------------------------------------------------------------
# the snapshot
# --------------------------------------------------------------------------

@dataclass
class Snapshot:
    """The set of result files that existed when the analysis started.

    Runs are still in flight. Reading the directory twice would give two
    different answers and the tables would disagree with each other, so every
    reader in this package is restricted to this frozen list.
    """
    taken_at: str
    files: dict[str, dict]  # repo-relative path -> {size, mtime}

    def has(self, path: Path) -> bool:
        return self.rel(path) in self.files

    @staticmethod
    def rel(path: Path) -> str:
        return str(Path(path).resolve().relative_to(ROOT))

    @classmethod
    def build(cls, roots: list[Path], conds=("R", "S", "E", "SE", "SH")) -> "Snapshot":
        files = {}
        for root in roots:
            if not root.is_dir():
                continue
            for ep_dir in sorted(p for p in root.iterdir() if p.is_dir()):
                for cond in conds:
                    f = ep_dir / f"{cond}.json"
                    if f.is_file():
                        stt = f.stat()
                        files[cls.rel(f)] = {"size": stt.st_size, "mtime": stt.st_mtime}
        return cls(taken_at=time.strftime("%Y-%m-%dT%H:%M:%S%z"), files=files)

    def merge(self, other: "Snapshot") -> "Snapshot":
        merged = dict(self.files)
        merged.update(other.files)
        return Snapshot(taken_at=min(self.taken_at, other.taken_at), files=merged)

    def to_json(self) -> dict:
        return {"taken_at": self.taken_at, "n_files": len(self.files), "files": self.files}

    @classmethod
    def from_json(cls, obj: dict) -> "Snapshot":
        return cls(taken_at=obj["taken_at"], files=obj["files"])


# --------------------------------------------------------------------------
# aggregation
# --------------------------------------------------------------------------

def _nested_one_draw(rows) -> float | None:
    by_pf: dict[tuple[str, str], list[float]] = defaultdict(list)
    for r in rows:
        if r["spearman"] is not None:
            by_pf[(r["uniprot"], r["function"])].append(r["spearman"])
    by_fn: dict[str, list[float]] = defaultdict(list)
    for (_p, fn), vals in by_pf.items():
        by_fn[fn].append(st.mean(vals))
    # Equal weight over the categories the rows actually carry, not over a
    # hard-coded five. On the main benchmark those categories ARE the five
    # selection types, so this is unchanged. On the post-cutoff set every row
    # carries the single pseudo-category "postcutoff" and the group slot holds
    # the study group, so the rule degenerates to that benchmark's own: average
    # within (study group x draw), then weight the groups equally. Iterating the
    # five constants there silently returned None instead.
    fn_vals = [st.mean(by_fn[fn]) for fn in sorted(by_fn)]
    return st.mean(fn_vals) if fn_vals else None


def nested_macro(rows) -> float | None:
    """PG-LLM's rule: nested macro inside each draw, then the mean of the draws."""
    per = per_draw_scores(rows)
    vals = [v for v in per.values() if v is not None]
    return st.mean(vals) if vals else None


def per_draw_scores(rows) -> dict[int, float | None]:
    by_draw: dict[int, list] = defaultdict(list)
    for r in rows:
        if r["spearman"] is not None:
            by_draw[int(r["draw"])].append(r)
    return {d: _nested_one_draw(by_draw[d]) for d in sorted(by_draw)}


def draw_se(rows) -> float | None:
    """Standard error of the mean across the draw-specific nested-macro scores."""
    vals = [v for v in per_draw_scores(rows).values() if v is not None]
    if len(vals) < 2:
        return None
    return st.stdev(vals) / math.sqrt(len(vals))


# --------------------------------------------------------------------------
# paired protein-level bootstrap
# --------------------------------------------------------------------------

def _cell_matrix(rows, proteins: list[str], draws: list[int],
                 fn_index: dict[str, int]):
    """Per-(protein, category) cells, grouped by protein for resampling.

    The point estimate (`_nested_one_draw`) averages repeated assays inside a
    protein-category cell, then averages cells within a category, then weights
    the categories equally -- a protein appearing in two categories contributes
    once to each, which is the benchmark's stated rule. An earlier version of
    this function pooled a protein's assays across categories and assigned it
    whichever category its last row happened to carry, so the bootstrap was
    centred on a different estimator than the one being reported (off by 0.003
    to 0.007 on the arms checked) and depended on row order. 14 of the 186
    proteins span more than one category, so this was not hypothetical.

    Returns val[draw][cell], has[draw][cell], cell_fn[cell] and, for each
    protein, the indices of its cells: resampling stays at the protein level,
    and a sampled protein brings all of its cells with it.
    """
    pidx = {p: i for i, p in enumerate(proteins)}
    keys = sorted({(r["uniprot"], r["function"]) for r in rows
                   if r["spearman"] is not None and r["uniprot"] in pidx})
    cidx = {k: i for i, k in enumerate(keys)}
    cell_fn = np.zeros(len(keys), dtype=np.int64)
    cells_of: list[list[int]] = [[] for _ in proteins]
    for k, i in cidx.items():
        cell_fn[i] = fn_index[k[1]]
        cells_of[pidx[k[0]]].append(i)
    acc: dict[tuple[int, int], list[float]] = defaultdict(list)
    for r in rows:
        if r["spearman"] is None or r["uniprot"] not in pidx:
            continue
        acc[(int(r["draw"]), cidx[(r["uniprot"], r["function"])])].append(
            float(r["spearman"]))
    val = np.zeros((len(draws), len(keys)))
    has = np.zeros((len(draws), len(keys)))
    for di, d in enumerate(draws):
        for i in range(len(keys)):
            v = acc.get((d, i))
            if v:
                val[di, i] = st.mean(v)
                has[di, i] = 1.0
    return val, has, cell_fn, [np.array(c, dtype=np.int64) for c in cells_of]


def _replicate_score(val, has, cell_fn, cells_of, pick, n_fn: int) -> float | None:
    """Nested macro over the cells of the resampled proteins.

    With `pick` = every protein once this reproduces `nested_macro` exactly;
    `check_bootstrap_matches_point_estimate` asserts that.
    """
    if len(pick) == 0:
        return None
    sel = np.concatenate([cells_of[p] for p in pick])
    if sel.size == 0:
        return None
    per_draw = []
    for di in range(val.shape[0]):
        w = has[di][sel]
        if not w.any():
            continue
        sums = np.bincount(cell_fn[sel], weights=val[di][sel] * w, minlength=n_fn)
        cnts = np.bincount(cell_fn[sel], weights=w, minlength=n_fn)
        ok = cnts > 0
        if not ok.any():
            continue
        per_draw.append(float((sums[ok] / cnts[ok]).mean()))
    return float(np.mean(per_draw)) if per_draw else None


def check_bootstrap_matches_point_estimate(rows, tol: float = 1e-9) -> float:
    """Assert the unresampled replicate equals `nested_macro`; return the gap."""
    rows = [r for r in rows if r["spearman"] is not None]
    proteins = sorted({r["uniprot"] for r in rows})
    draws = sorted({int(r["draw"]) for r in rows})
    fn_index = {f: i for i, f in enumerate(sorted({r["function"] for r in rows}))}
    val, has, cell_fn, cells_of = _cell_matrix(rows, proteins, draws, fn_index)
    rep = _replicate_score(val, has, cell_fn, cells_of,
                           np.arange(len(proteins)), len(fn_index))
    pt = nested_macro(rows)
    gap = abs(rep - pt)
    assert gap < tol, f"bootstrap estimator != point estimate: {rep} vs {pt}"
    return gap


def paired_protein_bootstrap(rows_hi, rows_lo, n_boot: int = N_BOOT,
                             seed: int = BOOT_SEED) -> dict:
    """95% percentile CI for (hi - lo), resampling proteins with replacement.

    Both arms see the same resampled protein multiset in every replicate, and a
    protein brings all of its assays and all of its draws with it. Resampling
    episodes instead would treat the 3 draws of one assay as 3 independent
    observations and report an interval roughly sqrt(3) too narrow.
    """
    proteins = sorted({r["uniprot"] for r in rows_hi if r["spearman"] is not None}
                      & {r["uniprot"] for r in rows_lo if r["spearman"] is not None})
    draws = sorted({int(r["draw"]) for r in rows_hi + rows_lo if r["spearman"] is not None})
    if len(proteins) < MIN_PROTEINS_FOR_CI:
        return {"ci_lo": None, "ci_hi": None, "n_proteins": len(proteins),
                "n_boot": 0, "note": f"proteins<{MIN_PROTEINS_FOR_CI}; CI withheld"}
    # One index shared by both arms, built from the categories present, so a
    # main-benchmark comparison still spans the five selection types and a
    # post-cutoff one collapses to its single pseudo-category.
    fn_index = {f: i for i, f in enumerate(
        sorted({r["function"] for r in rows_hi + rows_lo
                if r["spearman"] is not None}))}
    n_fn = len(fn_index)
    vh, hh, fh, ch = _cell_matrix(rows_hi, proteins, draws, fn_index)
    vl, hl, fl, cl = _cell_matrix(rows_lo, proteins, draws, fn_index)
    rng = np.random.default_rng(seed)
    n = len(proteins)
    out = np.empty(n_boot)
    kept = 0
    for b in range(n_boot):
        pick = rng.integers(0, n, n)
        a = _replicate_score(vh, hh, fh, ch, pick, n_fn)
        c = _replicate_score(vl, hl, fl, cl, pick, n_fn)
        if a is None or c is None:
            continue
        out[kept] = a - c
        kept += 1
    if kept < n_boot // 2:
        return {"ci_lo": None, "ci_hi": None, "n_proteins": n, "n_boot": kept,
                "note": "too many degenerate replicates; CI withheld"}
    vals = np.sort(out[:kept])
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return {"ci_lo": float(lo), "ci_hi": float(hi), "n_proteins": n,
            "n_boot": int(kept), "note": ""}


# --------------------------------------------------------------------------
# matched comparison
# --------------------------------------------------------------------------

def scorable_cells(rows) -> set[str]:
    return {r["cell"] for r in rows if r["spearman"] is not None}


def restrict(rows, cells: set[str]):
    return [r for r in rows if r["cell"] in cells and r["spearman"] is not None]


def complete_assay_cells(arm_rows: list[list[dict]], n_draws: int = 3) -> set[str]:
    """Cells of assays for which every arm answered every one of the n draws."""
    sets = [scorable_cells(rs) for rs in arm_rows]
    common = set.intersection(*sets) if sets else set()
    by_assay: dict[str, set[int]] = defaultdict(set)
    cell_assay = {}
    for rs in arm_rows:
        for r in rs:
            cell_assay[r["cell"]] = (r["assay"], int(r["draw"]))
    for c in common:
        a, d = cell_assay[c]
        by_assay[a].add(d)
    keep_assays = {a for a, ds in by_assay.items() if len(ds) >= n_draws}
    return {c for c in common if cell_assay[c][0] in keep_assays}


def matched_delta(hi_name: str, hi_rows, lo_name: str, lo_rows,
                  scope: str, extra_cells: set[str] | None = None,
                  n_boot: int = N_BOOT, seed: int = BOOT_SEED) -> dict:
    """Rescore both arms on their common cells and bootstrap the difference."""
    cells = scorable_cells(hi_rows) & scorable_cells(lo_rows)
    if extra_cells is not None:
        cells &= extra_cells
    h, l = restrict(hi_rows, cells), restrict(lo_rows, cells)
    rec = {"scope": scope, "arm_hi": hi_name, "arm_lo": lo_name,
           "n_common_cells": len(cells),
           "n_common_assays": len({r["assay"] for r in h}),
           "rho_hi": None, "rho_lo": None, "delta": None,
           "ci_lo": None, "ci_hi": None, "n_proteins": 0, "n_boot": 0,
           "note": ""}
    if len(cells) < MIN_COMMON_CELLS:
        rec["note"] = f"common cells {len(cells)} < {MIN_COMMON_CELLS}; not reported"
        return rec
    a, b = nested_macro(h), nested_macro(l)
    rec.update(rho_hi=a, rho_lo=b, delta=(None if a is None or b is None else a - b))
    rec.update({k: v for k, v in paired_protein_bootstrap(h, l, n_boot, seed).items()})
    if rec["ci_lo"] is not None and rec["delta"] is not None:
        rec["ci_excludes_zero"] = bool(rec["ci_lo"] * rec["ci_hi"] > 0)
    else:
        rec["ci_excludes_zero"] = None
    return rec


# --------------------------------------------------------------------------
# site (leaderboard) data -- assay level only
# --------------------------------------------------------------------------

_site_cache = {}


def site_per_assay(size: str = "50") -> dict:
    if size not in _site_cache:
        _site_cache[size] = json.loads((SITE / "per_assay.json").read_text())["data"][size]
    return _site_cache[size]


def site_model_keys(size: str = "50") -> dict[str, str]:
    """model key -> kind ('llm' or 'base')."""
    kinds = {}
    for _assay, models in site_per_assay(size).items():
        for m, v in models.items():
            kinds.setdefault(m, v.get("k", "?"))
    return kinds


def site_rows(model_key: str, meta: dict, assays: set[str] | None = None) -> list[dict]:
    """Assay-level rows for one site entry, shaped like our episode rows.

    The site publishes one number per assay -- already the mean of the three
    draws -- so these rows carry `draw=0` and a cell id of `<assay>@site`. Any
    comparison against them is therefore assay-level, never episode-level, and
    the three-draw sensitivity analysis cannot constrain this side.
    """
    out = []
    for assay, models in site_per_assay().items():
        if assays is not None and assay not in assays:
            continue
        v = models.get(model_key)
        if not v or v.get("s") is None or assay not in meta:
            continue
        uni, fn = meta[assay]
        out.append({"cell": f"{assay}@site", "episode": assay, "assay": assay, "draw": 0,
                    "uniprot": uni, "function": fn, "spearman": float(v["s"]),
                    "status": "ok", "failure_kind": "", "arm": f"site:{model_key}",
                    "run_label": "site_v20260902", "model": model_key, "effort": "",
                    "condition": "R", "prompt_version": "", "prompt_sha": "",
                    "source": "site", "source_path": "data/pg_llm/site_v20260902/per_assay.json"})
    return out


# --------------------------------------------------------------------------
# writing
# --------------------------------------------------------------------------

def write_csv(path: Path, rows, columns=None) -> int:
    import csv as _csv
    import io as _io
    rows = list(rows)
    if not rows:
        pio.atomic_write_text(path, "")
        return 0
    cols = list(columns) if columns else list(dict.fromkeys(k for r in rows for k in r))
    buf = _io.StringIO()
    w = _csv.DictWriter(buf, cols, extrasaction="ignore", lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow({c: ("" if r.get(c) is None else r.get(c)) for c in cols})
    pio.atomic_write_text(path, buf.getvalue())
    return len(rows)


def write_json(path: Path, obj) -> Path:
    return pio.write_json(path, obj)


def write_text(path: Path, text: str) -> Path:
    return pio.atomic_write_text(path, text)


def f4(x) -> str:
    return "" if x is None else f"{x:.4f}"


def sha16(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]
