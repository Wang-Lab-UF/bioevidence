#!/usr/bin/env python
"""Offline reproduction of the numbers reported in the additional analyses.

Only bundled CSV/JSON files are read: `results/new_stage2/additional_analyses/`
plus the candidate-level tables already used by `pv2_reproduce_updated.py`.
No raw model output, prompt, structure file, alignment or API access is needed.

Each analysis is checked twice:
  * against the frozen output of the original script (`additional_analyses/reference/`),
    to --tol, where such an output exists; and
  * against the reported value, at the precision it was reported to.

--bootstrap also recomputes every reported 95% interval (10,000 resamples,
seed 20260922; proteins as clusters on the main benchmark, study groups on the
temporal panels).

  R1  localisation vs biological information (L condition), Opus 5 medium, API
  R2  alternative evidence representations (table, card), Opus 5 medium, API
  R3  tokens, charges, latency and preprocessing core-hours
  R4  same-model R -> SE pairs on the original 25-assay temporal panel
  R5  structure-aware rank-fusion baseline (contact number), six models
  R6  Opus 5 max R -> SE on the new 69-assay temporal panel (frozen scores)
  GPT-6 Astra coverage and pattern-mixture sensitivity against VenusREM and GEMME
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import math
import os
import statistics
import sys
import tempfile
from pathlib import Path

os.environ.setdefault("PV2_EXTRA_OUT", tempfile.mkdtemp(prefix="pv2_extra_"))
import pv2_core as C                                   # noqa: E402
import pv2_common_panel as CP                          # noqa: E402
import pv2_reproduce_updated as RU                     # noqa: E402
from src import prompt as pg_prompt                    # noqa: E402

RESULTS = C.ROOT / "results/new_stage2"
RB = RESULTS / "additional_analyses"
REF = RB / "reference"
IDS = [f"M{i:02d}" for i in range(1, 51)]

# Batch-API list price per million tokens (input, output) for the model used.
BATCH_PRICE = (2.5, 12.5)

# Temporal references used for eligibility: an assay counts only if its exact
# scores were first public strictly after this date.
TEMPORAL_REF = {"Qwen3-235B-Thinking": "2025-07-25",   # open weights released
                "Kimi K2.5": "2026-01-27",             # open weights released
                "Claude Opus 4.8": "2026-02-01",       # cutoff reported before Feb 2026
                "GPT-5.6 Sol": "2026-02-16",           # reported knowledge cutoff
                "Claude Opus 5": "2026-05-31"}         # reported May 2026; month end

csv_rows = RU.csv_rows


class Checker:
    def __init__(self, tol: float):
        self.tol, self.n, self.largest, self.intervals = tol, 0, 0.0, []

    def exact(self, actual, expected, label):
        gap = abs(float(actual) - float(expected))
        if not math.isfinite(gap) or gap > self.tol:
            raise AssertionError(f"{label}: {actual!r} != {expected!r} (gap {gap:.3g})")
        self.largest = max(self.largest, gap)
        self.n += 1

    def printed(self, actual, expected: str, label):
        """`expected` as reported, e.g. '+0.0401' or '28.76'."""
        text = expected.replace("−", "-").replace("+", "")
        dp = len(text.split(".")[1]) if "." in text else 0
        if abs(float(actual) - float(text)) > 0.5 * 10 ** -dp + 1e-9:
            raise AssertionError(f"{label}: {actual!r} does not round to {expected}")
        self.n += 1

    def count(self, actual, expected, label):
        if int(actual) != int(expected):
            raise AssertionError(f"{label}: {actual} != {expected}")
        self.n += 1


# --------------------------------------------------------------------------
# R1 / R2: main benchmark, rankings + bundled exact fitness
# --------------------------------------------------------------------------

def pilot_rows(candidates, info):
    ranks = collections.defaultdict(dict)
    for r in csv_rows(RB / "r1r2_rankings.csv.gz"):
        ranks[(r["arm"], r["cell"])][r["candidate"]] = int(r["rank"])
    rows = collections.defaultdict(list)
    for r in csv_rows(RB / "r1r2_outcomes.csv"):
        arm, cell = r["arm"], r["cell"]
        assert cell in info, ("no protein/function metadata", cell)
        rho = None
        if r["scorable"] == "1":
            rank = ranks[(arm, cell)]
            assert set(rank) == set(IDS) and set(rank.values()) == set(range(1, 51)), (arm, cell)
            truth = [candidates[(cell, m)]["fitness"] for m in IDS]
            rho = pg_prompt.spearman([-rank[m] for m in IDS], truth)
            rho = rho if math.isfinite(rho) else None
        else:
            assert (arm, cell) not in ranks
        rows[arm.removeprefix("opus5_api_med_")].append(
            {**info[cell], "episode": cell, "spearman": rho, "outcome": r["outcome"]})
    return rows


def check_r1_r2(ck, args, candidates, info):
    print("R1/R2 (Opus 5 medium, API):", flush=True)
    rows = pilot_rows(candidates, info)
    ref = json.loads((REF / "additional_pilot_results.json").read_text())["by_parser"]["audited"]
    for arm, s in ref["arms"].items():
        scorable = [r for r in rows[arm] if r["spearman"] is not None]
        ck.count(len(rows[arm]), s["n_cells"], f"R1/R2 {arm} cells")
        ck.count(len(scorable), s["n_scorable"], f"R1/R2 {arm} scorable")
        ck.count(sum(r["outcome"] == "safety_block" for r in rows[arm]), s["n_refused"],
                 f"R1/R2 {arm} refused")
        ck.exact(C.nested_macro(scorable), s["own_coverage_rho"], f"R1/R2 {arm} own rho")

    # R1: additive decomposition on the episodes all of R, L and SE answered.
    t = ref["decomposition_on_triple_common"]
    cells = set.intersection(*(C.scorable_cells(rows[a]) for a in ("R", "L", "SE")))
    r3 = {a: C.restrict(rows[a], cells) for a in ("R", "L", "SE")}
    rho = {a: C.nested_macro(r3[a]) for a in r3}
    ck.count(len(cells), t["n_common_cells"], "R1 common episodes")
    ck.count(len({r["uniprot"] for r in r3["R"]}), t["n_proteins"], "R1 proteins")
    ck.count(len(cells), 284, "R1 printed episodes")
    ck.count(t["n_proteins"], 88, "R1 printed proteins")
    for a, shown in (("R", "0.3464"), ("L", "0.3612"), ("SE", "0.4434")):
        ck.exact(rho[a], t["rho"][a], f"R1 rho {a}")
        ck.printed(rho[a], shown, f"R1 rho {a} (printed)")
    gain = rho["SE"] - rho["R"]
    for hi, lo, key, shown, ci, share in (
            ("L", "R", "localisation", "+0.0148", ("−0.0059", "+0.0345"), "15.2"),
            ("SE", "L", "payload", "+0.0822", ("+0.0529", "+0.1083"), "84.8"),
            ("SE", "R", "total", "+0.0970", ("+0.0659", "+0.1313"), "100.0")):
        d = rho[hi] - rho[lo]
        ck.printed(d, shown, f"R1 {hi}-{lo}")
        ck.printed(100 * d / gain, share, f"R1 {hi}-{lo} share %")
        if args.bootstrap:
            b = C.paired_protein_bootstrap(r3[hi], r3[lo], C.N_BOOT, C.BOOT_SEED)
            ck.exact(b["ci_lo"], t[f"ci_{key}"][0], f"R1 {hi}-{lo} CI low")
            ck.exact(b["ci_hi"], t[f"ci_{key}"][1], f"R1 {hi}-{lo} CI high")
            ck.printed(b["ci_lo"], ci[0], f"R1 {hi}-{lo} CI low (printed)")
            ck.printed(b["ci_hi"], ci[1], f"R1 {hi}-{lo} CI high (printed)")
            ck.intervals.append({"analysis": "R1", "comparison": f"{hi} - {lo}", "delta": d,
                                 "ci_lo": b["ci_lo"], "ci_hi": b["ci_hi"],
                                 "n_episodes": len(cells)})
        print(f"  R1 {hi}-{lo}: {d:+.4f} ({100 * d / gain:.1f}% of SE-R) on {len(cells)} episodes",
              flush=True)

    # R2: each representation against the original SE on their own common episodes.
    frozen = {c["comparison"]: c for c in ref["comparisons"]}
    for arm, n, shown, ci in (("table", 118, "+0.0052", ("−0.0120", "+0.0187")),
                              ("card", 116, "+0.0142", ("−0.0039", "+0.0350"))):
        res = C.matched_delta(arm, rows[arm], "SE", rows["SE"], "matched_shared_coverage",
                              n_boot=C.N_BOOT if args.bootstrap else 1)
        f = frozen[f"{arm} - SE"]
        ck.count(res["n_common_cells"], f["n_common_cells"], f"R2 {arm} episodes")
        ck.count(res["n_common_cells"], n, f"R2 {arm} episodes (printed)")
        ck.exact(res["delta"], f["delta"], f"R2 {arm}-SE")
        ck.printed(res["delta"], shown, f"R2 {arm}-SE (printed)")
        if args.bootstrap:
            for k, s in (("ci_lo", ci[0]), ("ci_hi", ci[1])):
                ck.exact(res[k], f[k], f"R2 {arm}-SE {k}")
                ck.printed(res[k], s, f"R2 {arm}-SE {k} (printed)")
            ck.intervals.append({"analysis": "R2", "comparison": f"{arm} - SE",
                                 "delta": res["delta"], "ci_lo": res["ci_lo"],
                                 "ci_hi": res["ci_hi"], "n_episodes": res["n_common_cells"]})
        print(f"  R2 {arm}-SE: {res['delta']:+.4f} on {res['n_common_cells']} episodes", flush=True)


# --------------------------------------------------------------------------
# R3: cost
# --------------------------------------------------------------------------

def check_r3(ck):
    print("R3 (cost):", flush=True)
    usage = csv_rows(RB / "r3_usage.csv")
    for arm, shown in (("R", ("6.008", "1.099", "28.76")), ("SE", ("11.688", "0.713", "38.14"))):
        rows = [r for r in usage if r["arm"] == f"opus5_api_med_{arm}"]
        ck.count(len(rows), 324, f"R3 {arm} requests")
        tin = sum(int(r["input_tokens"]) for r in rows)
        tout = sum(int(r["output_tokens"]) for r in rows)
        charge = tin / 1e6 * BATCH_PRICE[0] + tout / 1e6 * BATCH_PRICE[1]
        ck.printed(tin / 1e6, shown[0], f"R3 {arm} input Mtok")
        ck.printed(tout / 1e6, shown[1], f"R3 {arm} output Mtok")
        ck.printed(charge, shown[2], f"R3 {arm} charge USD")
        print(f"  R3 {arm}: {tin:,} in / {tout:,} out tokens, ${charge:.2f} (refusals included)",
              flush=True)
    probe = csv_rows(RB / "r3_latency_probe.csv")
    for arm, shown in (("R", "34.8"), ("SE", "28.0")):
        lat = [float(r["latency_s"]) for r in probe
               if r["arm"] == f"opus5_direct_med_{arm}" and r["outcome"] == "completed"]
        ck.count(len(lat), 10, f"R3 {arm} completed latency requests")
        ck.printed(statistics.median(lat), shown, f"R3 {arm} median latency")
        print(f"  R3 {arm}: median latency {statistics.median(lat):.2f} s over {len(lat)} completed",
              flush=True)
    pre = [r for r in csv_rows(RB / "r3_preprocessing.csv") if r["counted"] == "1"]
    for panel, shown in (("main", "5.4"), ("temporal25", "225")):
        coreh = sum(int(r["cpu_time_s"]) for r in pre if r["panel"] == panel) / 3600
        ck.printed(coreh, shown, f"R3 {panel} core-hours")
        print(f"  R3 {panel}: {coreh:.2f} allocated CPU core-hours", flush=True)


# --------------------------------------------------------------------------
# R4 / R6: temporal panels, per-episode scores, study groups as clusters
# --------------------------------------------------------------------------

def episode_scores(path):
    out = collections.defaultdict(dict)
    for r in csv_rows(path):
        if r["spearman"] != "":
            out[r["arm"]][(r["oracle_id"], int(r["seed"]))] = (r["study_group"], float(r["spearman"]))
    return out


def temporal_rows(scores, keys):
    return [{"uniprot": scores[k][0], "draw": k[1], "spearman": scores[k][1]} for k in sorted(keys)]


def temporal_pair(ck, args, label, se, r, keep, n, rho_r, rho_se, delta, ci, analysis="R4"):
    common = {k for k in se if k[0] in keep} & {k for k in r if k[0] in keep}
    hi, lo = temporal_rows(se, common), temporal_rows(r, common)
    a, b = CP.temporal_macro(lo), CP.temporal_macro(hi)
    ck.count(len(common), n, f"{analysis} {label} common episodes")
    ck.printed(a, rho_r, f"{analysis} {label} R")
    ck.printed(b, rho_se, f"{analysis} {label} SE")
    ck.printed(b - a, delta, f"{analysis} {label} SE-R")
    rec = {"analysis": analysis, "comparison": f"{label} SE - R", "delta": b - a,
           "n_episodes": len(common), "rho_R": a, "rho_SE": b}
    if args.bootstrap:
        boot = CP.paired_group_bootstrap(hi, lo)
        ck.printed(boot["ci_lo"], ci[0], f"{analysis} {label} CI low")
        ck.printed(boot["ci_hi"], ci[1], f"{analysis} {label} CI high")
        rec.update(ci_lo=boot["ci_lo"], ci_hi=boot["ci_hi"], n_groups=boot["n_groups"])
        ck.intervals.append(rec)
    print(f"  {analysis} {label}: {a:.4f} -> {b:.4f}, {b - a:+.4f} on {len(common)} episodes",
          flush=True)
    return rec


def check_r4(ck, args):
    print("R4 (original 25-assay temporal panel):", flush=True)
    date = {r["oracle_id"]: r["first_public_date"] for r in csv_rows(RB / "r4_assays.csv")}
    ck.count(len(date), 25, "R4 assays")
    assert min(date.values()) == "2026-02-09" and max(date.values()) == "2026-07-10"
    s = episode_scores(RB / "r4_episode_scores.csv")
    # GPT-5.6 Sol pairs the bundled SE arm with the benchmark's published R values.
    sol = collections.defaultdict(dict)
    for r in csv_rows(RESULTS / "paper_v2_analysis_snap10/exp_1_3b/episode_scores.csv"):
        if r["status"] == "ok" and r["spearman"]:
            sol[r["arm"]][(r["assay"], int(r["draw"]))] = (r["uniprot"], float(r["spearman"]))
    pairs = [
        ("Qwen3-235B-Thinking", s["qwen3_235b_SE"], s["qwen3_235b_R"], 25, 64,
         "0.0655", "0.2290", "+0.1635", ("+0.0927", "+0.2479")),
        ("Claude Opus 4.8", s["opus48_max_SE"], s["opus48_max_R"], 25, 59,
         "0.1027", "0.2383", "+0.1356", ("+0.0613", "+0.2116")),
        ("Kimi K2.5", s["kimi_k25_SE"], s["kimi_k25_R"], 25, 75,
         "0.1835", "0.2892", "+0.1057", ("+0.0500", "+0.1631")),
        ("GPT-5.6 Sol", sol["pc_gpt56_max_SE"], sol["bundle:gpt-5.6-sol-max"], 23, 69,
         "0.3514", "0.3874", "+0.0360", ("+0.0106", "+0.0622")),
        ("Claude Opus 5", s["opus5_max_SE"], s["opus5_max_R"], 15, 39,
         "0.3126", "0.3690", "+0.0565", ("−0.0120", "+0.1299")),
    ]
    for label, se, r, n_elig, n, rr, rs, d, ci in pairs:
        keep = {o for o, day in date.items() if day > TEMPORAL_REF[label]}
        ck.count(len(keep), n_elig, f"R4 {label} eligible assays")
        temporal_pair(ck, args, label, se, r, keep, n, rr, rs, d, ci)
    # The two open-weight rows also match the original script's frozen JSON.
    frozen = json.loads((REF / "p5_openrouter_ci.json").read_text())["models"]
    for key, label, arm in (("kimi-k25", "Kimi K2.5", "kimi_k25"),
                            ("qwen3-235b-thinking", "Qwen3-235B-Thinking", "qwen3_235b")):
        c = next(x for x in frozen[key]["contrasts"] if x["scope"] == "common_set")
        common = set(s[f"{arm}_SE"]) & set(s[f"{arm}_R"])
        ck.exact(round(CP.temporal_macro(temporal_rows(s[f"{arm}_R"], common)), 4), c["rho_r"],
                 f"R4 {label} frozen R")
        ck.exact(round(CP.temporal_macro(temporal_rows(s[f"{arm}_SE"], common)), 4), c["rho_se"],
                 f"R4 {label} frozen SE")


def check_r6(ck, args):
    print("R6 (new 69-assay temporal panel, frozen per-episode scores):", flush=True)
    rows = list(csv_rows(RB / "r6_episode_scores.csv"))
    episodes = {(r["oracle_id"], int(r["seed"])) for r in rows}
    ck.count(len(episodes), 207, "R6 episodes")
    ck.count(len({o for o, _ in episodes}), 69, "R6 assays")
    ck.count(len({r["study_group"] for r in rows}), 19, "R6 study groups")
    s = episode_scores(RB / "r6_episode_scores.csv")
    ck.count(len(s["opus5_max_R"]), 137, "R6 R scorable")
    ck.count(len(s["opus5_max_SE"]), 197, "R6 SE scorable")
    ck.printed(CP.temporal_macro(temporal_rows(s["opus5_max_R"], s["opus5_max_R"])), "0.2466",
               "R6 R own coverage")
    keep = {o for o, _ in episodes}
    temporal_pair(ck, args, "Claude Opus 5 (new panel)", s["opus5_max_SE"], s["opus5_max_R"],
                  keep, 133, "0.2452", "0.2854", "+0.0401", ("+0.0216", "+0.0592"), "R6")


# --------------------------------------------------------------------------
# R5: structural readout fused with the evolutionary readout
# --------------------------------------------------------------------------

R5_PAIRS = [("Claude Haiku 4.5", "haiku_med_SE", "haiku_med_R"),
            ("Claude Opus 4.7", "opus47_med_SE", "opus47_med_R"),
            ("GPT-5.5", "gpt55_med_SE", "gpt55_med_R"),
            ("Claude Opus 4.8", "opus48_med_SE", "opus48_med_R"),
            ("GPT-5.6 Sol", "gpt56_med_SE", "gpt56_med_R"),
            ("Claude Opus 5", "opus5_max_SE", "site_opus5_max_R")]
R5_PRINTED = {  # model: (SE_ro, R + SE_ro, SE, SE - (R + SE_ro), CI)
    "Claude Haiku 4.5": ("0.3852", "0.3548", "0.3017", "-0.0532", ("-0.0795", "-0.0301")),
    "Claude Opus 4.7": ("0.3836", "0.3605", "0.3124", "-0.0481", ("-0.0700", "-0.0268")),
    "GPT-5.5": ("0.3820", "0.3878", "0.4032", "+0.0153", ("-0.0072", "+0.0362")),
    "Claude Opus 4.8": ("0.3868", "0.4233", "0.3951", "-0.0282", ("-0.0463", "-0.0105")),
    "GPT-5.6 Sol": ("0.3827", "0.4335", "0.4486", "+0.0150", ("-0.0023", "+0.0309")),
    "Claude Opus 5": ("0.3886", "0.4804", "0.5173", "+0.0368", ("+0.0219", "+0.0508"))}
R5_METHODS = ("R", "SE", "S_ro", "E_ro", "SE_ro", "F_R_S", "F_R_E", "F_R_SE")
ALPHA = 0.5


def structure_scores(candidates):
    """S_ro = -sum(contact number) over all mutated sites; undefined if any site lacks it."""
    sites = collections.defaultdict(list)
    for r in csv_rows(RB / "r5_structure_sites.csv.gz"):
        sites[(r["cell"], r["candidate"])].append(r)
    out = {}
    for key, cand in candidates.items():
        rs = sites[key]
        expected = {int(m[1:-1]) for m in cand["variant"].split(":")}
        assert {int(r["position"]) for r in rs} == expected and len(rs) == len(expected), key
        if all(r["contact_number"] != "" for r in rs):
            out[key] = -sum(int(r["contact_number"]) for r in rs)
    return out


def check_r5(ck, args, candidates, rankings, info):
    print("R5 (structure-aware fusion, contact number):", flush=True)
    s_ro = structure_scores(candidates)
    panel = {r["model"]: r for r in csv_rows(REF / "r5_fusion_structure_panel.csv")}
    contrasts = {(r["model"], r["baseline"]): r for r in csv_rows(REF / "r5_fusion_structure_contrasts.csv")}
    episodes = []
    for model, se_arm, r_arm in R5_PAIRS:
        common = sorted({c for a, c in rankings if a == se_arm} & {c for a, c in rankings if a == r_arm})
        acc = {m: [] for m in R5_METHODS}
        for cell in common:
            keep = [m for m in IDS if (cell, m) in s_ro]
            if len(keep) < 3:
                continue

            def pos(key):
                return {m: i + 1 for i, m in enumerate(sorted(keep, key=key))}
            p_r = pos(lambda m: rankings[(r_arm, cell)][m])
            p_se = pos(lambda m: rankings[(se_arm, cell)][m])
            p_s = pos(lambda m: (-s_ro[(cell, m)], m))
            p_e = pos(lambda m: (-candidates[(cell, m)]["s_evidence"], m))
            se_ro = {m: -(ALPHA * p_s[m] + (1 - ALPHA) * p_e[m]) for m in keep}
            p_sero = pos(lambda m: (-se_ro[m], m))
            score = {"R": {m: -p_r[m] for m in keep}, "SE": {m: -p_se[m] for m in keep},
                     "S_ro": {m: -p_s[m] for m in keep}, "E_ro": {m: -p_e[m] for m in keep},
                     "SE_ro": se_ro}
            for name, other in (("F_R_S", p_s), ("F_R_E", p_e), ("F_R_SE", p_sero)):
                score[name] = {m: -(ALPHA * p_r[m] + (1 - ALPHA) * other[m]) for m in keep}
            truth = [candidates[(cell, m)]["fitness"] for m in keep]
            for name in R5_METHODS:
                rho = pg_prompt.spearman([score[name][m] for m in keep], truth)
                if math.isfinite(rho):
                    acc[name].append({**info[cell], "spearman": rho})
        rho = {m: C.nested_macro(acc[m]) for m in R5_METHODS}
        ref = panel[model]
        ck.count(len(acc["R"]), ref["n_common_cells"], f"R5 {model} episodes")
        ck.count(len({r["uniprot"] for r in acc["R"]}), ref["n_proteins"], f"R5 {model} proteins")
        for m in R5_METHODS:
            ck.exact(rho[m], ref[f"rho_{m}"], f"R5 {model} {m}")
        shown = R5_PRINTED[model]
        for value, s, what in ((rho["SE_ro"], shown[0], "SE_ro"), (rho["F_R_SE"], shown[1], "R+SE_ro"),
                               (rho["SE"], shown[2], "SE"),
                               (rho["SE"] - rho["F_R_SE"], shown[3], "SE-(R+SE_ro)")):
            ck.printed(value, s, f"R5 {model} {what} (printed)")
        if args.bootstrap:
            for base in ("F_R_E", "F_R_SE"):
                res = C.matched_delta("SE", acc["SE"], base, acc[base], "r5")
                c = contrasts[(model, base)]
                for k in ("delta", "ci_lo", "ci_hi"):
                    ck.exact(res[k], c["delta_SE_minus_baseline" if k == "delta" else k],
                             f"R5 {model} SE-{base} {k}")
                if base == "F_R_SE":
                    ck.printed(res["ci_lo"], shown[4][0], f"R5 {model} CI low (printed)")
                    ck.printed(res["ci_hi"], shown[4][1], f"R5 {model} CI high (printed)")
                    ck.intervals.append({"analysis": "R5", "comparison": f"{model} SE - (R + SE_ro)",
                                         "delta": res["delta"], "ci_lo": res["ci_lo"],
                                         "ci_hi": res["ci_hi"], "n_episodes": len(acc["R"])})
        episodes.append(len(acc["R"]))
        print(f"  R5 {model}: SE_ro {rho['SE_ro']:.4f}, R+SE_ro {rho['F_R_SE']:.4f}, "
              f"SE {rho['SE']:.4f} on {len(acc['R'])} episodes", flush=True)
    assert (min(episodes), max(episodes)) == (514, 592), episodes


# --------------------------------------------------------------------------
# GPT-6 Astra: coverage and pattern-mixture sensitivity against specialists
# --------------------------------------------------------------------------

GPT6_PRINTED = {  # specialist: {delta or "observed": (n, delta, ci_lo, ci_hi)}
    "VenusREM": {"observed": (261, "-0.007", "-0.045", "+0.032"),
                 0.0: (609, "-0.002", "-0.015", "+0.012"),
                 0.02: (609, "-0.014", "-0.027", "-0.000"),
                 0.03: (609, "-0.020", "-0.033", "-0.006"),
                 0.05: (609, "-0.032", "-0.045", "-0.018")},
    "GEMME": {"observed": (267, "+0.075", "+0.034", "+0.115"),
              0.0: (618, "+0.029", "+0.014", "+0.047"),
              0.02: (618, "+0.017", "+0.001", "+0.035"),
              0.03: (618, "+0.011", "-0.006", "+0.030"),
              0.05: (618, "-0.001", "-0.019", "+0.019")}}


def check_gpt6(ck, args):
    """Same rule as verify_gpt6_pattern_mixture.py: only never-collected episodes
    are imputed (as the specialist's own score minus delta); collected failures
    stay excluded."""
    print("GPT-6 Astra (coverage and pattern-mixture sensitivity):", flush=True)
    by_arm = collections.defaultdict(list)
    for r in csv_rows(RESULTS / "paper_v2_analysis_snap10/exp_1_3a/episode_scores.csv"):
        by_arm[r["arm"]].append({"cell": r["cell"], "assay": r["assay"], "draw": int(r["draw"]),
                                 "uniprot": r["uniprot"], "function": r["function"],
                                 "status": r["status"],
                                 "spearman": float(r["spearman"]) if r["spearman"] else None})
    g_rows = by_arm["gpt6_max_SE"]
    scored = {r["cell"]: r for r in g_rows if r["spearman"] is not None}
    landed = {r["cell"] for r in g_rows}
    expected = max(len(v) for v in by_arm.values())
    for actual, n, what in ((expected, 651, "targeted"), (len(landed), 300, "collected"),
                            (len(scored), 267, "scorable"),
                            (expected - len(landed), 351, "uncollected"),
                            (len(landed) - len(scored), 33, "collected failures")):
        ck.count(actual, n, f"GPT-6 {what}")

    def contrast(hi, lo):
        cells = sorted(set(hi) & set(lo))
        rh, rl = [hi[c] for c in cells], [lo[c] for c in cells]
        res = {"n": len(cells), "delta": C.nested_macro(rh) - C.nested_macro(rl)}
        if args.bootstrap:
            b = C.paired_protein_bootstrap(rh, rl)
            res.update(ci_lo=b["ci_lo"], ci_hi=b["ci_hi"])
        return res

    frozen = {d: json.loads((REF / f"gpt6_pattern_mixture_delta{d}.json").read_text())["contrasts"]
              for d in ("0.02", "0.03", "0.05")}
    for spec, printed in GPT6_PRINTED.items():
        so = {r["cell"]: r for r in by_arm[f"spec:{spec}"] if r["spearman"] is not None}
        for key, (n, d, lo, hi) in printed.items():
            if key == "observed":
                res = contrast(scored, so)
                ref = frozen["0.05"][spec]["observed (collected only)"]
            else:
                g, s = dict(scored), {c: so[c] for c in so if c in scored}
                for cell, srow in so.items():
                    if cell not in landed:
                        s[cell] = srow
                        g[cell] = dict(srow, spearman=srow["spearman"] - key)
                res = contrast(g, s)
                ref = (frozen["0.05"][spec]["A: uncollected = tie"] if key == 0.0
                       else frozen[f"{key:.2f}"][spec][f"B: uncollected -{key}"])
            label = f"GPT-6 - {spec} ({key})"
            ck.count(res["n"], n, f"{label} episodes")
            ck.count(res["n"], ref["n_common"], f"{label} episodes (frozen)")
            ck.exact(res["delta"], ref["delta"], label)
            ck.printed(res["delta"], d, f"{label} (printed)")
            if args.bootstrap:
                for k, shown in (("ci_lo", lo), ("ci_hi", hi)):
                    ck.exact(res[k], ref[k], f"{label} {k}")
                    ck.printed(res[k], shown, f"{label} {k} (printed)")
                ck.intervals.append({"analysis": "GPT-6", "comparison": label, "delta": res["delta"],
                                     "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"],
                                     "n_episodes": res["n"]})
            print(f"  GPT-6 - {spec}, {key if key == 'observed' else f'delta {key}'}: "
                  f"{res['delta']:+.4f} on {res['n']} episodes", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bootstrap", action="store_true", help="recompute and verify the reported CIs")
    ap.add_argument("--tol", type=float, default=1e-12)
    ap.add_argument("--out", type=Path, default=Path("reproduced/additional_verification.json"))
    args = ap.parse_args()
    candidates, rankings, info = RU.load_inputs()
    ck = Checker(args.tol)
    check_r1_r2(ck, args, candidates, info)
    check_r3(ck)
    check_r4(ck, args)
    check_r5(ck, args, candidates, rankings, info)
    check_r6(ck, args)
    check_gpt6(ck, args)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps({
        "checks": ck.n, "max_absolute_error_vs_frozen": ck.largest, "tolerance": args.tol,
        "bootstrap_recomputed": args.bootstrap, "intervals": ck.intervals,
        "input_scope": "bundled compact CSV/JSON only; no raw responses, prompts or labels "
                       "of the temporal panels"}, indent=2) + "\n")
    print(f"PASS: {ck.n} checks, maximum error vs frozen outputs {ck.largest:.3g}; "
          f"{len(ck.intervals)} intervals recomputed. Wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
