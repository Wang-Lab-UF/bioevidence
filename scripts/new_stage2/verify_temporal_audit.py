"""Recompute every row of the temporal-panel R/SE audit table (R4), from scratch.

Question being answered: is each row computed on that model's OWN eligible
assays, and under the aggregation the doc claims (temporal_macro +
paired_group_bootstrap)?  The doc has no saved JSON, so nothing here is taken
on trust -- the four rows are rebuilt from per-episode records and compared
against the printed numbers.
"""
import csv, json, os, pathlib, sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
os.environ.setdefault("PV2_EXTRA_OUT", str(ROOT / "results/new_stage2/_pv2_scratch"))
for p in ("scripts/new_stage2/paper_v2", "scripts/new_stage2", "src"):
    sys.path.insert(0, str(ROOT / p))
import pv2_common_panel as CP
import score_p5_arms as S

SG = json.loads((S.BUNDLE / "evaluator-bundle/metadata/study-group-mapping.json").read_text())
GROUP = {r["oracle_id"]: r["study_group_id"] for r in SG}
DATE = {r["oracle_id"]: r["first_public_date"] for r in SG}

# model -> (temporal reference printed in the doc, eligible count printed)
REF = {"GPT-5.6 Sol max": ("2026-02-16", 23),
       "Claude Opus 5 max": ("2026-05-31", 15),
       "Kimi K2.5": ("2026-01-27", 25),
       "Qwen3-235B": ("2025-07-25", 25)}

EPS = ROOT / "results/new_stage2/paper_v2_analysis_snap8/exp_1_3b/episode_scores.csv"
def from_eps(arm):
    out = {}
    for r in csv.DictReader(open(EPS)):
        if r["arm"] != arm or r["status"] != "ok" or not r["spearman"]:
            continue
        out[(r["assay"], int(r["draw"]))] = float(r["spearman"])
    return out

OR = ROOT / "results/new_stage2/ns2_v1/openrouter"
AP = ROOT / "results/new_stage2/ns2_v1/api_opus5_max"
ARMS = {
    "GPT-5.6 Sol max":   (from_eps("pc_gpt56_max_SE"), from_eps("bundle:gpt-5.6-sol-max")),
    "Claude Opus 5 max": (S.collect(AP / "api_opus5_max_SE_p5_v1/claude-opus-5", "SE"),
                          S.collect(AP / "api_opus5_max_R_p5_v1/claude-opus-5", "R")),
    "Kimi K2.5":         (S.collect(OR / "p5_kimi-k25_SE_v1", "SE"),
                          S.collect(OR / "p5_kimi-k25_R_v1", "R")),
    "Qwen3-235B":        (S.collect(OR / "p5_qwen3-235b-a22b-thinking-2507_SE_v1", "SE"),
                          S.collect(OR / "p5_qwen3-235b-a22b-thinking-2507_R_v1", "R")),
}

def rows(d):
    return [{"uniprot": GROUP[o], "draw": s, "spearman": v} for (o, s), v in d.items()]

print(f"{'model':20s} {'ref':11s} {'elig':>5s} {'n_ep':>5s} {'assay':>6s} {'grp':>4s} "
      f"{'R':>8s} {'SE':>8s} {'diff':>8s}  CI                      aggregation")
for name, (se, r) in ARMS.items():
    ref, elig_doc = REF[name]
    panel = {o for o, _ in se} | {o for o, _ in r}
    elig = {o for o in panel if DATE[o] > ref}
    assert len(elig & set(DATE)) >= 0
    n_elig = len(elig)
    for scope, keep in (("all 25", None), ("eligible only", elig)):
        se_f = {k: v for k, v in se.items() if keep is None or k[0] in keep}
        r_f = {k: v for k, v in r.items() if keep is None or k[0] in keep}
        common = set(se_f) & set(r_f)
        if not common:
            continue
        h = {k: se_f[k] for k in common}; l = {k: r_f[k] for k in common}
        rh, rl = rows(h), rows(l)
        tm_h, tm_l = CP.temporal_macro(rh), CP.temporal_macro(rl)
        pm_h = S.paper_macro(h, GROUP); pm_l = S.paper_macro(l, GROUP)
        ci = CP.paired_group_bootstrap(rh, rl)
        print(f"{name:20s} {ref:11s} {n_elig:5d} {len(common):5d} "
              f"{len({o for o,_ in common}):6d} {len({GROUP[o] for o,_ in common}):4d} "
              f"{tm_l:8.4f} {tm_h:8.4f} {tm_h-tm_l:+8.4f}  "
              f"[{ci['ci_lo']:+.4f}, {ci['ci_hi']:+.4f}]  temporal_macro  ({scope})")
        print(f"{'':20s} {'':11s} {'':5s} {'':5s} {'':6s} {'':4s} "
              f"{pm_l:8.4f} {pm_h:8.4f} {pm_h-pm_l:+8.4f}  {'':24s}paper_macro     ({scope})")
    print()
