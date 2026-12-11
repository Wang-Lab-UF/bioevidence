#!/usr/bin/env python
"""Which directory on disk is which arm of the plan, and which arms an
experiment needs.

The web plan names arms by run id (N1 ... N16, P1, P4 ...). Nothing on disk
carries that id, so the mapping lives here and only here; every table the
package emits prints the run id beside the path so a number can be walked back
to the records it came from.

`roots` is a list because three arms were sharded across accounts (Opus 5 max
SE) or across two panels (GPT-6 Astra). Shards are merged by episode, earlier
roots win, and any episode that is scorable in more than one shard is reported
as a duplicate in `paper_data_quality_warnings.csv` rather than silently
deduplicated.
"""
from __future__ import annotations

NS2 = "results/new_stage2/ns2_v1"

# --------------------------------------------------------------------------
# arms we ran ourselves
# --------------------------------------------------------------------------
#: key -> dict(run_id, label, model, effort, condition, benchmark, roots, expected)
ARMS: dict[str, dict] = {}


def _arm(key, run_id, label, model, effort, cond, roots, benchmark="main",
         expected=651, run_labels=(), note=""):
    ARMS[key] = dict(key=key, run_id=run_id, label=label, model=model, effort=effort,
                     condition=cond, roots=list(roots), benchmark=benchmark,
                     expected=expected, run_labels=list(run_labels), note=note,
                     source="ours")


# --- GPT-5.6 Sol, the anchor family ---------------------------------------
for _c in ("R", "S", "E", "SE"):
    _arm(f"gpt56_med_{_c}", "P1", f"GPT-5.6 Sol · medium · {_c}", "gpt-5.6-sol",
         "medium", _c, [f"{NS2}/p1/p1_anchor_medium_v1/gpt-5.6-sol"],
         run_labels=["p1_anchor_medium_v1"])
_arm("gpt56_med_SH", "P2", "GPT-5.6 Sol · medium · SH (shuffled)", "gpt-5.6-sol",
     "medium", "SH", [f"{NS2}/p2/p2_shuffled_medium_v1/gpt-5.6-sol"],
     run_labels=["p2_shuffled_medium_v1"])
_arm("gpt56_low_SE", "P3", "GPT-5.6 Sol · low · SE", "gpt-5.6-sol", "low", "SE",
     [f"{NS2}/p3/p3_se_low_v1/gpt-5.6-sol"], run_labels=["p3_se_low_v1"])
_arm("gpt56_max_SE", "P4", "GPT-5.6 Sol · max · SE", "gpt-5.6-sol", "max", "SE",
     [f"{NS2}/p4/p4_gpt56_max_teammate_v1/gpt-5.6-sol"],
     run_labels=["p4_gpt56_max_teammate_v1"])

# --- dose gradient (experiment 1.2) ---------------------------------------
_arm("dose25", "N1", "GPT-5.6 Sol · medium · SE 25%", "gpt-5.6-sol", "medium", "SE",
     [f"{NS2}/v2/n1_gpt56_medium_se25_v1/gpt-5.6-sol"], run_labels=["n1_gpt56_medium_se25_v1"])
_arm("dose50", "N2", "GPT-5.6 Sol · medium · SE 50%", "gpt-5.6-sol", "medium", "SE",
     [f"{NS2}/v2/n2_gpt56_medium_se50_v1/gpt-5.6-sol"], run_labels=["n2_gpt56_medium_se50_v1"])
_arm("dose75", "N3", "GPT-5.6 Sol · medium · SE 75%", "gpt-5.6-sol", "medium", "SE",
     [f"{NS2}/v2/n3_gpt56_medium_se75_v1/gpt-5.6-sol"], run_labels=["n3_gpt56_medium_se75_v1"])

# --- Claude ----------------------------------------------------------------
# Only the two OLD-header shards. They carry the same prompt text, cover
# 327 + 324 = 651 episodes with zero overlap, and so give the full benchmark
# under a single prompt version. p4_opus5_max_corrected_v2 re-ran 431 of those
# same episodes under the CORRECTED header and contributes no episode of its
# own; merging it in would have produced a number built from 431 cells of one
# prompt version and 220 of another, which is exactly what the project rule
# "every reported number is tied to one prompt version" forbids. The records
# carry prompt_version=None, so nothing would have flagged it downstream —
# it only surfaced because the two shards disagree on every single shared
# cell (357 both-scorable pairs, median |dRho| 0.033, none identical).
_arm("opus5_max_SE", "P4", "Claude Opus 5 · max · SE", "claude-opus-5", "max", "SE",
     [f"{NS2}/p4/p4_opus5_account2_v2/claude-opus-5",
      f"{NS2}/p4/p4_opus5_v1/claude-opus-5"],
     run_labels=["p4_opus5_account2_v2", "p4_opus5_v1"],
     note="two account shards, old header, disjoint, 651 total")
_arm("opus5_med_R", "N14", "Claude Opus 5 · medium · R", "claude-opus-5", "medium", "R",
     [f"{NS2}/v2/n14_opus5_medium_r_v1/claude-opus-5"], run_labels=["n14_opus5_medium_r_v1"])
_arm("opus48_low_SE", "N4", "Claude Opus 4.8 · low · SE", "claude-opus-4-8", "low", "SE",
     [f"{NS2}/v2/n4_opus48_low_se_v1/claude-opus-4-8"], run_labels=["n4_opus48_low_se_v1"])
# Experiment 17: the self-run R side for Opus 4.8. Until it existed, every Opus 4.8
# comparison had to borrow the site's R, which the channel calibration shows is
# 0.04-0.06 higher than our CLI on the same model and effort -- so those diffs were
# lower bounds. Three parts (a/b/c) were run by three people into ONE run_label, split
# by assay so all three draws of an assay stay together; they merge by episode with no
# overlap, so nothing needs reconciling here.
_arm("opus48_med_R", "N17", "Claude Opus 4.8 · medium · R", "claude-opus-4-8", "medium", "R",
     [f"{NS2}/v2/n17_opus48_medium_r_v1/claude-opus-4-8"],
     run_labels=["n17_opus48_medium_r_v1"],
     note="run as three assay-disjoint parts a/b/c under one run_label")
_arm("opus48_med_SE", "N5", "Claude Opus 4.8 · medium · SE", "claude-opus-4-8", "medium", "SE",
     [f"{NS2}/v2/n5_opus48_medium_se_v1/claude-opus-4-8"], run_labels=["n5_opus48_medium_se_v1"])
_arm("opus47_med_SE", "N10", "Claude Opus 4.7 · medium · SE", "claude-opus-4-7", "medium", "SE",
     [f"{NS2}/v2/n10_opus47_medium_se_v1/claude-opus-4-7"], run_labels=["n10_opus47_medium_se_v1"])
_arm("opus47_med_R", "N11", "Claude Opus 4.7 · medium · R", "claude-opus-4-7", "medium", "R",
     [f"{NS2}/v2/n11_opus47_medium_r_v1/claude-opus-4-7"], run_labels=["n11_opus47_medium_r_v1"])
_arm("haiku_med_SE", "N8", "Claude Haiku 4.5 · medium · SE", "claude-haiku-4-5-20251001",
     "medium", "SE", [f"{NS2}/v2/n8_haiku45_medium_se_v1/claude-haiku-4-5-20251001"],
     run_labels=["n8_haiku45_medium_se_v1"])
_arm("haiku_med_R", "N9", "Claude Haiku 4.5 · medium · R", "claude-haiku-4-5-20251001",
     "medium", "R", [f"{NS2}/v2/n9_haiku45_medium_r_v1/claude-haiku-4-5-20251001"],
     run_labels=["n9_haiku45_medium_r_v1"])

# --- GPT-5.5 / GPT-6 -------------------------------------------------------
_arm("gpt55_med_SE", "N12", "GPT-5.5 · medium · SE", "gpt-5.5", "medium", "SE",
     [f"{NS2}/v2/n12_gpt55_medium_se_v1/gpt-5.5"], run_labels=["n12_gpt55_medium_se_v1"])
_arm("gpt55_med_R", "N16", "GPT-5.5 · medium · R", "gpt-5.5", "medium", "R",
     [f"{NS2}/v2/n16_gpt55_medium_r_v1/gpt-5.5"], run_labels=["n16_gpt55_medium_r_v1"])
_arm("gpt6_max_SE", "P6", "GPT-6-Astra · max · SE", "gpt-6-astra", "max", "SE",
     [f"{NS2}/p6/p6_full651_gpt6astra_max_v1/gpt-6-astra",
      f"{NS2}/p6/p6_subset20_gpt6astra_max_v1/gpt-6-astra"],
     run_labels=["p6_full651_gpt6astra_max_v1", "p6_subset20_gpt6astra_max_v1"],
     note="full-651 panel plus the balanced 20-assay panel, merged by episode")

_arm("pc_gpt56_max_SE", "P5", "GPT-5.6 Sol · max · SE (post-cutoff)", "gpt-5.6-sol",
     "max", "SE", [f"{NS2}/p5/p5_temporal_gpt56_max_v1/gpt-5.6-sol"],
     benchmark="postcutoff", expected=75, run_labels=["p5_temporal_gpt56_max_v1"])
_arm("pc_opus5_max_SE", "N13", "Claude Opus 5 · max · SE (post-cutoff)", "claude-opus-5",
     "max", "SE", [f"{NS2}/p5/n13_opus5_max_se_p5_v1/claude-opus-5"],
     benchmark="postcutoff", expected=75, run_labels=["n13_opus5_max_se_p5_v1"])
_arm("pc_gpt6_max_SE", "N15", "GPT-6-Astra · max · SE (post-cutoff)", "gpt-6-astra",
     "max", "SE", [f"{NS2}/p5/n15_gpt6_max_se_p5_v1/gpt-6-astra"],
     benchmark="postcutoff", expected=75, run_labels=["n15_gpt6_max_se_p5_v1"])
# N18 (Opus 5.5 max SE, post-cutoff) is NOT defined as an arm. It was submitted
# as `claude-opus-5-5` and briefly scored as one, but the answers came from
# Opus 5: across its 67 scored cells `modelUsage` gives claude-opus-5 1,190,456
# output tokens and claude-opus-5-5 just 361. See QUARANTINED below.

# --- present on disk but deliberately outside every panel ------------------
#: audited for provenance, never scored into a result row
QUARANTINED = {
    f"{NS2}/p1/p1_anchor_v1/gpt-5.6-sol":
        "superseded prompt build; replaced by p1_anchor_medium_v1",
    f"{NS2}/p4/p4_opus5_account2_v1/claude-opus-5":
        "superseded by p4_opus5_account2_v2",
    f"{NS2}/p4/p4_opus5_max_corrected_v2/claude-opus-5":
        "corrected-header re-run of 431 already-covered episodes; excluded so "
        "the Opus 5 max SE number stays on one prompt version (the old header, "
        "which covers all 651). Kept on disk and audited, never scored.",
    f"{NS2}/p4/p4_gemini36_se_high_v1/gemini-3.6-flash":
        "Gemini 3.6 arm is not part of the v2 plan",
    f"{NS2}/p5/n18_opus55_max_se_p5_v1/claude-opus-5-5":
        "requested claude-opus-5-5, answered by claude-opus-5. Opus 5.5's "
        "dual-use biology classifier flags 'molecular design' prompts and the "
        "platform silently re-runs them on Opus 5 (support.claude.com/en/"
        "articles/16049681); automatic switching is on by default in Claude "
        "Code. Of 75 cells: 66 silently answered by Opus 5, 8 refused with "
        "Details: `[bio]`, 1 genuinely answered by 5.5. Kept on disk and "
        "audited, never scored. It is NOT relabelled as an Opus 5 arm either: "
        "a panel row needs a single declared model, and 1 of its cells is 5.5.",
    f"{NS2}/v2/n19_opus55_max_se_v1/claude-opus-5-5":
        "same cause as N18, on the main benchmark; cancelled after 94 cells "
        "(65 silently answered by Opus 5, 28 refused `[bio]`, 1 by 5.5).",
    f"{NS2}/p6/p6_explain_src_gpt56_medium_v1/gpt-5.6-sol":
        "single-case explanation probe (3 records)",
    f"{NS2}/p6/p6_rerank_src_gpt56_medium_v1/gpt-5.6-sol":
        "single-case rerank probe (3 records)",
    f"{NS2}/p6/p6_xmodel_src_opus47_medium_v1/claude-opus-4-7":
        "single-case cross-model probe (3 records)",
}

# --------------------------------------------------------------------------
# site entries (assay level, no draws)
# --------------------------------------------------------------------------
#: logical name -> candidate keys in per_assay.json, first match wins
SITE_ALIASES = {
    "site_gpt56_low":    ["gpt-5.6-sol@low"],
    "site_gpt56_medium": ["gpt-5.6-sol@medium"],
    "site_gpt56_max":    ["gpt-5.6-sol@max"],
    "site_gpt55_medium": ["gpt-5.5@medium"],
    "site_opus48_medium": ["claude-opus-4.8@medium", "claude-opus-4-8@medium"],
    "site_opus48_max":   ["claude-opus-4.8@max", "claude-opus-4-8@max"],
    "site_opus47_high":  ["claude-opus-4.7@high", "claude-opus-4-7@high"],
    "site_opus47_max":   ["claude-opus-4.7@max", "claude-opus-4-7@max"],
    "site_opus5":        ["claude-opus-5"],
}
SITE_LABELS = {
    "site_gpt56_low": "GPT-5.6 Sol · low · R (site)",
    "site_gpt56_medium": "GPT-5.6 Sol · medium · R (site)",
    "site_gpt56_max": "GPT-5.6 Sol · max · R (site)",
    "site_gpt55_medium": "GPT-5.5 · medium · R (site)",
    "site_opus48_medium": "Claude Opus 4.8 · medium · R (site)",
    "site_opus48_max": "Claude Opus 4.8 · max · R (site)",
    "site_opus47_high": "Claude Opus 4.7 · high · R (site)",
    "site_opus47_max": "Claude Opus 4.7 · max · R (site)",
    "site_opus5": "Claude Opus 5 · max · R (site, single entry)",
}
#: specialist predictors named in the web plan's 1.3a table
SPECIALISTS_1_3A = ["VenusREM", "ProSST-2048", "S3F_MSA", "ESCOTT",
                    "SaProt-650M-AF2", "GEMME", "ESM2-650M"]

# --------------------------------------------------------------------------
# experiments
# --------------------------------------------------------------------------
EXPERIMENTS = [
    dict(id="exp_0_channel", section="执行顺序 · 步骤 1",
         title="通道校准 Channel calibration: our R vs the site's same model/effort",
         benchmark="main", kind="site_pairs",
         arms=["gpt56_med_R", "gpt55_med_R", "opus48_med_R"],
         pairs=[("gpt56_med_R", "site_gpt56_medium"),
                ("gpt55_med_R", "site_gpt55_medium"),
                # Added once experiment 17 supplied a self-run Claude R arm. The two
                # GPT rows alone looked like a one-directional channel offset; this
                # third row is what shows the direction is not constant.
                ("opus48_med_R", "site_opus48_medium")],
         why="Every borrowed R number in parts 2 and 3 is only usable if the CLI "
             "channel and the paper's native API agree on the same model and effort."),
    dict(id="exp_1_1", section="1.1", title="三臂对照 SH < R < SE",
         benchmark="main", kind="episode_pairs",
         arms=["gpt56_med_SH", "gpt56_med_R", "gpt56_med_SE"],
         pairs=[("gpt56_med_SE", "gpt56_med_SH"), ("gpt56_med_SH", "gpt56_med_R"),
                ("gpt56_med_SE", "gpt56_med_R")],
         matched_all_arms=True),
    dict(id="exp_1_2", section="1.2", title="剂量梯度 evidence dose 0 → 100%",
         benchmark="main", kind="dose",
         arms=["gpt56_med_R", "dose25", "dose50", "dose75", "gpt56_med_SE"],
         pairs=[("dose25", "gpt56_med_R"), ("dose50", "gpt56_med_R"),
                ("dose75", "gpt56_med_R"), ("gpt56_med_SE", "gpt56_med_R")],
         matched_all_arms=True),
    dict(id="exp_1_3a", section="1.3a",
         title="LLM + 证据 vs 专业预测器（全量 217 assay）",
         benchmark="main", kind="leaderboard",
         arms=["opus5_max_SE", "gpt56_max_SE", "gpt56_med_SE", "gpt6_max_SE"],
         specialists=SPECIALISTS_1_3A, site_llm=["site_opus5"],
         pairwise_complete_draws=True),
    dict(id="exp_1_3b", section="1.3b", title="Post-cutoff 集",
         benchmark="postcutoff", kind="postcutoff",
         arms=["pc_gpt6_max_SE", "pc_gpt56_max_SE", "pc_opus5_max_SE"],
         matched_all_arms=True),
    dict(id="exp_2_1", section="2.1", title="gpt-5.6 low SE vs medium R",
         benchmark="main", kind="episode_pairs",
         arms=["gpt56_low_SE", "gpt56_med_R"],
         pairs=[("gpt56_low_SE", "gpt56_med_R")], matched_all_arms=True),
    dict(id="exp_2_2", section="2.2", title="gpt-5.6 medium SE vs max R（站点）",
         benchmark="main", kind="site_pairs",
         arms=["gpt56_med_SE"],
         pairs=[("gpt56_med_SE", "site_gpt56_max"),
                ("gpt56_med_SE", "site_gpt56_medium"),
                ("gpt56_med_SE", "site_gpt56_low")]),
    dict(id="exp_2_3", section="2.3", title="opus-4.8 low SE vs medium R",
         benchmark="main", kind="mixed_pairs",
         arms=["opus48_low_SE", "opus48_med_R"],
         pairs=[("opus48_low_SE", "opus48_med_R"),
                ("opus48_low_SE", "site_opus48_medium")]),
    dict(id="exp_2_4", section="2.4", title="opus-4.8 medium SE vs max R（站点）",
         benchmark="main", kind="site_pairs",
         arms=["opus48_med_SE"],
         pairs=[("opus48_med_SE", "site_opus48_max")]),
    dict(id="exp_3_1", section="3.1", title="SE − R 随模型能力变化",
         benchmark="main", kind="se_minus_r",
         se_r_pairs=[("Claude Haiku 4.5 · medium", "haiku_med_SE", "haiku_med_R"),
                     ("Claude Opus 4.7 · medium", "opus47_med_SE", "opus47_med_R"),
                     ("GPT-5.5 · medium", "gpt55_med_SE", "gpt55_med_R"),
                     ("GPT-5.6 Sol · medium", "gpt56_med_SE", "gpt56_med_R"),
                     ("Claude Opus 5 · SE max vs R medium", "opus5_max_SE", "opus5_med_R"),
                     ("Claude Opus 4.8 · medium", "opus48_med_SE", "opus48_med_R")],
         site_fallback=[("Claude Opus 4.8 · medium", "opus48_med_SE", "site_opus48_medium"),
                        ("Claude Opus 5 · max", "opus5_max_SE", "site_opus5")]),
         # the site rows stay as the cross-channel reference; Opus 4.8 now also
         # appears above as a self-run pair, so the two can be read side by side.
    dict(id="exp_3_2a", section="3.2a", title="gpt-5.5 SE medium vs gpt-5.6 R",
         benchmark="main", kind="mixed_pairs",
         arms=["gpt55_med_SE", "gpt56_med_R"],
         pairs=[("gpt55_med_SE", "gpt56_med_R"),
                ("gpt55_med_SE", "site_gpt56_medium")]),
    dict(id="exp_3_2b", section="3.2b", title="opus-4.7 SE medium vs opus-4.8 R medium",
         benchmark="main", kind="mixed_pairs",
         arms=["opus47_med_SE", "opus48_med_R"],
         pairs=[("opus47_med_SE", "opus48_med_R"),
                ("opus47_med_SE", "site_opus48_medium")]),
    # 3.2d: the remaining weak-SE vs strong-R pairs that existing arms already allow.
    # No new model calls -- every arm here is already at 651. Added to test the rule
    # that 3.2 succeeds exactly when the weaker model's evidence gain exceeds the
    # capability gap between the two models' R scores.
    dict(id="exp_3_2d", section="3.2d",
         title="证据 vs 换代：现有臂允许的其余组合",
         benchmark="main", kind="mixed_pairs",
         arms=["haiku_med_SE", "opus47_med_R", "opus48_med_R", "opus47_med_SE",
               "opus5_med_R"],
         pairs=[("haiku_med_SE", "opus47_med_R"),
                ("haiku_med_SE", "opus48_med_R"),
                ("opus47_med_SE", "opus5_med_R")]),
    dict(id="exp_3_2c", section="3.2c", title="opus-4.8 SE medium vs opus-5 R",
         benchmark="main", kind="mixed_pairs",
         arms=["opus48_med_SE", "opus5_med_R"],
         pairs=[("opus48_med_SE", "site_opus5"),
                ("opus48_med_SE", "opus5_med_R")]),
]

EXP_BY_ID = {e["id"]: e for e in EXPERIMENTS}
