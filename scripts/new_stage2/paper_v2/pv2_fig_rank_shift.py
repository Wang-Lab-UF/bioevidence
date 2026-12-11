#!/usr/bin/env python
"""Paper 5.3: standing among the 95 published predictors, with and without evidence.

Each row pairs one of our evidence arms with the benchmark's own published
no-evidence result for the same model at the same effort tier, so the movement is
not confounded by effort. The remaining difference between the two ends is
evidence plus channel: the published values come from the native API and ours
from a CLI, and that offset is neither constant nor of known sign (paper 4.4).

GPT-6 Astra is not in the published benchmark, so it has no paired start.

Positions are counts of the 95 published predictors each arm outscores, own
coverage. Descriptive, not a paired superiority test. Read-only; no SLURM needed.
"""
from __future__ import annotations
import argparse, csv, glob, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[3]
LB = ROOT / "results/new_stage2/paper_v2_leaderboard_rank_snap5"
SNAP = ROOT / "results/new_stage2/paper_v2_analysis_snap10"
# validated for CVD: every pair clears dE 8 under protan/deutan/tritan
# (grey/orange share a grayscale value, so they also differ in marker shape)
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pv2_figstyle as S                              # noqa: E402
from pv2_figstyle import (BLUE, BLUE_LIGHT, ORANGE, GREY,
                         INK, INK2, GRID, BAND)       # noqa: E402
ARROW = BLUE_LIGHT
N_PRED = 95

# (published no-evidence arm, our evidence arm, row label) -- matched effort
ROWS = [
    (None,                 "GPT-6-Astra · max · SE",
     "GPT-6 Astra $\\cdot$ max$^{\\dagger}$"),
    ("site_opus5",         "Claude Opus 5 · max · SE",
     "Claude Opus 5 $\\cdot$ max"),
    ("site_gpt56_max",     "GPT-5.6 Sol · max · SE",
     "GPT-5.6 Sol $\\cdot$ max"),
    ("site_gpt56_medium",  "GPT-5.6 Sol · medium · SE",
     "GPT-5.6 Sol $\\cdot$ medium"),
    ("site_gpt55_medium",  "GPT-5.5 · medium · SE",
     "GPT-5.5 $\\cdot$ medium"),
    ("site_opus48_medium", "Claude Opus 4.8 · medium · SE",
     "Claude Opus 4.8 $\\cdot$ medium"),
]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(ROOT / "notebooks/paper/figures/fig_rank_shift.pdf"))
    a = ap.parse_args()
    for f in (LB / "predictors_95.csv", LB / "leaderboard_rank.csv"):
        if not f.exists():
            print("missing:", f, file=sys.stderr); return 1

    pred = [float(r["rho"]) for r in csv.DictReader((LB / "predictors_95.csv").open())]
    beats = lambda x: sum(1 for p in pred if p < x)
    assert beats(0.406) == 49, "counting logic no longer reproduces the published 49/95"

    site = {}
    for f in glob.glob(str(SNAP / "exp_*/own_coverage.csv")):
        for r in csv.DictReader(open(f)):
            if r["arm"].startswith("site_"):
                site[r["arm"]] = float(r["nested_macro_rho"])
    ours = {r["arm_label"]: int(r["beats_total"])
            for r in csv.DictReader((LB / "leaderboard_rank.csv").open())}

    data = []
    for sk, ok, name in ROWS:
        if ok not in ours:
            print("missing:", ok, file=sys.stderr); continue
        data.append((name, beats(site[sk]) if sk else None, ours[ok]))
    data.sort(key=lambda d: d[2])

    S.rc()
    fig, ax = plt.subplots(figsize=(5.5, 2.8))
    ys = list(range(len(data)))

    for y in ys:                       # quiet zebra banding, for row tracking
        if y % 2 == 0:
            ax.axhspan(y - 0.5, y + 0.5, color=BAND, zorder=0, lw=0)

    for y, (name, r, se) in zip(ys, data):
        if r is not None:
            ax.annotate("", xy=(se, y), xytext=(r, y),
                        arrowprops=dict(arrowstyle="-|>", color=ARROW, lw=2.6,
                                        shrinkA=4.5, shrinkB=2.0,
                                        mutation_scale=11))
            ax.plot([r], [y], marker="o", ms=5.4, color=GREY, mec="white",
                    mew=1.0, zorder=3)
            ax.annotate(f"{r}", (r, y), xytext=(-7, 0), ha="right", va="center",
                        textcoords="offset points", fontsize=7.2, color=INK2)
        best = r is None                    # GPT-6 Astra: highest, and unpaired
        ax.plot([se], [y], marker="*" if best else "o",
                ms=14.0 if best else 6.6, color=ORANGE if best else BLUE,
                mec="white", mew=0.9, zorder=5)
        ax.annotate(f"{se}", (se, y), xytext=(9, 0), ha="left", va="center",
                    textcoords="offset points", fontsize=8, color=INK)

    ax.set_yticks(ys); ax.set_yticklabels([d[0] for d in data], color=INK)
    ax.set_xlim(0, N_PRED + 8)
    ax.set_ylim(-0.6, len(data) - 0.4)
    ax.set_xticks([0, 25, 50, 75, 95])
    ax.set_xlabel("published predictors outscored (of 95)", color=INK, labelpad=4)
    ax.set_axisbelow(True)
    ax.xaxis.grid(True, color=GRID, lw=0.5); ax.yaxis.grid(False)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(INK2)
    ax.tick_params(colors=INK2, length=2.5)

    h = [plt.Line2D([], [], ls="none", marker="o", ms=5.4, color=GREY,
                    label="published, no evidence"),
         plt.Line2D([], [], ls="none", marker="o", ms=6.6, color=BLUE,
                    label="ours, with evidence"),
         plt.Line2D([], [], ls="none", marker="*", ms=14.0, color=ORANGE,
                    label="best of our evidence arms")]
    ax.legend(handles=h, frameon=False, loc="upper center",
              bbox_to_anchor=(0.5, -0.26), ncol=3, borderaxespad=0.0,
              handletextpad=0.35, columnspacing=1.5, fontsize=7.5, labelcolor=INK)

    out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
    S.save(fig, out); print("wrote", out)
    for name, r, se in reversed(data):
        print("  %-34s %s -> %d" % (name.replace("$\\cdot$", "·").replace("$^{\\dagger}$", "+"),
                                    "--" if r is None else f"{r:2d}", se))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
