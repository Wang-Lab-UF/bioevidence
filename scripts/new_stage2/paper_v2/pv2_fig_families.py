#!/usr/bin/env python
"""Paper 5.6: raw versus evidence-augmented ranking across LLM families.

One hue per model; within each model the hatched bar is the arm without evidence
and the solid bar the same model with it. Models are ordered by their
no-evidence score, the axis the rest of 5.6 reads capability along.

All seven models with matched in-house R and SE arms, same channel throughout.
Own coverage per pair. No confidence intervals. Read-only; no SLURM needed.
"""
from __future__ import annotations
import argparse, csv, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[3]
SRC = ROOT / "results/new_stage2/paper_v2_readout_baseline_snap5/readout_vs_arms.csv"
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pv2_figstyle as S                              # noqa: E402
from pv2_figstyle import (BLUE, BLUE_LIGHT, ORANGE, GREY,
                         INK, INK2, GRID, BAND)       # noqa: E402

# one hue per model; adjacent pairs verified for protan/deutan/tritan separation
HUES = S.MODEL_HUES
SHORT = {"Claude Haiku 4.5": "Haiku\n4.5",
         "Claude Opus 4.7": "Opus\n4.7", "GPT-5.5": "GPT-5.5",
         "Claude Opus 4.8": "Opus\n4.8", "GPT-5.6 Sol": "GPT-5.6\nSol",
         "Claude Opus 5": "Opus\n5"}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(ROOT / "notebooks/paper/figures/fig_families.pdf"))
    a = ap.parse_args()
    if not SRC.exists():
        print("missing:", SRC, file=sys.stderr); return 1
    rows = [(r["model"], float(r["rho_R"]), float(r["rho_SE"]))
            for r in csv.DictReader(SRC.open())]
    rows.sort(key=lambda t: t[1])

    S.rc()
    fig, ax = plt.subplots(figsize=(5.5, 2.85))
    W = 0.36

    for i, ((m, r, se), c) in enumerate(zip(rows, HUES)):
        ax.bar(i - W / 2 - 0.015, r, W, facecolor="white", edgecolor=c,
               lw=1.1, hatch="////", zorder=2)
        ax.bar(i + W / 2 + 0.015, se, W, facecolor=c, edgecolor=c, lw=1.1,
               zorder=2)
        ax.annotate(f"{r:.2f}", (i - W / 2 - 0.015, r), xytext=(0, 3),
                    ha="center", va="bottom", textcoords="offset points",
                    fontsize=7.4, color=c)
        ax.annotate(f"{se:.2f}", (i + W / 2 + 0.015, se), xytext=(0, 3),
                    ha="center", va="bottom", textcoords="offset points",
                    fontsize=7.4, color=c)

    ax.set_xticks(range(len(rows)))
    ax.set_xticklabels([SHORT.get(m, m) for m, _, _ in rows], fontsize=7.6,
                       linespacing=1.25)
    for t, c in zip(ax.get_xticklabels(), HUES):
        t.set_color(c)
    ax.set_xlim(-0.62, len(rows) - 0.38)
    ax.set_ylim(0, 0.565)
    ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
    ax.set_ylabel(r"nested-macro Spearman $\rho$", color=INK)
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, lw=0.5); ax.xaxis.grid(False)
    for sp in ("top", "right", "bottom"):
        ax.spines[sp].set_visible(False)
    ax.spines["left"].set_color(INK2)
    ax.tick_params(colors=INK2, length=2.5, bottom=False)

    h = [plt.Rectangle((0, 0), 1, 1, facecolor="white", edgecolor=INK2, lw=1.1,
                       hatch="////", label="no evidence"),
         plt.Rectangle((0, 0), 1, 1, facecolor=INK2, edgecolor=INK2,
                       label="with evidence")]
    ax.legend(handles=h, frameon=False, loc="upper center",
              bbox_to_anchor=(0.5, 1.15), ncol=2, handletextpad=0.6,
              columnspacing=2.0, fontsize=8, labelcolor=INK)

    out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
    S.save(fig, out); print("wrote", out)
    for (m, r, se), c in zip(rows, HUES):
        print("  %-18s %s  R %.3f  SE %.3f  %+.3f" % (m, c, r, se, se - r))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
