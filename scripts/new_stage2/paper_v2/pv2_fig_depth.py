#!/usr/bin/env python
"""Paper 5.7: candidate-level evidence gain (SE-R) by mutation depth.

Grouped bars, one group per model, depth increasing left to right within the
group: single-site candidates, then every candidate carrying two or more
substitutions. The point of the figure is the drop across that step -- evidence
is supplied per site, so gains shrink once a candidate composes several sites.

The multi-site bar is recomputed by `pv2_depth_merge.py`, not averaged from the
2-site and >=3-site columns of Table 5: those are Spearmans over different
candidate sets and do not pool. Merging also retires the >=3-site bin, which
rested on 29-33 episodes.

Point estimates on own coverage, matching Table 5. Read-only; no SLURM needed.
"""
from __future__ import annotations
import argparse, csv, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[3]
SRC = ROOT / "results/new_stage2/paper_v2_depth_merge_snap10/depth_candidate_merged.csv"
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pv2_figstyle as S                              # noqa: E402
from pv2_figstyle import (BLUE, BLUE_LIGHT, ORANGE, GREY,
                         INK, INK2, GRID, BAND)       # noqa: E402

# the five models with a matched R/SE pair at the SAME effort tier (medium).
# Opus 5 is absent on purpose: it has no medium SE arm, so its only R/SE pair
# crosses effort tiers and would not belong on a depth axis.
PAIRS = [
    ("GPT-5.5", "gpt55_med_SE", "gpt55_med_R"),
    ("Claude Opus 4.7", "opus47_med_SE", "opus47_med_R"),
    ("GPT-5.6 Sol", "gpt56_med_SE", "gpt56_med_R"),
    ("Claude Haiku 4.5", "haiku_med_SE", "haiku_med_R"),
    ("Claude Opus 4.8", "opus48_med_SE", "opus48_med_R"),
]
DEPTHS = [("1_site", "single-site candidates"),
          ("ge2_sites", r"multi-site candidates ($\geq\!2$)")]
HUES = [BLUE, BLUE_LIGHT]
# the light bar is hatched in the dark hue so the two bars stay separable in
# greyscale, and its value label uses a mid blue that reads on white
LABEL_COL = [BLUE, BLUE]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(ROOT / "notebooks/paper/figures/fig_depth.pdf"))
    a = ap.parse_args()
    if not SRC.exists():
        print("missing:", SRC, file=sys.stderr); return 1
    rows = {r["arm"]: r for r in csv.DictReader(SRC.open())}

    data = []
    for name, se_key, r_key in PAIRS:
        g = []
        for key, _ in DEPTHS:
            se, rr = rows[se_key], rows[r_key]
            g.append((float(se["rho_" + key]) - float(rr["rho_" + key]),
                      int(se["n_episodes_" + key])))
        data.append((name, g))

    S.rc()
    fig, ax = plt.subplots(figsize=(5.5, 2.7))
    W = 0.32

    for i, (_, g) in enumerate(data):
        for j, ((d, n), c) in enumerate(zip(g, HUES)):
            x = i + (j - 0.5) * (W + 0.03)
            ax.bar(x, d, W, zorder=2, lw=0.9, facecolor=c,
                   edgecolor=HUES[0] if j else c,
                   hatch="///" if j else None)
            # a bar this short would put its label on the baseline, so the
            # label is lifted clear instead of sitting inside the bar
            dy = 5.5 if abs(d) < 0.012 else 4.0
            va, dy = ("bottom", dy) if d >= 0 else ("top", -dy)
            ax.annotate(f"{d:+.3f}", (x, d), xytext=(0, dy), ha="center", va=va,
                        textcoords="offset points", fontsize=7.4,
                        color=LABEL_COL[j])

    ax.axhline(0, color=INK2, lw=0.8, zorder=3)
    ax.set_xticks(range(len(data)))
    ax.set_xticklabels([n for n, _ in data], fontsize=7.8, linespacing=1.3,
                       color=INK)
    ax.set_xlim(-0.6, len(data) - 0.4)
    ax.set_ylim(0, 0.22)
    ax.set_yticks([0, 0.05, 0.10, 0.15, 0.20])
    ax.set_ylabel(r"evidence gain, SE $-$ R ($\Delta\rho$)", color=INK,
                  fontsize=9.2)
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, lw=0.5); ax.xaxis.grid(False)
    for sp in ("top", "right", "bottom"):
        ax.spines[sp].set_visible(False)
    ax.spines["left"].set_color(INK2)
    ax.tick_params(colors=INK2, length=2.5, bottom=False)

    h = []
    for j, ((_, lab), c) in enumerate(zip(DEPTHS, HUES)):
        h.append(plt.Rectangle((0, 0), 1, 1, lw=0.9, edgecolor=HUES[0] if j else c,
                               hatch="///" if j else None,
                               facecolor=c, label=lab))
    ax.legend(handles=h, frameon=False, loc="upper center",
              bbox_to_anchor=(0.5, 1.16), ncol=2, handletextpad=0.6,
              columnspacing=2.2, fontsize=8, labelcolor=INK)

    out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
    S.save(fig, out); print("wrote", out)
    for name, g in data:
        print("  %-34s %s" % (name.replace("\n", " · "),
                              "  ".join("%+.3f (n=%d)" % t for t in g)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
