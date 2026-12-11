#!/usr/bin/env python
"""Evidence integration beyond fusion versus no-evidence performance.

x: the model's no-evidence rho. y: SE minus the fused ranking of its own
no-evidence ranking with the evidence readout (alpha = 0.5, fixed). Points above
zero outperform the specified rank-average; this does not identify the model's
reasoning mechanism. Shaded ranges show sensitivity to the three fixed weights,
not statistical confidence intervals. Five R components are collected in-house;
the Opus 5 triangle uses same-effort public max-R and crosses access channels.

Error bars are the paired protein-level bootstrap CI of SE minus fusion, so here
-- unlike the effort figure -- the interval IS the test of the difference.
Read-only; no SLURM needed.
"""
from __future__ import annotations
import argparse, csv, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
SRC = ROOT / "results/new_stage2/paper_v2_fusion_all_sites_panel_snap10_20260926/fusion_baseline.csv"
STRIP = SRC.with_name("fusion_alpha_strip.csv")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pv2_figstyle as S                              # noqa: E402
from pv2_figstyle import BLUE, ORANGE, GREY, INK, INK2  # noqa: E402

SHORT = {"Claude Haiku 4.5": "Haiku 4.5",
         "Claude Opus 4.7": "Opus 4.7", "GPT-5.5": "GPT-5.5",
         "Claude Opus 4.8": "Opus 4.8", "GPT-5.6 Sol": "GPT-5.6 Sol",
         "Claude Opus 5": "Opus 5"}
# hand-set so no label lands on a point, an error bar or the zero line
OFF = {"Claude Haiku 4.5": (8, -2),
       "Claude Opus 4.7": (8, -6), "GPT-5.5": (-8, 3),
       "Claude Opus 4.8": (8, -6), "GPT-5.6 Sol": (8, 1),
       "Claude Opus 5": (-8, -10)}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(ROOT / "notebooks/paper/figures/fig_fusion.pdf"))
    ap.add_argument("--source", type=Path, default=SRC,
                    help="Fusion CSV; weight-sensitivity CSV must be alongside it")
    a = ap.parse_args()
    if not a.source.exists():
        print("missing:", a.source, file=sys.stderr); return 1
    rows = list(csv.DictReader(a.source.open()))
    strips = list(csv.DictReader(a.source.with_name("fusion_alpha_strip.csv").open()))

    S.rc()
    fig, ax = plt.subplots(figsize=(S.WIDTH, 2.9))

    # Exploratory across-model trend. This replaces the former zero reference
    # line and is deliberately shown without a confidence band: six
    # heterogeneous models do not support a precise population-level fit.
    xs = np.asarray([float(r["rho_R"]) for r in rows])
    ys = np.asarray([float(r["gain_over_fusion"]) for r in rows])
    slope, intercept = np.polyfit(xs, ys, 1)
    fit_x = np.linspace(xs.min(), xs.max(), 100)
    fit_r = float(np.corrcoef(xs, ys)[0, 1])
    ax.plot(fit_x, slope * fit_x + intercept, color=BLUE, lw=1.25,
            ls=(0, (5, 2.5)), zorder=1,
            label=fr"exploratory linear fit ($r={fit_r:.3f}$)")

    for r in rows:
        x = float(r["rho_R"]); y = float(r["gain_over_fusion"])
        is_public = r["arm_R"] == "site_opus5_max_R"
        alternatives = [float(v["gain_over_fusion"]) for v in strips
                        if v["model"] == r["model"]]
        ax.plot([x, x], [min(alternatives), max(alternatives)],
                color=ORANGE if is_public else GREY, alpha=0.22, lw=7,
                solid_capstyle="butt", zorder=2)
        lo, hi = float(r["fusion_ci_lo"]), float(r["fusion_ci_hi"])
        sig = r["fusion_ci_excludes_zero"] in ("True", "true", "1")
        c = ORANGE if is_public else (BLUE if sig else GREY)
        ax.errorbar(x, y, yerr=[[y - lo], [hi - y]], color=c, lw=0.9,
                    capsize=2.2, capthick=0.9, zorder=3)
        marker = "^" if is_public else "o"
        ax.plot(x, y, marker=marker, ms=5.2 if is_public else 4.6,
                mfc="white" if not sig else c,
                mec=c, mew=1.2, ls="none", zorder=5)
        offset = OFF.get(r["model"], (8, 0))
        ax.annotate(SHORT.get(r["model"], r["model"]), (x, y),
                    xytext=offset,
                    textcoords="offset points",
                    ha="right" if offset[0] < 0 else "left",
                    va="top" if is_public else "baseline", fontsize=7,
                    color=INK2, zorder=4,
                    bbox=dict(fc="white", ec="none", pad=0.6))

    ax.set_xlabel(r"no-evidence baseline performance $\rho_R$", color=INK)
    ax.set_ylabel(r"margin over evolutionary fusion $\rho_{\mathrm{SE}}-\rho_F$",
                  color=INK)
    ax.set_xlim(0.12, 0.43)
    ax.set_ylim(-0.145, 0.155)
    S.tidy(ax)

    h = [plt.Line2D([], [], color=BLUE, lw=1.25, ls=(0, (5, 2.5)),
                    label=fr"exploratory linear fit ($r={fit_r:.3f}$)"),
         plt.Line2D([], [], marker="o", ls="none", ms=4.6, mfc=BLUE, mec=BLUE,
                    label="in-house R; CI excludes zero"),
         plt.Line2D([], [], marker="o", ls="none", ms=4.6, mfc="white",
                    mec=GREY, mew=1.2, label="in-house R; CI includes zero"),
         plt.Line2D([], [], marker="^", ls="none", ms=5.2, mfc=ORANGE,
                    mec=ORANGE, label="public max-R (cross-channel)"),
         plt.Line2D([], [], color=GREY, alpha=0.3, lw=7,
                    label=r"fusion-weight sensitivity range")]
    ax.legend(handles=h, frameon=False, loc="upper left", ncol=2,
              columnspacing=0.9, handletextpad=0.4, labelcolor=INK)

    out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
    S.save(fig, out); print("wrote", out)
    for r in rows:
        print("  %-18s R %.4f  SE-F %+.4f  [%+.4f, %+.4f]" %
              (r["model"], float(r["rho_R"]), float(r["gain_over_fusion"]),
               float(r["fusion_ci_lo"]), float(r["fusion_ci_hi"])))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
