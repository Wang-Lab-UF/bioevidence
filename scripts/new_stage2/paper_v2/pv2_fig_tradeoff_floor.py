#!/usr/bin/env python
"""Figures for paper §5.5 (evidence vs inference/model scaling) and §5.6 (readout floor).

fig_tradeoff.pdf -- forest plot of the in-house exchange contrasts. Only same-channel
  contrasts are shown; cross-channel ones (our CLI vs the published site) are lower
  bounds (§4.4) and would not be comparable on one axis.
fig_floor.pdf    -- the floor/surplus inversion: SE-R against R, then SE-floor
  against R, for the seven models with matched in-house R and SE arms.

Read-only. No SLURM needed.
"""
from __future__ import annotations
import argparse, csv, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
SNAP = ROOT / "results/new_stage2/paper_v2_analysis_snap10"
FLOOR = ROOT / "results/new_stage2/paper_v2_readout_baseline_snap5/readout_vs_arms.csv"

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pv2_figstyle as S                              # noqa: E402
from pv2_figstyle import (BLUE, BLUE_LIGHT, ORANGE, GREY,
                         INK, INK2, GRID, BAND)       # noqa: E402

# (experiment, arm_hi, arm_lo, label, group) -- same-channel only
ROWS = [
    ("exp_2_1",  "gpt56_low_SE",  "gpt56_med_R",  "GPT-5.6 Sol: low SE $-$ medium R",   "effort"),
    ("exp_2_3",  "opus48_low_SE", "opus48_med_R", "Opus 4.8: low SE $-$ medium R",      "effort"),
    ("exp_3_2a", "gpt55_med_SE",  "gpt56_med_R",  "GPT-5.5 SE $-$ GPT-5.6 Sol R",       "generation"),
    ("exp_3_2c", "opus48_med_SE", "opus5_med_R",  "Opus 4.8 SE $-$ Opus 5 R",           "generation"),
    ("exp_3_2d", "haiku_med_SE",  "opus47_med_R", "Haiku 4.5 SE $-$ Opus 4.7 R",        "generation"),
    ("exp_3_2b", "opus47_med_SE", "opus48_med_R", "Opus 4.7 SE $-$ Opus 4.8 R",         "generation"),
    ("exp_3_2d", "opus47_med_SE", "opus5_med_R",  "Opus 4.7 SE $-$ Opus 5 R",           "generation"),
    ("exp_3_2d", "haiku_med_SE",  "opus48_med_R", "Haiku 4.5 SE $-$ Opus 4.8 R",        "generation"),
]


def rc():
    S.rc()


def tidy(ax, xgrid=True):
    ax.set_axisbelow(True)
    (ax.xaxis if xgrid else ax.yaxis).grid(True, color=GRID, lw=0.5)
    (ax.yaxis if xgrid else ax.xaxis).grid(False)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, length=2.5)


def load_contrasts():
    out = []
    for exp, hi, lo, label, grp in ROWS:
        f = SNAP / exp / "matched_comparison.csv"
        r = next((x for x in csv.DictReader(f.open())
                  if x["scope"] == "matched_shared_coverage"
                  and x["arm_hi"] == hi and x["arm_lo"] == lo), None)
        if r is None:
            print("missing contrast:", exp, hi, lo, file=sys.stderr); continue
        out.append((label, grp, float(r["delta"]), float(r["ci_lo"]),
                    float(r["ci_hi"]), int(r["n_common_cells"]),
                    r["ci_excludes_zero"] == "True"))
    return out


def fig_tradeoff(out: Path):
    data = load_contrasts()
    data.sort(key=lambda r: (r[1] != "effort", -r[2]))
    fig, ax = plt.subplots(figsize=(5.5, 2.5))
    ys = list(range(len(data)))[::-1]
    ax.axvline(0, color=INK2, lw=0.8, ls=(0, (4, 3)), zorder=1)
    for y, (label, grp, d, lo, hi, n, sig) in zip(ys, data):
        ax.plot([lo, hi], [y, y], color=BLUE, lw=1.2, solid_capstyle="round", zorder=2)
        ax.plot([d], [y], marker="o", ms=4.6, color=BLUE,
                mfc=BLUE if sig else "white", mec=BLUE, mew=1.2, zorder=3)
        ax.annotate(f"$n={n}$", (hi, y), xytext=(5, 0), textcoords="offset points",
                    fontsize=6.6, color=INK2, va="center")
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in data], color=INK)
    ax.set_xlabel(r"$\Delta$ nested-macro Spearman (evidence arm $-$ no-evidence arm)",
                  color=INK)
    tidy(ax)
    ax.set_xlim(-0.16, 0.19)
    ax.margins(y=0.10)
    S.save(fig, out); print("wrote", out)
    return data


def fig_floor(out: Path):
    rows = list(csv.DictReader(FLOOR.open()))
    R = np.array([float(r["rho_R"]) for r in rows])
    ser = np.array([float(r["SE_minus_R"]) for r in rows])
    sef = np.array([float(r["SE_minus_readout"]) for r in rows])
    names = [r["model"] for r in rows]

    def pearson(a, b):
        a, b = a - a.mean(), b - b.mean()
        return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))

    rc()
    fig, axes = plt.subplots(1, 2, figsize=(5.5, 2.45), sharex=True, sharey=True)
    fig.subplots_adjust(wspace=0.08)
    PEAR = [(0.03, 0.06, "left"), (0.97, 0.06, "right")]   # keep clear of the points
    for i, (ax, y, ttl) in enumerate((
            (axes[0], ser, r"(a) gain over each model's own baseline"),
            (axes[1], sef, r"(b) gain over the readout floor"))):
        ax.axhline(0, color=INK2, lw=0.8, ls=(0, (4, 3)), zorder=1)
        z = np.polyfit(R, y, 1)
        xs = np.linspace(R.min() - 0.02, R.max() + 0.02, 50)
        ax.plot(xs, np.polyval(z, xs), color=INK2, lw=0.9, zorder=2)
        # markers above the labels: a label's white pad may cover the fit line
        # (that is the point) but must never cover a data point
        ax.plot(R, y, ls="none", marker="o", ms=4.6, mfc="white", mec=BLUE,
                mew=1.2, zorder=5)
        ax.set_title(ttl, color=INK, pad=5)
        ax.set_xlabel(r"no-evidence $\rho$ (model capability)", color=INK)
        px, py, ha = PEAR[i]
        ax.annotate(f"Pearson $r={pearson(R, y):+.3f}$", (px, py), ha=ha,
                    xycoords="axes fraction", fontsize=7.5, color=INK)
        tidy(ax, xgrid=False)
    # per-point label offsets, set by hand to avoid collisions
    OFF_A = {"Claude Opus 5": (-8, 8), "GPT-5.6 Sol": (6, -11),
             "Claude Opus 4.7": (0, 9), "Claude Haiku 4.5": (-4, -12),
             "Claude Opus 4.8": (10, -10), "GPT-5.5": (0, 8), }
    OFF_B = {"Claude Opus 5": (-12, 6), "GPT-5.6 Sol": (-16, 2),
             "Claude Opus 4.7": (0, 8), "Claude Haiku 4.5": (2, -11),
             "Claude Opus 4.8": (14, -5), "GPT-5.5": (-12, 3), }
    for ax, ys, off in ((axes[0], ser, OFF_A), (axes[1], sef, OFF_B)):
        for n, x, y in zip(names, R, ys):
            # a white pad under each label: the fit line runs through the
            # point cloud, so a hand-placed offset alone cannot guarantee that
            # no label lands on it
            ax.annotate(n, (x, y), xytext=off.get(n, (0, 7)),
                        textcoords="offset points", ha="center",
                        fontsize=6.8, color=INK2, zorder=3,
                        bbox=dict(fc="white", ec="none", pad=0.6))
    axes[0].set_ylabel(r"$\Delta$ Spearman", color=INK)
    axes[0].set_ylim(-0.13, 0.27)
    axes[0].set_xlim(0.085, 0.375)
    S.save(fig, out); print("wrote", out)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default=str(ROOT / "notebooks/paper/figures"))
    a = ap.parse_args()
    d = Path(a.outdir); d.mkdir(parents=True, exist_ok=True)
    rc()
    data = fig_tradeoff(d / "fig_tradeoff.pdf")
    fig_floor(d / "fig_floor.pdf")
    print("\n§5.5 contrasts (same channel, matched_shared_coverage):")
    for label, grp, dd, lo, hi, n, sig in data:
        print("  %-36s %+.4f [%+.4f,%+.4f] n=%-4d %s" % (label.replace("$-$", "-"), dd, lo, hi, n, "sig" if sig else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
