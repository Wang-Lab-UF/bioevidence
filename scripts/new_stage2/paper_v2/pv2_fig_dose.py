#!/usr/bin/env python
"""Figure for paper §5.1: (a) evidence-coverage dose curve, (b) two-pool decomposition.

Read-only. Reads the frozen snapshots, writes one vector PDF. No SLURM needed.

Panel (a) uses exp_1_2 `matched_all_arms_common` (all five arms' common episodes),
which is the scope the main text quotes for multi-arm experiments (paper §4.2).
Error bars are the paired protein-level bootstrap CI of (arm - R), anchored at R --
they express the uncertainty of the *difference*, not of the absolute rho.

Panel (b) uses the per-dose own-kept-set split from snap10. Both panels use
category-preserving protein bootstrap intervals from the corrected analysis.
"""
from __future__ import annotations
import argparse, csv, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

ROOT = Path(__file__).resolve().parents[3]
ANALYSIS = ROOT / "results/new_stage2/paper_v2_analysis_snap10/exp_1_2/matched_comparison.csv"
OWNSPLIT = ROOT / "results/new_stage2/paper_v2_dose_own_split_snap10/dose_own_split.csv"

# palette and rcParams come from pv2_figstyle so Figures 2-7 cannot drift
# apart; BLUE/ORANGE share only a 0.090 greyscale gap, so the two series here
# also carry distinct markers and dash patterns.
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pv2_figstyle as S                              # noqa: E402
from pv2_figstyle import (BLUE, BLUE_LIGHT, ORANGE, GREY,
                         INK, INK2, GRID, BAND)       # noqa: E402

DOSES = [0, 25, 50, 75, 100]
ARM_AT = {25: "dose25", 50: "dose50", 75: "dose75", 100: "gpt56_med_SE"}


def load_dose_curve():
    rows = [r for r in csv.DictReader(ANALYSIS.open())
            if r["scope"] == "matched_all_arms_common"]
    by_arm = {r["arm_hi"]: r for r in rows}
    r0 = next(iter(rows))
    base = float(r0["rho_lo"])                      # R, identical across these rows
    n = int(r0["n_common_cells"])
    xs, ys, lo, hi = [0], [base], [0.0], [0.0]
    for d in DOSES[1:]:
        r = by_arm[ARM_AT[d]]
        y = float(r["rho_hi"])
        xs.append(d); ys.append(y)
        lo.append(y - (base + float(r["ci_lo"])))
        hi.append((base + float(r["ci_hi"])) - y)
    return xs, ys, lo, hi, base, n


def load_pools():
    out = {}
    for r in csv.DictReader(OWNSPLIT.open()):
        d = r["dose"].rstrip("%")
        if not d.isdigit():
            continue
        d = int(d)
        if d in (25, 50, 75):
            out[d] = (float(r["rho_evidenced"]), float(r["rho_non_evidenced"]),
                      float(r["ci_lo_evidenced"]), float(r["ci_hi_evidenced"]),
                      float(r["ci_lo_non_evidenced"]),
                      float(r["ci_hi_non_evidenced"]),
                      int(r["n_candidates_evidenced"]),
                      int(r["n_candidates_non_evidenced"]))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(ROOT / "notebooks/paper/figures/fig_dose_v2.pdf"),
                    help="output PDF path")
    a = ap.parse_args()
    for p in (ANALYSIS, OWNSPLIT):
        if not p.exists():
            print("missing input:", p, file=sys.stderr); return 1

    xs, ys, lo, hi, base, n = load_dose_curve()
    pools = load_pools()

    S.rc()
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(5.5, 2.45))
    fig.subplots_adjust(wspace=0.10)

    for ax in (axA, axB):
        ax.set_axisbelow(True)
        ax.yaxis.grid(True, color=GRID, lw=0.5)
        ax.xaxis.grid(False)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color(INK2)
        ax.tick_params(colors=INK2, length=2.5)
        ax.set_xticks(DOSES)
        ax.set_xlabel("candidates carrying evidence (%)", color=INK)

    # ---- (a) dose curve -- one series, so no legend box; the title names it
    axA.axhline(base, color=INK2, lw=0.7, ls=(0, (4, 3)), zorder=1)
    axA.annotate("no-evidence baseline", (52, base), xytext=(0, -10),
                 textcoords="offset points", fontsize=7.2, color=INK2, ha="center")
    axA.errorbar(xs, ys, yerr=[lo, hi], color=BLUE, lw=1.3, marker="o", ms=4.2,
                 mfc="white", mec=BLUE, mew=1.1, capsize=2.2, elinewidth=0.9,
                 ecolor=BLUE, zorder=3, clip_on=False)
    # anchor each label above the upper CI cap, not above the marker, so the
    # label never lands on the whisker
    for x, y, up in zip(xs, ys, hi):
        # the 0% point has no CI, so its label would sit on the marker itself
        off = (7, 3) if x == 0 else (0, 5)
        axA.annotate(f"{y:.3f}", (x, y + up), xytext=off,
                     textcoords="offset points",
                     ha="left" if x == 0 else "center",
                     va="bottom" if x else "center", fontsize=7.2, color=INK)
    axA.set_ylabel("nested-macro Spearman $\\rho$", color=INK)
    axA.set_title("(a) ranking performance vs. coverage", color=INK, pad=5)
    axA.set_ylim(0.290, 0.490)

    # ---- (b) two pools -- two series, so legend + direct n labels
    ds = sorted(pools)
    ev = [pools[d][0] for d in ds]
    nv = [pools[d][1] for d in ds]
    ev_err = ([pools[d][0] - pools[d][2] for d in ds],
              [pools[d][3] - pools[d][0] for d in ds])
    nv_err = ([pools[d][1] - pools[d][4] for d in ds],
              [pools[d][5] - pools[d][1] for d in ds])
    axB.errorbar(ds, ev, yerr=ev_err, color=BLUE, lw=1.3, marker="o", ms=4.2,
                 mfc="white", mec=BLUE, mew=1.1, capsize=2.2, elinewidth=0.9,
                 label="received evidence", zorder=3)
    axB.errorbar(ds, nv, yerr=nv_err, color=ORANGE, lw=1.3, ls=(0, (4, 2)),
                 marker="s", ms=3.8, mfc="white", mec=ORANGE, mew=1.1,
                 capsize=2.2, elinewidth=0.9, label="received none", zorder=3)
    for d, y in zip(ds, ev):
        axB.annotate(f"$n_{{\\rm cand}}$={pools[d][6]}", (d, pools[d][3]), xytext=(0, 5),
                     textcoords="offset points", ha="center", fontsize=7.2, color=INK2)
    for d, y in zip(ds, nv):
        axB.annotate(f"$n_{{\\rm cand}}$={pools[d][7]}", (d, y), xytext=(0, -18),
                     textcoords="offset points", ha="center", va="top",
                     fontsize=7.2, color=INK2,
                     bbox=dict(fc="white", ec="none", pad=0.5))
    # Offset the difference bracket from x=50 so it does not run through the
    # two markers and their error bars.  A slim white halo keeps it legible
    # where it crosses the connecting lines.
    gap_x = 57
    gap_arrow = axB.annotate(
        "", xy=(gap_x, ev[1]), xytext=(gap_x, nv[1]),
        arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.7,
                        shrinkA=3, shrinkB=3))
    gap_arrow.arrow_patch.set_path_effects(
        [pe.Stroke(linewidth=2.0, foreground="white"), pe.Normal()])
    axB.annotate(f"{ev[1]-nv[1]:.2f}",
                 (gap_x, (ev[1] + nv[1]) / 2), xytext=(6, 0),
                 textcoords="offset points", fontsize=7.2, color=INK2,
                 va="center", ha="left",
                 bbox=dict(fc="white", ec="none", pad=0.8))
    axB.set_title("(b) candidate pools scored separately", color=INK, pad=5)
    axB.set_ylim(0.290, 0.490)
    axB.set_xlim(17, 83)
    axB.set_yticklabels([])
    # below the axes: inside the panel the legend sat on top of the series
    axB.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.24),
               ncol=2, handlelength=2.2, columnspacing=1.6,
               handletextpad=0.5, labelcolor=INK)

    out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
    S.save(fig, out)
    print("wrote", out)
    print("  (a) n=%d episodes, baseline rho=%.4f" % (n, base))
    print("  (b) doses %s" % ds)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
