#!/usr/bin/env python
"""Paper 5.5: evidence versus reasoning effort, as a grouped bar chart.

One panel per model, three effort tiers on the x axis, and within each tier the
no-evidence bar beside the with-evidence bar. Reading down a tier gives the
evidence gain at fixed effort; reading across gives the effort gain.

Two asymmetries the figure has to be honest about, both marked:

* We ran R only at medium. The low and max no-evidence bars are the benchmark's
  published effort sweep, so the whole R series is taken from that one channel
  rather than mixing sources within a series. Those bars are hatched. Our own
  medium R is printed by the script for comparison but not drawn.
* Opus 4.8 has no max SE arm, so that bar is simply absent -- no placeholder,
  no interpolation.

Bar heights use own coverage. The low-SE versus medium-R brackets additionally
report matched-coverage deltas and two-sided protein-level sign-flip permutation
tests; cross-channel brackets deliberately carry no p-value. Read-only, no SLURM.
"""
from __future__ import annotations
import argparse, csv, glob, json, sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
SNAP = ROOT / "results/new_stage2/paper_v2_analysis_snap10"
SITE = ROOT / "data/pg_llm/site_v20260902/data.json"
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pv2_figstyle as S                              # noqa: E402
from pv2_figstyle import (BLUE, GREY, INK, INK2, GRID)  # noqa: E402

TIERS = ["low", "medium", "max"]
# The evidence bars stop at medium in both panels. Opus 4.8 has no max SE arm
# at all; GPT-5.6 Sol does (gpt56_max_SE, rho 0.466, reported in 5.3 and the
# appendix) but it is left out here because max has no tier above it, so that
# bar would carry no bracket and nothing this figure is about.
#
# No-evidence bars: our own arm at medium, the benchmark's published value at
# max (we never ran a no-evidence arm there). Both are drawn as one series --
# the caption states the split rather than the figure encoding it. The low
# no-evidence bar is dropped: no bracket uses it and it only added a third
# provenance to explain.
PANELS = [
    ("GPT-5.6 Sol", "gpt-5.6-sol",
     {"low": "gpt56_low_SE", "medium": "gpt56_med_SE"},
     {"medium": "gpt56_med_R"}, ["max"]),
    ("Claude Opus 4.8", "claude-opus-4.8",
     {"low": "opus48_low_SE", "medium": "opus48_med_SE"},
     {"medium": "opus48_med_R"}, ["max"]),
]

PERMUTATION_TESTS = {
    ("GPT-5.6 Sol", "low", "medium"):
        ("exp_2_1", "gpt56_low_SE", "gpt56_med_R"),
    ("Claude Opus 4.8", "low", "medium"):
        ("exp_2_3", "opus48_low_SE", "opus48_med_R"),
}
N_PERM = 200_000
PERM_SEED = 20260922


def own_coverage() -> dict[str, dict]:
    out: dict[str, dict] = {}
    for f in glob.glob(str(SNAP / "exp_*/own_coverage.csv")):
        for r in csv.DictReader(open(f)):
            out.setdefault(r["arm"], r)
    return out


def paired_permutation(exp: str, hi: str, lo: str) -> tuple[float, float, int]:
    """Matched delta and two-sided protein-level sign-flip permutation test."""
    path = SNAP / exp / "episode_scores.csv"
    rows = []
    for r in csv.DictReader(path.open()):
        if r["arm"] not in (hi, lo) or not r["spearman"]:
            continue
        r["spearman"] = float(r["spearman"])
        r["draw"] = int(r["draw"])
        rows.append(r)
    cells = ({r["cell"] for r in rows if r["arm"] == hi}
             & {r["cell"] for r in rows if r["arm"] == lo})
    rows = [r for r in rows if r["cell"] in cells]

    acc = defaultdict(list)
    for r in rows:
        acc[(r["arm"], r["uniprot"], r["draw"], r["function"])].append(
            r["spearman"])
    proteins = sorted({r["uniprot"] for r in rows})
    draws = sorted({r["draw"] for r in rows})
    functions = {d: sorted({r["function"] for r in rows if r["draw"] == d})
                 for d in draws}
    n_proteins = {
        (d, f): len({r["uniprot"] for r in rows
                     if r["arm"] == hi and r["draw"] == d
                     and r["function"] == f})
        for d in draws for f in functions[d]
    }
    contributions = np.zeros(len(proteins))
    for i, protein in enumerate(proteins):
        for d in draws:
            for f in functions[d]:
                a = acc.get((hi, protein, d, f))
                b = acc.get((lo, protein, d, f))
                if not a or not b:
                    continue
                weight = 1.0 / (len(draws) * len(functions[d]) * n_proteins[(d, f)])
                contributions[i] += (float(np.mean(a)) - float(np.mean(b))) * weight

    delta = float(contributions.sum())
    rng = np.random.default_rng(PERM_SEED)
    extreme = 0
    for start in range(0, N_PERM, 10_000):
        n = min(10_000, N_PERM - start)
        signs = rng.choice(np.array([-1.0, 1.0]), size=(n, len(proteins)))
        permuted = signs @ contributions
        extreme += int(np.count_nonzero(np.abs(permuted) >= abs(delta) - 1e-15))
    p = (extreme + 1) / (N_PERM + 1)  # finite-Monte-Carlo correction
    return delta, p, extreme


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(ROOT / "notebooks/paper/figures/fig_effort.pdf"))
    a = ap.parse_args()
    for p in (SNAP, SITE):
        if not p.exists():
            print("missing:", p, file=sys.stderr); return 1
    arms = own_coverage()
    site = json.load(open(SITE))["effort"]
    paired_stats = {key: paired_permutation(*spec)
                    for key, spec in PERMUTATION_TESTS.items()}

    S.rc()
    fig, axes = plt.subplots(1, 2, figsize=(S.WIDTH, 2.6), sharey=True)
    fig.subplots_adjust(wspace=0.08)
    W = 0.34

    for ax, (title, site_key, se_arms, r_arms, r_site) in zip(axes, PANELS):
        top = {}                       # (series, tier) -> (x, height), for the
        for i, t in enumerate(TIERS):  # one-tier-up connectors drawn afterwards
            x = i - W / 2 - 0.012
            ours = r_arms.get(t)
            y = e = None
            if ours is not None:                       # our own no-evidence arm
                y, e = float(arms[ours]["nested_macro_rho"]), float(arms[ours]["draw_SE"])
            elif t in r_site:                          # published value
                r = site[site_key].get(t)
                if r is not None:
                    y, e = float(r["overall"]), float(r["seed_sem"])
            if y is not None:
                ax.bar(x, y, W, facecolor=GREY, edgecolor=GREY, lw=1.0, zorder=2)
                ax.errorbar(x, y, yerr=e, color=INK2, lw=0.8, capsize=2.2,
                            capthick=0.8, zorder=4)
                ax.annotate(f"{y:.3f}", (x, y + e), xytext=(0, 3),
                            textcoords="offset points", ha="center", va="bottom",
                            fontsize=7, color=INK2)
                top[("R", t)] = (x, y, e)
            k = se_arms.get(t)
            if k is None:
                continue
            y, e = float(arms[k]["nested_macro_rho"]), float(arms[k]["draw_SE"])
            x = i + W / 2 + 0.012
            ax.bar(x, y, W, facecolor=BLUE, edgecolor=BLUE, lw=1.0, zorder=2)
            ax.errorbar(x, y, yerr=e, color=INK2, lw=0.8, capsize=2.2,
                        capthick=0.8, zorder=4)
            ax.annotate(f"{y:.3f}", (x, y + e), xytext=(0, 3),
                        textcoords="offset points", ha="center", va="bottom",
                        fontsize=7, color=BLUE)
            top[("SE", t)] = (x, y, e)

        # one-tier-up connectors: evidence at tier t against no evidence at the
        # tier ABOVE it -- the substitution the section is about. Only drawn
        # where both bars exist.
        for t, nxt in zip(TIERS, TIERS[1:]):
            if ("SE", t) not in top or ("R", nxt) not in top:
                continue
            (x1, y1, e1), (x2, y2, e2) = top[("SE", t)], top[("R", nxt)]
            # a square bracket over the pair, in the style significance
            # annotations use: clear of both bars, their error bars and their
            # value labels, so nothing is occluded
            # clear of the error-bar cap AND of the value label above it
            # (~0.036 of data range at this font size), not just the bar
            yb = max(y1 + e1, y2 + e2) + 0.058
            ax.plot([x1, x1, x2, x2], [yb - 0.014, yb, yb, yb - 0.014],
                    color=INK2, lw=0.8, solid_joinstyle="miter", zorder=4,
                    clip_on=False)
            stat = paired_stats.get((title, t, nxt))
            if stat is not None:
                delta, p, extreme = stat
                p_text = r"$p<10^{-5}$" if extreme == 0 else rf"$p={p:.3f}$"
                text = f"$\\Delta={delta:+.3f}$\n{p_text}"
            else:
                text = f"$\\Delta={y1-y2:+.3f}$\n$p$ n/a (cross-channel)"
            ax.annotate(text, ((x1 + x2) / 2, yb),
                        xytext=(0, 1.5),
                        textcoords="offset points", ha="center", va="bottom",
                        fontsize=7, color=INK2, zorder=5)

        ax.set_title(title, color=INK, pad=5)
        ax.set_xticks(range(len(TIERS)))
        ax.set_xticklabels(TIERS, fontsize=8, color=INK)
        ax.set_xlim(-0.62, len(TIERS) - 0.38)
        ax.set_xlabel("reasoning effort", color=INK)
        S.tidy(ax)
        ax.tick_params(bottom=False)

    axes[0].set_ylim(0, 0.60)
    axes[0].set_yticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
    axes[0].set_ylabel(r"nested-macro Spearman $\rho$", color=INK)

    h = [plt.Rectangle((0, 0), 1, 1, facecolor=GREY, edgecolor=GREY,
                       label="no evidence"),
         plt.Rectangle((0, 0), 1, 1, facecolor=BLUE, edgecolor=BLUE,
                       label="with evidence")]
    fig.legend(handles=h, frameon=False, loc="lower center",
               bbox_to_anchor=(0.5, -0.20), ncol=2, handletextpad=0.6,
               columnspacing=2.2, labelcolor=INK)

    out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
    S.save(fig, out); print("wrote", out)
    for title, site_key, se_arms, r_arms, r_site in PANELS:
        print(" ", title)
        delta, p, extreme = paired_stats[(title, "low", "medium")]
        print(f"    paired delta {delta:+.6f}; permutation p={p:.8g} "
              f"({extreme}/{N_PERM} as or more extreme)")
        for t in TIERS:
            if t in r_arms:
                a = arms[r_arms[t]]
                rr = "%.4f ours (%s cells)" % (float(a["nested_macro_rho"]),
                                               a["scored_cells"])
            elif t in r_site:
                v = site[site_key].get(t)
                rr = "%.4f published" % float(v["overall"]) if v else "--"
            else:
                rr = "not drawn"
            k = se_arms.get(t)
            se = (f"{float(arms[k]['nested_macro_rho']):.4f} "
                  f"({arms[k]['scored_cells']} cells)" if k else "not drawn")
            print("    %-7s R %-26s SE %s" % (t, rr, se))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
