#!/usr/bin/env python
"""One palette and one rcParams block for every paper figure (Figures 2-7).

Before this module each figure script carried its own constants and they had
drifted: three different blues (#2a78d6 / #1f6fd0 / #1b4f8c), two light blues,
two oranges, two grid greys, and two font stacks -- one of which named fonts
this machine does not have, so two figures silently rendered in the default
sans while the rest were serif.

Import `rc()` and the colour tokens; do not re-declare either in a figure.
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --- categorical slots -------------------------------------------------
# BLUE/ORANGE are the validated pair (see references/palette.md); CVD dE:
# normal 33.6 / protan 24.5 / deutan 31.6 / tritan 43.8, all pass. Their
# greyscale luminance gap is only 0.090, so any figure using both must also
# separate them by marker, dash or hatch -- never by hue alone.
BLUE = "#2a78d6"        # our arms, the with-evidence series
BLUE_LIGHT = "#a9cbf0"  # the same series de-emphasised: arrows, second bars
ORANGE = "#eb6834"      # the contrasting series
GREY = "#8e8d88"        # published / no-evidence reference points

# --- ink and furniture -------------------------------------------------
INK = "#0b0b0b"         # body text on the figure
INK2 = "#52514e"        # axes, ticks, secondary labels
GRID = "#e6e5e1"        # grid lines
BAND = "#f6f5f2"        # zebra banding

# one hue per model, for the only figure that encodes model identity by
# colour (Figure 5); slot 3 is BLUE so it agrees with the rest of the paper
MODEL_HUES = ["#0f7b6c", "#c25e1a", BLUE, "#b5467f",
              "#4a7c1f", "#4a3aa7", "#5a5f6b"]

WIDTH = 5.5             # inches; the paper's text block


def rc(**over) -> None:
    """Apply the shared rcParams. Pass overrides only for genuine exceptions."""
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Nimbus Roman", "Times New Roman", "Liberation Serif"],
        "mathtext.fontset": "stix",
        "font.size": 8.5, "axes.labelsize": 8.5, "axes.titlesize": 8.5,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
        "figure.facecolor": "white", "axes.facecolor": "white",
        "axes.linewidth": 0.6, "xtick.major.width": 0.6,
        "ytick.major.width": 0.6, "hatch.linewidth": 0.7,
        "pdf.fonttype": 42, "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02, "savefig.dpi": 260,
        **over,
    })


def save(fig, path, width: float = WIDTH, pad: float = 0.02) -> None:
    """Write the figure so the PDF is exactly `width` inches across.

    `bbox_inches="tight"` crops to whatever the labels happen to occupy, so the
    six figures came out 4.70-5.59 in wide. LaTeX then scaled each to
    \linewidth, which silently multiplied their font sizes by 0.98 to 1.17 --
    undoing the shared rcParams. Here the figure is rescaled until its tight
    bounding box is just under `width`, then padded symmetrically to exactly
    `width`, so every figure lands in the document at 1:1.
    """
    from matplotlib.transforms import Bbox

    def tight():
        fig.canvas.draw()
        return fig.get_tightbbox(fig.canvas.get_renderer()).padded(pad)

    for _ in range(6):                       # converges in two or three passes
        bb = tight()
        if 0.995 * width <= bb.width <= width:
            break
        w, h = fig.get_size_inches()
        fig.set_size_inches(w * (0.998 * width / bb.width), h)
    bb = tight()
    cx = 0.5 * (bb.x0 + bb.x1)
    fig.savefig(path, bbox_inches=Bbox.from_extents(cx - width / 2, bb.y0,
                                                    cx + width / 2, bb.y1))


def tidy(ax, which="y", spines=("top", "right")) -> None:
    """Grid on one axis, the usual spines off, ticks in INK2."""
    ax.set_axisbelow(True)
    (ax.yaxis if which == "y" else ax.xaxis).grid(True, color=GRID, lw=0.5)
    (ax.xaxis if which == "y" else ax.yaxis).grid(False)
    for s in spines:
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom", "top", "right"):
        if ax.spines[s].get_visible():
            ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, length=2.5)
