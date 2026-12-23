"""Figure S1. Domain profiles."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter, FixedLocator, FixedFormatter

from figure_tools import (
    DATA,
    apply_figure_style,
    panel_letter,
    save_at_width,
    TGFBI,
    PERIOSTIN,
    DOMAIN_FILL,
    MM_PER_IN,
)

apply_figure_style()

FAS1_COL, MFAS_COL = "#8c5a2b", "#c99a6a"
COL = {"TGFBI": TGFBI, "periostin": PERIOSTIN, "Fas1": FAS1_COL, "Mfas": MFAS_COL}
TEXT_COL = dict(COL, Mfas="#a9763f")

oc = pd.read_csv(DATA.parents[1] / "results/tandem_omega_ci.csv")
TANDEM = ["TGFBI", "periostin", "Fas1", "Mfas"]
doms_b = ["EMI", "FAS1-1", "FAS1-2", "FAS1-3", "FAS1-4"]
DISPLAY = {"EMI": "CROPT"}
label_of = lambda d: DISPLAY.get(d, d)

arch = {
    "TGFBI": (
        683,
        "secreted",
        [
            (1, 23, "sig"),
            (43, 102, "EMI"),
            (103, 236, "FAS1-1"),
            (240, 371, "FAS1-2"),
            (375, 498, "FAS1-3"),
            (502, 632, "FAS1-4"),
        ],
    ),
    "periostin": (
        836,
        "secreted",
        [
            (1, 21, "sig"),
            (38, 97, "EMI"),
            (98, 230, "FAS1-1"),
            (234, 365, "FAS1-2"),
            (369, 492, "FAS1-3"),
            (496, 628, "FAS1-4"),
        ],
    ),
    "Fas1": (
        652,
        "GPI-anchored",
        [(21, 161, "FAS1-1"), (180, 327, "FAS1-2"), (331, 477, "FAS1-3"), (478, 630, "FAS1-4")],
    ),
    "Mfas": (
        905,
        "membrane-assoc.",
        [(300, 450, "FAS1-1"), (451, 595, "FAS1-2"), (596, 741, "FAS1-3"), (742, 877, "FAS1-4")],
    ),
}

fig = plt.figure(figsize=(150 / MM_PER_IN, 112 / MM_PER_IN))
gs = fig.add_gridspec(2, 1, height_ratios=[0.80, 2.00], hspace=0.18)

axA = fig.add_subplot(gs[0])
for i, (name, (length, loc, blocks)) in enumerate(arch.items()):
    y = len(arch) - 1 - i
    axA.plot([1, length], [y, y], color="0.72", lw=1.0, zorder=1, solid_capstyle="round")
    for start, end, label in blocks:
        axA.add_patch(
            FancyBboxPatch(
                (start, y - 0.30),
                end - start,
                0.60,
                boxstyle="round,pad=0,rounding_size=14",
                facecolor="0.88" if label == "sig" else DOMAIN_FILL[label],
                edgecolor="0.42",
                lw=0.55,
                zorder=2,
                mutation_aspect=0.010,
            )
        )
        if label != "sig":
            txt = label_of(label)
            axA.text(
                (start + end) / 2,
                y,
                txt,
                ha="center",
                va="center",
                fontsize=5.6 if len(txt) <= 3 else 4.9,
                zorder=3,
            )
    axA.text(
        -40, y, name, ha="right", va="center", fontsize=7.5, style="italic", color=TEXT_COL[name]
    )
    axA.text(960, y, loc, ha="left", va="center", fontsize=6.3, color="0.35")
axA.set_xlim(-250, 1180)
axA.set_ylim(-0.70, 3.70)
axA.axis("off")

axB = fig.add_subplot(gs[1])
xb = np.arange(5)
for g in TANDEM:
    s = oc[oc.gene == g].set_index("domain").reindex(doms_b)
    m = s.omega.notna().values
    axB.vlines(
        xb[m], s.ci_lo.values[m], s.ci_hi.values[m], color=COL[g], lw=0.9, zorder=2, clip_on=False
    )
    axB.plot(
        xb[m],
        s.omega.values[m],
        "-o",
        color=COL[g],
        ms=4.4 if g == "TGFBI" else 3.8,
        lw=1.8 if g == "TGFBI" else 1.4,
        zorder=3,
        clip_on=False,
    )
axB.set_xticks(xb)
axB.set_xticklabels([label_of(d) for d in doms_b], rotation=45, ha="right")
axB.set_yscale("log")
axB.set_ylabel("$\\omega$ (dN/dS)")


lo = oc.ci_lo.min() * 0.80
hi = oc.ci_hi.max() * 1.45
axB.set_ylim(lo, hi)
for ax, xs, fills in ((axB, xb, [DOMAIN_FILL[d] for d in doms_b]),):
    h = lo * (10**0.045 - 1)
    for j, f in enumerate(fills):
        ax.add_patch(
            Rectangle(
                (xs[j] - 0.40, lo * 0.945),
                0.80,
                h,
                facecolor=f,
                edgecolor="none",
                clip_on=False,
                zorder=4,
            )
        )
    ax.set_ylim(lo * 0.92, hi)
axB.margins(x=0.10)
_t = [0.04, 0.06, 0.1, 0.2, 0.3]
axB.yaxis.set_major_locator(FixedLocator(_t))
axB.yaxis.set_major_formatter(FixedFormatter([f"{v:g}" for v in _t]))
axB.yaxis.set_minor_formatter(NullFormatter())

axB.legend(
    handles=[
        Line2D([], [], color=COL[g], marker="o", ms=3.6, lw=1.8 if g == "TGFBI" else 1.4, label=g)
        for g in TANDEM
    ],
    loc="upper left",
    frameon=False,
    fontsize=6.8,
    handlelength=1.4,
    labelspacing=0.28,
    borderpad=0.0,
    ncol=2,
    columnspacing=1.2,
    bbox_to_anchor=(-0.01, 1.04),
)

panel_letter(axA, "a)", dx=-0.012, dy=1.00)
panel_letter(axB, "b)", dx=-0.075)

w, h = save_at_width(fig, "figS_fas1_profiles", width_mm=150.0)
print(f"figS_fas1_profiles: {w:.1f} x {h:.1f} mm")
