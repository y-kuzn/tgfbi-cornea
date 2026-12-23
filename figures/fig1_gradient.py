"""Plot domain identity and omega."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D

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

gi = pd.read_csv(DATA.parents[1] / "results/paralog_identity_matched.csv")
_oc = pd.read_csv(DATA.parents[1] / "results/paralog_omega_ci.csv")
_oc["key"] = _oc.domain.replace({"EMI-CROPT": "EMI"})
om = _oc.pivot(index="key", columns="gene", values="omega").rename(
    columns={"tgfbi": "TGFBI", "postn": "POSTN"}
)
om_lo = _oc.pivot(index="key", columns="gene", values="ci_lo").rename(
    columns={"tgfbi": "TGFBI", "postn": "POSTN"}
)
om_hi = _oc.pivot(index="key", columns="gene", values="ci_hi").rename(
    columns={"tgfbi": "TGFBI", "postn": "POSTN"}
)

doms = list(DOMAIN_FILL)

arch = {
    "TGFBI": (
        683,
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
        [
            (1, 21, "sig"),
            (38, 97, "EMI"),
            (98, 230, "FAS1-1"),
            (234, 365, "FAS1-2"),
            (369, 492, "FAS1-3"),
            (496, 628, "FAS1-4"),
        ],
    ),
}

fig = plt.figure(figsize=(180 / MM_PER_IN, 108 / MM_PER_IN))
gs = fig.add_gridspec(2, 2, height_ratios=[0.8, 2.05], hspace=0.40, wspace=0.28)

axA = fig.add_subplot(gs[0, :])
for i, (name, (length, blocks)) in enumerate(arch.items()):
    y = 1 - i
    axA.plot([1, length], [y, y], color="0.72", lw=1.1, zorder=1, solid_capstyle="round")
    for start, end, label in blocks:
        axA.add_patch(
            FancyBboxPatch(
                (start, y - 0.28),
                end - start,
                0.56,
                boxstyle="round,pad=0,rounding_size=14",
                facecolor="0.88" if label == "sig" else DOMAIN_FILL[label],
                edgecolor="0.42",
                lw=0.6,
                zorder=2,
                mutation_aspect=0.012,
            )
        )
        if label != "sig":
            axA.text((start + end) / 2, y, label, ha="center", va="center", fontsize=6, zorder=3)
    axA.text(-45, y, name, ha="right", va="center", fontsize=8, style="italic")
axA.set_xlim(-235, 900)
axA.set_ylim(-0.62, 1.62)
axA.axis("off")

axB = fig.add_subplot(gs[1, 0])
axC = fig.add_subplot(gs[1, 1])
x = np.arange(5)

om = om.reindex(doms)
om_lo = om_lo.reindex(doms)
om_hi = om_hi.reindex(doms)
for ax, y_tgfbi, y_postn, ylab in (
    (axB, gi.TGFBI.values, gi.POSTN.values, "amino-acid identity"),
    (axC, om["TGFBI"].values, om["POSTN"].values, "$\\omega$ (dN/dS)"),
):
    if ax is axC:
        for g, colour, zo in (("POSTN", PERIOSTIN, 2), ("TGFBI", TGFBI, 3)):
            ax.vlines(
                x, om_lo[g].values, om_hi[g].values, color=colour, lw=1.0, zorder=zo, clip_on=False
            )
    ax.plot(x, y_postn, "-o", color=PERIOSTIN, ms=4.2, lw=1.5, zorder=2, clip_on=False)
    ax.plot(x, y_tgfbi, "-o", color=TGFBI, ms=5, lw=2.0, zorder=3, clip_on=False)
    ax.set_xticks(x)
    ax.set_xticklabels(doms, rotation=45, ha="right")
    ax.margins(0.11)
    ax.set_ylabel(ylab)
    lo, hi = ax.get_ylim()
    h = (hi - lo) * 0.035
    for j, d in enumerate(doms):
        ax.add_patch(
            Rectangle(
                (j - 0.42, lo - h * 2.1),
                0.84,
                h,
                facecolor=DOMAIN_FILL[d],
                edgecolor="none",
                clip_on=False,
                zorder=4,
            )
        )
    ax.set_ylim(lo - h * 2.6, hi)

axB.legend(
    handles=[
        Line2D([], [], color=TGFBI, marker="o", ms=4, lw=2, label="TGFBI"),
        Line2D([], [], color=PERIOSTIN, marker="o", ms=4, lw=1.5, label="periostin"),
    ],
    loc="lower left",
    frameon=False,
    fontsize=7,
    handlelength=1.5,
    borderpad=0.0,
    bbox_to_anchor=(0.01, 0.02),
)

panel_letter(axA, "a)", dx=-0.015, dy=0.98)
panel_letter(axB, "b)")
panel_letter(axC, "c)")

w, h = save_at_width(fig, "fig1_gradient")
print(f"fig1_gradient: {w:.1f} x {h:.1f} mm")
