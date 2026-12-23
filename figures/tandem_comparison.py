#!/usr/bin/env python3
"""Compare interdomain distances in crystals and models."""
from pathlib import Path
import csv
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent


def read(name):
    with (OUT.parent / "results/tandems" / name).open() as fh:
        return list(csv.DictReader(fh))


cr = [r for r in read("crystals.csv") if r["gene"] == "TGFBI"]
pred = [r for r in read("both_ATNGV.csv") if r["confidence_screen"] == "1"]
if len(cr) != 8 or len(pred) != 85:
    raise ValueError("Unexpected tandem coverage")

from figure_tools import (
    apply_figure_style,
    set_frame,
    panel_letter,
    save_at_width,
    FULL_WIDTH_MM,
    MM_PER_IN,
    TGFBI,
)

apply_figure_style()
fig, axes = plt.subplots(1, 2, figsize=(FULL_WIDTH_MM / MM_PER_IN, 64 / MM_PER_IN))
fig.subplots_adjust(left=0.14, right=0.95, bottom=0.22, top=0.92, wspace=0.45)
for i, (ax, pair, key, label) in enumerate(
    [
        (axes[0], "D1-D2", "d12_CO", "position 201 to Ala359 O (Å)"),
        (axes[1], "D3-D4", "d34_CO", "Arg464 to Ala620 O (Å)"),
    ]
):
    set_frame(ax)
    panel_letter(ax, "a)" if i == 0 else "b)", dx=-0.285, dy=1.05)
    ax.set_xlim(2.3, 7.1)
    ax.set_ylim(-0.5, 4.65)
    ax.set_xlabel(label)
    ax.set_xticks([2.5, 3.5, 4.5, 5.5, 6.5])
    ax.set_yticks([4, 3, 2, 1, 0], ["human X-ray", "Gln201", "His201", "Lys201", "Tyr201"])
    ax.axvline(3.5, color="#6c767d", lw=0.7, ls=(0, (4, 2)))
    ax.axhline(3.5, color="#cccccc", lw=0.6)
    ax.text(7, 4.48, "≤3.5 Å", ha="right", va="center", fontsize=6.5, color="#444444")
    crystals = [float(r["tip_to_first_CO_A"]) for r in cr if r["pair"] == pair]
    ax.scatter(
        crystals,
        [4.23, 4.075, 3.925, 3.77],
        marker="D",
        s=13,
        fc="#444444",
        ec="white",
        lw=0.4,
        zorder=3,
    )
    ax.text(7, 4, f"{sum(x<=3.5 for x in crystals)}/4", ha="right", va="center", fontsize=7)
    rng = np.random.default_rng(164)
    for j, aa in enumerate("QHKY"):
        vals = [float(r[key]) for r in pred if r["aa201"] == aa]
        jitter = np.zeros(len(vals)) if len(vals) == 1 else np.linspace(-0.23, 0.23, len(vals))
        rng.shuffle(jitter)
        ax.scatter(vals, 3 - j + jitter, s=10, alpha=0.78, color=TGFBI, lw=0, zorder=3)
        ax.text(
            7,
            3 - j,
            f"{sum(v<=3.5 for v in vals)}/{len(vals)}",
            ha="right",
            va="center",
            fontsize=7,
        )
save_at_width(fig, str(OUT / "tandem_comparison"))
plt.close(fig)
