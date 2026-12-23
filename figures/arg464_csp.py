#!/usr/bin/env python3
"""Plot Arg464 contacts and chemical shifts."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"


def read(filename):
    with (RESULTS / filename).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


structure = read("arg_motif_distances.csv") + read("arg_flank_distances.csv")
nmr = [row for row in read("arg464_csp.csv") if 619 <= int(row["position"]) <= 625]
residues = [r["aa"] + r["position"] for r in nmr]
if residues != ["M619", "A620", "T621", "N622", "G623", "V624", "V625"]:
    raise ValueError("Check the 619-625 assignments")
ticks = np.arange(len(residues))

from figure_tools import (
    apply_figure_style,
    set_frame,
    panel_letter,
    save_at_width,
    FULL_WIDTH_MM,
    MM_PER_IN,
    TGFBI,
    PERIOSTIN,
    GRANULAR,
)

apply_figure_style()
fig, (ax, bx, cx) = plt.subplots(
    3,
    1,
    figsize=(FULL_WIDTH_MM / MM_PER_IN, 150 / MM_PER_IN),
    gridspec_kw={"height_ratios": [1.15, 1.18, 0.82]},
)
fig.subplots_adjust(left=0.201, right=0.99, top=0.98, bottom=0.17, hspace=0.45)
for panel, letter in zip((ax, bx, cx), ("a)", "b)", "c)")):
    panel.set_xlim(-0.5, 6.5)
    panel.set_xticks(ticks, residues)
    set_frame(panel)
    panel_letter(panel, letter, dx=-0.247, dy=1.05)

ax.set_ylabel("minimum distance (Å)")
ax.set_ylim(2, 9.5)
ax.set_yticks([3, 5, 7, 9])
ax.axhline(5, color="#6c767d", lw=0.7, ls=(0, (4, 2)))
for entry, chain, color, marker, offset in [
    ("5NV6", "A", TGFBI, "o", -0.19),
    ("5NV6", "B", TGFBI, "o", -0.114),
    ("7ASG", "A", "#404040", "s", -0.038),
    ("7AS7", "A", "#404040", "s", 0.038),
    ("5YJG", "A", PERIOSTIN, "^", 0.114),
    ("5YJH", "A", PERIOSTIN, "^", 0.19),
]:
    rows = [r for r in structure if r["entry"] == entry and r["chain"] == chain]
    rows.sort(key=lambda r: int(r["residue"]))
    expected = "MTTNGVI" if entry.startswith("5YJ") else "MATNGVV"
    if "".join(r["aa"] for r in rows) != expected:
        raise ValueError(f"Check motif and flanks in {entry} {chain}")
    ax.scatter(
        ticks + offset,
        [float(r["min_heavy_A"]) for r in rows],
        marker=marker,
        color=color,
        s=15,
        edgecolor="white",
        lw=0.3,
        zorder=4,
    )
keys = [
    Line2D([], [], marker=m, color=c, ls="none", markersize=4, label=l)
    for l, c, m in [
        ("TGFBIp (WT)", TGFBI, "o"),
        ("TGFBIp (R555W / R124H)", "#404040", "s"),
        ("Periostin (WT)", PERIOSTIN, "^"),
    ]
]
ax.legend(
    handles=keys,
    ncol=3,
    loc="upper left",
    frameon=False,
    handletextpad=0.2,
    columnspacing=1.2,
    borderaxespad=0.1,
)

bx.set_ylim(0, 1.0)
bx.set_yticks([0, 0.5, 1.0])
bx.set_ylabel("amide CSP (ppm)")
references = {"18466": "Aarhus", "11311": "RIKEN"}
for ref, offset, color in [("18466", -0.15, TGFBI), ("11311", 0.15, PERIOSTIN)]:
    values = [float(r[f"tandem_vs_{ref}_csp_centered_ppm"]) for r in nmr]
    bx.bar(
        ticks + offset,
        values,
        width=0.27,
        color=color,
        label=f"Tandem vs isolated ({references[ref]})",
    )
for name, label, symbol, offset in [
    ("isolated_11311_vs_18466", "Isolated WT vs WT", "o", -0.08),
    ("isolated_r555w_vs_wt", "Isolated R555W vs WT", "x", 0.08),
]:
    bx.scatter(
        ticks + offset,
        [float(r[name + "_csp_ppm"]) for r in nmr],
        marker=symbol,
        color="#222222",
        s=11,
        linewidth=0.85,
        zorder=4,
        label=label,
        clip_on=False,
    )
handles, labels = bx.get_legend_handles_labels()
idx = (2, 3, 0, 1)
bx.legend(
    [handles[i] for i in idx],
    [labels[i] for i in idx],
    loc="upper right",
    frameon=False,
    fontsize=7,
    labelspacing=0.35,
    handlelength=1.55,
    borderaxespad=0.1,
)

modes = {"raw": "uncentered", "centered": "centered"}
rows = [(ref, mode) for ref in references for mode in modes]
margins = np.array(
    [[float(r[f"margin_{ref}_{mode}_ppm"]) for r in nmr] for ref, mode in rows]
)
limit = np.ceil(np.abs(margins).max() * 4) / 4
palette = LinearSegmentedColormap.from_list("margin", [GRANULAR, "white", TGFBI], N=257)
grid = cx.pcolormesh(
    margins,
    cmap=palette,
    vmin=-limit,
    vmax=limit,
    edgecolors="white",
    linewidth=0.7,
)
cx.set_xlim(0, len(residues))
cx.set_ylim(len(rows), 0)
cx.set_xticks(ticks + 0.5, residues)
cx.set_yticks(
    np.arange(len(rows)) + 0.5,
    [f"{references[ref]}, {modes[mode]}" for ref, mode in rows],
)
cx.tick_params(axis="both", length=0)
cx.set_frame_on(False)
iy, ix = np.where(margins > 0)
dots = cx.scatter(
    ix + 0.5,
    iy + 0.5,
    color="#222222",
    edgecolor="white",
    linewidth=0.5,
    s=12,
    label="Above threshold",
)
bar = fig.colorbar(
    grid,
    cax=fig.add_axes([0.26, 0.076, 0.40, 0.022]),
    orientation="horizontal",
    ticks=np.arange(-limit, limit + 0.001, 0.25),
    format="%g",
)
bar.outline.set_linewidth(0.45)
bar.ax.tick_params(length=2, width=0.55, pad=2)
bar.set_label("CSP − threshold (ppm)", labelpad=3)
fig.legend(
    handles=[dots],
    loc="center left",
    bbox_to_anchor=(0.70, 0.087),
    frameon=False,
    handletextpad=0.25,
)
save_at_width(fig, str(HERE / "arg464_csp"))
plt.close(fig)
