"""Figure 1. Motif copies and ancestral states."""

import csv, re
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

from figure_tools import DATA, apply_figure_style, set_frame, panel_letter, save_at_width, MM_PER_IN

records = {}
for line in open(DATA.parents[1] / "data/tgfbi_famsa.fasta"):
    if line.startswith(">"):
        key = line[1:].strip()
        records[key] = ""
    else:
        records[key] += line.strip()

human_key = [k for k in records if k.lower().startswith("homo")][0]
human_row = records[human_key]
HUMAN = human_row.replace("-", "")

col_of = {}
pos = 0
for i, ch in enumerate(human_row, 1):
    if ch != "-":
        pos += 1
        col_of[pos] = i


def conservation(residue):
    """Fraction of orthologues carrying the human residue, gaps excluded."""
    column = [records[k][col_of[residue] - 1] for k in records]
    ungapped = [c for c in column if c != "-"]
    return column.count(HUMAN[residue - 1]) / len(ungapped) if ungapped else 0.0


WINDOWS = [("FAS1-1", 219, 232), ("FAS1-2", 354, 367), ("FAS1-3", 481, 494), ("FAS1-4", 615, 628)]
_counts = {
    r["copy"]: r
    for r in csv.DictReader(
        open(DATA.parents[1] / "results/motif_window_variants.csv", encoding="utf-8")
    )
}
DYSTROPHY = [int(_counts[w[0]]["dystrophy"]) for w in WINDOWS]
GNOMAD = [int(_counts[w[0]]["gnomad_missense"]) for w in WINDOWS]
SKIP_ZYGOSITY = {"compound", "non-missense"}
MUTATED = {
    int(r["variant"][1:-1])
    for r in csv.DictReader(open(DATA.parents[1] / "data/kheir_table1.csv", encoding="utf-8"))
    if re.fullmatch(r"[A-Z]\d+[A-Z]", r["variant"] or "") and r["zygosity"] not in SKIP_ZYGOSITY
}

apply_figure_style()
_lrows = list(
    csv.DictReader(open(DATA.parents[1] / "results/fas14_ancestral_ladder.csv", encoding="utf-8"))
)
ladder = [(r["node"], r["seq"]) for r in _lrows]
PP = {r["node"]: [float(x) for x in r["pp"].split()] if r["pp"] else [] for r in _lrows}
PP_MIN = 0.9

fig = plt.figure(figsize=(180 / MM_PER_IN, 105 / MM_PER_IN))
gs = fig.add_gridspec(
    2, 2, width_ratios=[2.3, 1], height_ratios=[1.0, 0.80], wspace=0.32, hspace=0.34
)
axA = fig.add_subplot(gs[0, 0])
axB = fig.add_subplot(gs[0, 1])
axC = fig.add_subplot(gs[1, :])

cmap = mpl.colors.LinearSegmentedColormap.from_list("c", ["#ffffff", "#2b5f8e"])
for row, (name, start, end) in enumerate(WINDOWS):
    y = 3 - row
    for j, residue in enumerate(range(start, end + 1)):
        v = conservation(residue)
        axA.add_patch(
            Rectangle((j, y - 0.42), 0.94, 0.84, facecolor=cmap(v), edgecolor="0.75", lw=0.4)
        )
        axA.text(
            j + 0.47,
            y,
            HUMAN[residue - 1],
            ha="center",
            va="center",
            fontsize=8.1,
            color="white" if v > 0.62 else "0.15",
        )
        if name == "FAS1-4" and residue in MUTATED:
            axA.plot(j + 0.47, y - 0.62, marker="^", ms=3.4, color="#c0392b", clip_on=False)
    axA.text(-0.5, y, name, ha="right", va="center", fontsize=8.1)
    axA.text(14.3, y, f"{start}–{end}", ha="left", va="center", fontsize=8.1, color="0.45")

for x0, x1, label in ((0, 5, "integrin site"), (5, 10, "ATNGV")):
    axA.plot([x0 + 0.05, x1 - 0.11], [3.62, 3.62], color="0.3", lw=0.9, clip_on=False)
    axA.text((x0 + x1) / 2, 3.76, label, ha="center", fontsize=8.1, color="0.3")

axA.set_xlim(-3.4, 15.6)
axA.set_ylim(-0.95, 4.0)
axA.axis("off")
bar = fig.colorbar(
    mpl.cm.ScalarMappable(cmap=cmap, norm=mpl.colors.Normalize(0, 1)),
    ax=axA,
    orientation="horizontal",
    fraction=0.05,
    pad=0.04,
    aspect=34,
)
bar.set_label("conservation", fontsize=8.1)
bar.ax.tick_params(labelsize=8.1)

y = np.arange(4)[::-1]
h = 0.3
axB.barh(y + h * 0.62, GNOMAD, height=h, color="#9aa5ad")
axB.barh(y - h * 0.62, DYSTROPHY, height=h, color="#c0392b")
for yy, v in zip(y + h * 0.62, GNOMAD):
    axB.text(v + 0.35, yy, str(v), va="center", fontsize=8.1, color="#6c767d")
for yy, v in zip(y - h * 0.62, DYSTROPHY):
    axB.text(v + 0.35, yy, str(v), va="center", fontsize=8.1, color="#c0392b", fontweight="bold")
axB.set_yticks(y)
axB.set_yticklabels([n for n, _, _ in WINDOWS], fontsize=8.1)
axB.set_xlim(0, 17.5)
axB.set_ylim(-0.75, 3.95)
axB.set_xlabel("variants in window")
axB.legend(
    handles=[
        Line2D([], [], color="#c0392b", lw=4, label="dystrophy"),
        Line2D([], [], color="#9aa5ad", lw=4, label="gnomAD missense"),
    ],
    frameon=False,
    fontsize=8.1,
    loc="lower left",
    bbox_to_anchor=(0.0, 1.0),
    handlelength=1.1,
    borderpad=0.0,
    labelspacing=0.3,
)
set_frame(axB)
panel_letter(axA, "a)", dx=-0.04, dy=1.01, size=10)
panel_letter(axB, "b)", dx=-0.30, size=10)

HUMAN_LADDER = ladder[-1][1]
START = 611
DIFF_FILL = "#eab8ac"
MOTIF_FILL = "#bcd7ea"
SAME_FILL = "#ffffff"
m0, m1 = 620 - START, 625 - START

for r, (name, seq) in enumerate(ladder):
    y = len(ladder) - 1 - r
    for j, ch in enumerate(seq):
        differs = ch != HUMAN_LADDER[j] and name != "human"
        in_motif = m0 <= j < m1
        fc = DIFF_FILL if differs else (MOTIF_FILL if in_motif else SAME_FILL)
        weak = bool(PP[name]) and PP[name][j] < PP_MIN
        axC.add_patch(
            Rectangle(
                (j, y - 0.40),
                0.94,
                0.80,
                zorder=1,
                facecolor=fc,
                edgecolor="0.45" if weak else "0.78",
                lw=0.7 if weak else 0.4,
                linestyle=(0, (1.4, 1.1)) if weak else "solid",
            )
        )
        axC.text(
            j + 0.47,
            y,
            ch,
            ha="center",
            va="center",
            fontsize=8.1,
            zorder=2,
            color="0.52" if weak else "0.12",
            fontweight="bold" if differs and not weak else "normal",
        )
    axC.text(
        -0.6,
        y,
        name,
        ha="right",
        va="center",
        fontsize=8.1,
        style="normal" if name == "human" else "italic",
    )

axC.add_patch(
    Rectangle(
        (m0 - 0.06, -0.47),
        (m1 - m0) - 0.00,
        len(ladder) - 0.06,
        facecolor="none",
        edgecolor="#2b5f8e",
        lw=0.9,
        zorder=3,
    )
)
axC.text(
    (m0 + m1) / 2,
    len(ladder) - 0.30,
    "ATNGV",
    ha="center",
    va="bottom",
    fontsize=8.1,
    color="#2b5f8e",
    fontweight="bold",
)

for pos in (611, 615, 620, 625, 630):
    axC.text(pos - START + 0.47, -0.62, str(pos), ha="center", va="top", fontsize=8.1, color="0.45")

axC.text(
    len(HUMAN_LADDER) + 0.9,
    (len(ladder) - 1) / 2,
    "dotted border:\nposterior < 0.9",
    ha="left",
    va="center",
    fontsize=8.1,
    color="0.45",
    linespacing=1.25,
)
axC.set_xlim(-6.2, len(HUMAN_LADDER) + 7.4)
axC.set_ylim(-1.15, len(ladder) + 0.45)
axC.axis("off")
panel_letter(axC, "c)", dx=-0.012, dy=1.02, size=10)

w, hgt = save_at_width(fig, "fig3_motif")
print(f"fig3_motif: {w:.1f} x {hgt:.1f} mm")
