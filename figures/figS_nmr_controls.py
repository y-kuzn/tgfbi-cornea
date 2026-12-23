"""Figure S3. Backbone chemical shifts."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from pathlib import Path
from figure_tools import (
    AMYLOID,
    MM_PER_IN,
    FULL_WIDTH_MM,
    apply_figure_style,
    set_frame,
    panel_letter,
    save_at_width,
)

VARIANT = "centered"  # Use "raw" to skip centring.
GREY, BAND, DASH = "#aab4bb", "#ebebeb", "#6c767d"

HERE = Path(__file__).resolve().parent
df = pd.read_csv(HERE.parent / "results" / "TGFBI_Supplementary_Data_CSP.csv")
res = df["tgfbip_residue"].to_numpy()
contact = df["fas1_3_contact"].to_numpy().astype(bool)

suf = "_centered" if VARIANT == "centered" else "_raw"
PANELS = [
    (f"tandem_vs_18466_csp{suf}_ppm", f"tandem_vs_18466_above_cutoff{suf}"),
    (f"tandem_vs_11311_csp{suf}_ppm", f"tandem_vs_11311_above_cutoff{suf}"),
    ("isolated_11311_vs_18466_csp_ppm", "isolated_11311_vs_18466_above_cutoff"),
    ("isolated_r555w_vs_wt_csp_ppm", "isolated_r555w_vs_wt_above_cutoff"),
]

runs = []
for r in res[contact]:
    if runs and r == runs[-1][1] + 1:
        runs[-1][1] = r
    else:
        runs.append([r, r])

apply_figure_style()
fig, axes = plt.subplots(4, 1, sharex=True, figsize=(FULL_WIDTH_MM / MM_PER_IN, 138 / MM_PER_IN))

for ax, (vcol, fcol) in zip(axes, PANELS):
    v = df[vcol].to_numpy()
    hi = df[fcol].to_numpy().astype(bool)
    med = np.median(v)
    thr = med + 3 * 1.4826 * np.median(np.abs(v - med))
    assert np.array_equal(v > thr, hi), f"{vcol}: cut-off column disagrees with median + 3 sigma"
    for a, b in runs:
        ax.axvspan(a - 0.5, b + 0.5, color=BAND, lw=0, zorder=0)
    ax.vlines(res[~hi], 0, v[~hi], color=GREY, lw=1.0, zorder=2)
    ax.vlines(res[hi], 0, v[hi], color=AMYLOID, lw=1.6, zorder=3)
    ax.axhline(thr, ls=(0, (4, 2)), lw=0.7, color=DASH, zorder=4)
    ax.set_ylim(0, 1.42)
    ax.set_yticks([0, 0.5, 1.0])
    ax.set_xlim(498, 637)
    ax.set_xticks(range(500, 640, 20))
    set_frame(ax)

for ax, letter in zip(axes, ("a)", "b)", "c)", "d)")):
    panel_letter(ax, letter, dx=-0.062, dy=1.06, size=9)

axes[-1].set_xlabel("Residue in TGFBIp")
fig.supylabel("Amide chemical-shift perturbation (ppm)", fontsize=8, x=0.012)
axes[0].legend(
    handles=[
        Patch(facecolor=BAND, label="contacts FAS1-3 in 5NV6"),
        Line2D([], [], ls=(0, (4, 2)), lw=0.7, color=DASH, label="median + 3\u03c3"),
    ],
    loc="upper right",
    frameon=False,
    fontsize=6.3,
    handlelength=1.5,
    borderpad=0.1,
    labelspacing=0.3,
)
fig.subplots_adjust(left=0.095, right=0.99, top=0.96, bottom=0.085, hspace=0.20)

w, h = save_at_width(fig, str(HERE / "figS_nmr_controls"))
print(f"figS_nmr_controls ({VARIANT}): {w:.1f} x {h:.1f} mm")
