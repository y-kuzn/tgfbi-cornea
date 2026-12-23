"""Figure 2. Interdomain shielding."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image

from figure_tools import DATA, apply_figure_style, AMYLOID, GRANULAR, MM_PER_IN

apply_figure_style()
MM = 1 / MM_PER_IN

profile = pd.read_csv(DATA.parents[1] / "results/fas14_rsa_profile.csv")
variants = pd.read_csv(DATA.parents[1] / "results/figure_variants.csv")
amyloid = variants[variants.deposit == "amyloid"]
granular = variants[variants.deposit == "granular"]

renders = [
    Image.open(DATA / f).convert("RGB") for f in ("interface_fas14.png", "interface_fas13.png")
]
box = None
for im in renders:
    filled = np.array(im).min(2) < 248
    rows = np.where(filled.any(1))[0]
    cols = np.where(filled.any(0))[0]
    b = (cols[0], rows[0], cols[-1], rows[-1])
    box = (
        b
        if box is None
        else (min(box[0], b[0]), min(box[1], b[1]), max(box[2], b[2]), max(box[3], b[3]))
    )
margin = 18
box = (
    max(box[0] - margin, 0),
    max(box[1] - margin, 0),
    min(box[2] + margin, renders[0].width),
    min(box[3] + margin, renders[0].height),
)
face_fas14, face_fas13 = [im.crop(box) for im in renders]
assert face_fas14.size == face_fas13.size, "panels b and c must share one crop"

W = 180 * MM
left, right, gap = 0.085, 0.012, 0.030
panel_w = (1 - left - right - gap) / 2
panel_h = W * panel_w * face_fas14.height / face_fas14.width
prof_h = 40 * MM
vgap = 19 * MM
top = 13 * MM
fig_h = prof_h + panel_h + vgap + top

fig = plt.figure(figsize=(W, fig_h))
ax = fig.add_axes([left, (panel_h + vgap) / fig_h, 1 - left - right, prof_h / fig_h])
ax.axvspan(614.5, 624.5, color="#2b5f8e", alpha=0.10, lw=0, zorder=0)
ax.axhspan(0, 0.10, color="0.90", lw=0, zorder=0)
ax.fill_between(profile.pos, 0, profile.rsa_fulllength, color="#cddfec", lw=0, zorder=1)
ax.plot(profile.pos, profile.rsa_isolated, lw=0.6, color="0.55", zorder=2)
ax.plot(profile.pos, profile.rsa_fulllength, lw=0.9, color="#15486e", zorder=3)
ax.plot(
    amyloid.pos, amyloid.rsa, "v", ms=3.6, mfc=AMYLOID, mec="white", mew=0.5, ls="none", zorder=6
)
ax.plot(
    granular.pos, granular.rsa, "o", ms=3.4, mfc=GRANULAR, mec="white", mew=0.5, ls="none", zorder=6
)
ax.set_xlim(502, 632)
ax.set_ylim(0, 0.92)
ax.set_xticks(range(510, 631, 20))
ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8])
ax.set_xlabel("Residue", labelpad=1.5)
ax.set_ylabel("Relative solvent\naccessibility", labelpad=2)
ax.text(631, 0.045, "buried", ha="right", va="center", fontsize=5.8, color="0.40")
ax.text(
    619.5,
    0.875,
    "integrin site\n+ ATNGV",
    ha="center",
    va="top",
    fontsize=5.8,
    color="#2b5f8e",
    linespacing=1.15,
)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.legend(
    handles=[
        Line2D([], [], color="0.55", lw=0.6, label="isolated FAS1-4 (2VXP)"),
        Patch(fc="#cddfec", ec="#15486e", lw=0.9, label="assembled protein (5NV6)"),
        Line2D(
            [],
            [],
            marker="v",
            color="none",
            mfc=AMYLOID,
            mec="white",
            mew=0.5,
            ms=3.6,
            label="amyloid variant",
        ),
        Line2D(
            [],
            [],
            marker="o",
            color="none",
            mfc=GRANULAR,
            mec="white",
            mew=0.5,
            ms=3.4,
            label="granular variant",
        ),
    ],
    loc="lower left",
    bbox_to_anchor=(0, 1.02, 1, 0.12),
    mode="expand",
    ncol=4,
    frameon=False,
    fontsize=6.0,
    handlelength=1.3,
    handletextpad=0.4,
    columnspacing=1.0,
    borderpad=0.0,
)
ax.text(
    -0.075,
    1.20,
    "a)",
    transform=ax.transAxes,
    ha="left",
    va="bottom",
    fontsize=8,
    fontweight="bold",
)

for image, x, letter in ((face_fas14, left, "b"), (face_fas13, left + panel_w + gap, "c")):
    axi = fig.add_axes([x, 0.0, panel_w, panel_h / fig_h])
    axi.imshow(image)
    axi.axis("off")
    axi.text(
        0.0,
        0.99,
        f"{letter})",
        transform=axi.transAxes,
        ha="left",
        va="top",
        fontsize=8,
        fontweight="bold",
    )

fig.savefig("fig5_structure.png", dpi=600, bbox_inches=None)
fig.savefig("fig5_structure.pdf", bbox_inches=None)
print(f"fig5_structure: 180.0 x {fig_h / MM:.1f} mm")
