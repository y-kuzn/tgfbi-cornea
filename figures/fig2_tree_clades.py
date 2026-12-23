"""Figure S2. FAS1 clades."""

import re
import csv
import numpy as np
import matplotlib.pyplot as plt
from svglib.svglib import svg2rlg
from reportlab.graphics import renderPDF
from reportlab.pdfgen import canvas as rcanvas

from figure_tools import DATA, apply_figure_style, set_frame

apply_figure_style()
PT_PER_MM = 72 / 25.4

svg = open(DATA / "itol_tree_export.svg", encoding="utf-8", errors="replace").read()
CROP = 1010
svg = re.sub(r'width="\d+"', f'width="{CROP}"', svg, count=1)
svg = re.sub(r'viewBox="[^"]*"', f'viewBox="0,0,{CROP},668"', svg, count=1)
open("tree_cropped.svg", "w", encoding="utf-8").write(svg)

fig, ax = plt.subplots(figsize=(56 / 25.4, 1.35))
values = [
    (r["domain_position"], int(r["smallest_clade_size"]))
    for r in csv.DictReader(open(DATA.parents[1] / "results/domain_clades.csv", encoding="utf-8"))
]
y = np.arange(4)[::-1]
for yy, (name, n) in zip(y, values):
    colour = "#e07b39" if name == "D4" else "#2b5f8e"
    ax.barh(yy, n, height=0.58, color=colour, edgecolor="none")
    ax.text(n + 5, yy, str(n), va="center", fontsize=7, color=colour, fontweight="bold")
ax.set_xlim(0, 212)
ax.set_ylim(-0.62, 3.62)
ax.set_yticks(y)
ax.set_yticklabels([n for n, _ in values])
ax.set_xticks([0, 194])
set_frame(ax)
fig.savefig("panel_b.svg", bbox_inches="tight")
plt.close(fig)

tree = svg2rlg("tree_cropped.svg")
panel_b = svg2rlg("panel_b.svg")
# Restore the SVG width in points.
width_pt = float(re.search(r'width="([0-9.]+)pt"', open("panel_b.svg", encoding="utf-8").read())[1])
factor = width_pt / panel_b.width
panel_b.scale(factor, factor)
panel_b.width *= factor
panel_b.height *= factor
FULL = 180 * PT_PER_MM
GAP = 4 * PT_PER_MM
tree_width = FULL - GAP - panel_b.width
scale = tree_width / tree.width
tree.width *= scale
tree.height *= scale
tree.scale(scale, scale)

height = max(tree.height, panel_b.height)
c = rcanvas.Canvas("fig2_tree_clades.pdf", pagesize=(FULL, height))
renderPDF.draw(tree, c, 0, (height - tree.height) / 2)
bx = tree_width + GAP
by = (height - panel_b.height) / 2
renderPDF.draw(panel_b, c, bx, by)
c.setFont("Helvetica-Bold", 8)
c.drawString(3, height - 11, "a)")
c.drawString(bx - 6, by + panel_b.height + 3, "b)")
c.save()
print(f"fig2_tree_clades: {FULL / PT_PER_MM:.1f} x {height / PT_PER_MM:.1f} mm")
