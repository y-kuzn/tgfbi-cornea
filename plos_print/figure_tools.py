"""Shared figure styles and export settings."""

import matplotlib as mpl
import matplotlib.pyplot as plt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "figures" / "data"
MM_PER_IN = 25.4
FULL_WIDTH_MM = 186.0

AMYLOID = "#1b6ca8"
GRANULAR = "#e07b39"
GRANULAR_GREY = "#aab4bb"
TGFBI = "#1b6ca8"
PERIOSTIN = "#aab4bb"
INTEGRIN = "#13505b"
ATNGV = "#7b3f9d"
DOMAIN_FILL = {
    "EMI": "#d8d8d8",
    "FAS1-1": "#dce9f3",
    "FAS1-2": "#c2dbec",
    "FAS1-3": "#a7cde4",
    "FAS1-4": "#7fb6d8",
}


def apply_figure_style():
    """Typography and line weights used across the set."""
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.size": 8,
            "axes.labelsize": 8,
            "axes.titlesize": 8,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 7,
            "lines.linewidth": 1.2,
            "axes.linewidth": 0.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "xtick.major.size": 3,
            "ytick.major.size": 3,
            "savefig.dpi": 300,
            "svg.fonttype": "path",
            "pdf.fonttype": 42,
            "savefig.bbox": None,
        }
    )


    mpl.rcParams.update({
        "font.family": "Arial", "font.sans-serif": ["Arial"], "font.size": 8.4,
        "xtick.labelsize": 8.2, "ytick.labelsize": 8.2, "legend.fontsize": 8.1,
        "axes.labelsize": 8.4, "mathtext.fontset": "custom", "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
        "mathtext.sf": "Arial", "mathtext.cal": "Arial", "mathtext.tt": "Arial",
    })


def set_frame(ax):
    """Drop the top and right spines."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def panel_letter(ax, letter, dx=-0.18, dy=1.02, size=9):
    """Place a lower-case panel letter outside the axes, as 'a)' not 'A'."""
    ax.text(
        dx,
        dy,
        letter,
        transform=ax.transAxes,
        fontsize=size,
        fontweight="bold",
        va="top",
        ha="left",
    )


def save_at_width(fig, stem, width_mm=FULL_WIDTH_MM, dpi=600, pad=0.04, tol=0.1, max_iter=8):
    """Export a cropped PNG and PDF at the requested width."""
    import io
    from PIL import Image

    def achieved():
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight", pad_inches=pad)
        buf.seek(0)
        w, h = Image.open(buf).size
        return w / dpi * MM_PER_IN, h / dpi * MM_PER_IN

    for _ in range(max_iter):
        cur, _ = achieved()
        if abs(cur - width_mm) < tol:
            break
        w, h = fig.get_size_inches()
        fig.set_size_inches(w * width_mm / cur, h * width_mm / cur)
    fig.savefig(f"{stem}.png", dpi=dpi, bbox_inches="tight", pad_inches=pad)
    fig.savefig(f"{stem}.pdf", bbox_inches="tight", pad_inches=pad)
    return achieved()
