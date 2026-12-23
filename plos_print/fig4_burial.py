"""Figure 3. RSA and deposit class."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import fisher_exact, mannwhitneyu
from scipy.stats.contingency import odds_ratio

from figure_tools import (
    DATA,
    apply_figure_style,
    set_frame,
    panel_letter,
    save_at_width,
    AMYLOID,
    GRANULAR_GREY,
    MM_PER_IN,
)

core = pd.read_csv(DATA.parents[1] / "results/figure_variants.csv")
assert set(core.deposit) == {"amyloid", "granular"}, core.deposit.unique()
core = core.assign(am=core.deposit.eq("amyloid"))


def contingency(d, threshold=0.10):
    """2x2 table: rows buried / exposed, columns amyloid / granular."""
    return np.array(
        [
            [((d.rsa < threshold) & d.am).sum(), ((d.rsa < threshold) & ~d.am).sum()],
            [((d.rsa >= threshold) & d.am).sum(), ((d.rsa >= threshold) & ~d.am).sum()],
        ]
    )


def odds(table):
    """Return the conditional odds ratio, interval and Fisher p."""
    _, p = fisher_exact(table)
    cm = odds_ratio(table, kind="conditional")
    ci = cm.confidence_interval(0.95)
    return cm.statistic, p, ci.low, ci.high, table


rows = [("all variants",) + odds(contingency(core))]
rows.append(("FAS1-4 only",) + odds(contingency(core[core.pos.between(502, 632)])))
by_pos = (
    core.groupby("pos")
    .agg(rsa=("rsa", "first"), am=("am", "max"), mix=("am", "nunique"))
    .reset_index()
)
by_pos = by_pos[by_pos.mix == 1]
rows.append(("by position",) + odds(contingency(by_pos)))

names = [r[0] for r in rows]
ors, ps, los, his = ([r[i] for r in rows] for i in (1, 2, 3, 4))

sweep = []
for t in [0.05, 0.075, 0.10, 0.15, 0.20, 0.25, 0.30]:
    tb = contingency(core, t)
    cm_t = odds_ratio(tb, kind="conditional")
    ratio = cm_t.statistic
    lo, hi = cm_t.confidence_interval(0.95)
    p = fisher_exact(tb)[1]
    sweep.append((t, ratio, lo, hi, p))
sweep = np.array(sweep)

apply_figure_style()
fig = plt.figure(figsize=(180 / MM_PER_IN, 67 / MM_PER_IN))
gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.3, 1.05], wspace=0.51)
axA, axB, axC = [fig.add_subplot(gs[0, i]) for i in range(3)]

rng = np.random.default_rng(0)
for i, (label, mask, colour) in enumerate(
    (("amyloid", core.am, AMYLOID), ("granular", ~core.am, GRANULAR_GREY))
):
    values = core.rsa[mask].values
    axA.plot(
        i + rng.uniform(-0.13, 0.13, len(values)),
        values,
        "o",
        ms=3.4,
        color=colour,
        alpha=0.85,
        mec="white",
        mew=0.35,
    )
    axA.plot(
        [i - 0.26, i + 0.26], [np.median(values)] * 2, color=colour, lw=2, solid_capstyle="butt"
    )
axA.axhline(0.10, color="0.75", lw=0.7, ls=":")
axA.plot([0, 0, 1, 1], [0.93, 0.97, 0.97, 0.93], color="0.3", lw=0.7, clip_on=False)
_p_mw = mannwhitneyu(core.rsa[core.am], core.rsa[~core.am]).pvalue
_exp = int(np.floor(np.log10(_p_mw)))
axA.text(
    0.5, 0.995, f"p = {_p_mw / 10 ** _exp:.1f} $\\times$ 10$^{{{_exp}}}$", ha="center", fontsize=8.1
)
axA.set_xlim(-0.5, 1.5)
axA.set_ylim(-0.03, 1.05)
axA.set_xticks([0, 1])
axA.set_xticklabels(["amyloid", "granular"])
axA.set_ylabel("relative solvent accessibility")
set_frame(axA)

y = np.arange(3)[::-1]
axB.axvline(1, color="0.75", lw=0.8, ls="--")
XMAX = 2600
for y_, o, lo_, hi_ in zip(y, ors, los, his):
    right = min(hi_, XMAX) if np.isfinite(hi_) else XMAX
    axB.hlines(y_, lo_, right, color=AMYLOID, lw=1.3)
    if not np.isfinite(hi_):
        axB.annotate(
            "",
            xy=(XMAX * 1.5, y_),
            xytext=(right, y_),
            arrowprops=dict(arrowstyle="->", color=AMYLOID, lw=1.3),
        )
    if np.isfinite(o):
        axB.plot([o], [y_], "o", ms=5, color=AMYLOID)
    else:
        axB.annotate(
            "",
            xy=(XMAX * 1.5, y_),
            xytext=(XMAX * 0.55, y_),
            arrowprops=dict(arrowstyle="-|>", color=AMYLOID, lw=1.6),
        )
for y_, o, lo_, hi_, p_ in zip(y, ors, los, his, ps):
    o_s = "\u221e" if not np.isfinite(o) else f"{o:.1f}"
    hi_s = "\u221e" if not np.isfinite(hi_) else f"{hi_:.0f}"
    axB.text(
        1.25,
        y_ + 0.30,
        f"OR {o_s} ({lo_:.1f}\u2013{hi_s})   p = {p_:.4f}",
        fontsize=8.1,
        va="bottom",
        ha="left",
        color="0.25",
    )
axB.set_xscale("log")
axB.set_xlim(0.8, 4200)
axB.set_xticks([1, 10, 100, 1000])
axB.set_xticklabels(["1", "10", "100", "1000"])
axB.set_yticks(y)
axB.set_yticklabels(names, fontsize=8.1)
axB.set_ylim(-0.55, 2.95)
axB.set_xlabel("odds ratio for amyloid when buried")
set_frame(axB)

axC.fill_between(sweep[:, 0], sweep[:, 2], sweep[:, 3], color=AMYLOID, alpha=0.14, lw=0)
axC.plot(sweep[:, 0], sweep[:, 1], "-o", color=AMYLOID, ms=3.6, lw=1.4)
axC.axhline(1, color="0.75", lw=0.8, ls="--")
axC.plot(0.10, sweep[2, 1], "o", ms=7, mfc="none", mec="#c0392b", mew=1.3)
axC.set_yscale("log")
axC.set_ylim(0.8, 4200)
axC.set_yticks([1, 10, 100, 1000])
axC.set_yticklabels(["1", "10", "100", "1000"])
axC.set_ylabel("odds ratio")
axC.set_xlabel("burial threshold (RSA)")
set_frame(axC)

for ax, letter in ((axA, "a)"), (axB, "b)"), (axC, "c)")):
    panel_letter(ax, letter, dx=-0.24, size=10)

w, h = save_at_width(fig, "fig4_burial")
print(f"fig4_burial: {w:.1f} x {h:.1f} mm")
for n, o, lo_, hi_, p_ in zip(names, ors, los, his, ps):
    print(f"   {n:14s} OR {o:6.2f} [{lo_:.2f}, {hi_:.2f}]  p = {p_:.4g}")
