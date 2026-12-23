#!/usr/bin/env python3
"""Compare conservation and RSA in nested models."""
import csv

import numpy as np
import statsmodels.api as sm
from scipy.stats import chi2, mannwhitneyu, spearmanr

VARIANTS = "../results/figure_variants.csv"

rows = list(csv.DictReader(open(VARIANTS)))
rsa = np.array([float(r["rsa"]) for r in rows])
cons = np.array([float(r["cons"]) for r in rows])
y = np.array([1 if r["deposit"] == "amyloid" else 0 for r in rows])
assert set(r["deposit"] for r in rows) == {
    "amyloid",
    "granular",
}, "the primary set must contain only unambiguous deposit classes"


def fit(cols):
    X = sm.add_constant(np.column_stack(cols), has_constant="add")
    return sm.Logit(y, X).fit(disp=0, maxiter=200)


m_cons, m_rsa, m_both = fit([cons]), fit([rsa]), fit([rsa, cons])


def lrt(small, big):
    lr = 2 * (big.llf - small.llf)
    return lr, float(chi2.sf(lr, 1))


lr_rsa, p_rsa = lrt(m_cons, m_both)  # Add RSA to the conservation model.
lr_cons, p_cons = lrt(m_rsa, m_both)  # Add conservation to the RSA model.

out = []
for label, arr in [("accessibility", rsa), ("conservation", cons)]:
    a, g = arr[y == 1], arr[y == 0]
    out.append(
        {
            "quantity": label,
            "median_amyloid": round(float(np.median(a)), 4),
            "median_granular": round(float(np.median(g)), 4),
            "p_mannwhitney": float(f"{mannwhitneyu(a, g)[1]:.3g}"),
        }
    )
rho, p_rho = spearmanr(rsa, cons)
out.append(
    {
        "quantity": "accessibility vs conservation, Spearman",
        "median_amyloid": round(float(rho), 3),
        "median_granular": "",
        "p_mannwhitney": float(f"{p_rho:.3g}"),
    }
)
for label, m in [
    ("conservation only", m_cons),
    ("accessibility only", m_rsa),
    ("accessibility + conservation", m_both),
]:
    out.append(
        {
            "quantity": f"logL, {label}",
            "median_amyloid": round(float(m.llf), 3),
            "median_granular": round(float(m.prsquared), 3),
            "p_mannwhitney": "",
        }
    )
out.append(
    {
        "quantity": "LR, accessibility added to conservation",
        "median_amyloid": round(lr_rsa, 2),
        "median_granular": 1,
        "p_mannwhitney": float(f"{p_rsa:.3g}"),
    }
)
out.append(
    {
        "quantity": "LR, conservation added to accessibility",
        "median_amyloid": round(lr_cons, 2),
        "median_granular": 1,
        "p_mannwhitney": float(f"{p_cons:.3g}"),
    }
)

with open("../results/burial_vs_conservation.csv", "w", newline="") as fh:
    w = csv.DictWriter(
        fh, fieldnames=["quantity", "median_amyloid", "median_granular", "p_mannwhitney"]
    )
    w.writeheader()
    w.writerows(out)

print(f"{len(rows)} variants, {int(y.sum())} amyloid and {int((1 - y).sum())} granular\n")
print(f"{'':16s} {'amyloid':>9s} {'granular':>9s} {'Mann-Whitney p':>15s}")
for label, arr in [("accessibility", rsa), ("conservation", cons)]:
    a, g = arr[y == 1], arr[y == 0]
    print(f"{label:16s} {np.median(a):9.4f} {np.median(g):9.4f}" f" {mannwhitneyu(a, g)[1]:15.3g}")
print(
    f"\nRSA vs conservation: "
    f"Spearman rho = {rho:.3f}, p = {p_rho:.3g}"
)

print(f"\n{'model':30s} {'logL':>9s} {'pseudo-R2':>10s}")
for label, m in [
    ("conservation only", m_cons),
    ("accessibility only", m_rsa),
    ("accessibility + conservation", m_both),
]:
    print(f"{label:30s} {m.llf:9.3f} {m.prsquared:10.3f}")

print(f"\naccessibility added to conservation: LR = {lr_rsa:6.2f}, 1 df, p = {p_rsa:.3g}")
print(f"conservation added to accessibility: LR = {lr_cons:6.2f}, 1 df, p = {p_cons:.3g}")

assert p_rsa < 0.01, "Check burial vs conservation results"
assert p_cons > 0.05, "Check burial vs conservation results"
print("wrote results/burial_vs_conservation.csv")
