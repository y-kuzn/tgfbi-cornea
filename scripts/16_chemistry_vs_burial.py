#!/usr/bin/env python3
"""Compare substitution chemistry with RSA."""
import csv, re
import numpy as np
import statsmodels.api as sm
from scipy.stats import mannwhitneyu, pearsonr

KD = {
    "A": 1.8,
    "R": -4.5,
    "N": -3.5,
    "D": -3.5,
    "C": 2.5,
    "Q": -3.5,
    "E": -3.5,
    "G": -0.4,
    "H": -3.2,
    "I": 4.5,
    "L": 3.8,
    "K": -3.9,
    "M": 1.9,
    "F": 2.8,
    "P": -1.6,
    "S": -0.8,
    "T": -0.7,
    "W": -0.9,
    "Y": -1.3,
    "V": 4.2,
}
CHARGE = {"D": -1, "E": -1, "K": 1, "R": 1, "H": 0.5}

rows = []
for r in csv.DictReader(open("../results/figure_variants.csv")):
    m = re.match(r"([A-Z])(\d+)([A-Z])", r["variant"])
    wt, mu = m.group(1), m.group(3)
    rows.append(
        {
            "variant": r["variant"],
            "pos": int(m.group(2)),
            "deposit": r["deposit"],
            "rsa": float(r["rsa"]),
            "cons": float(r["cons"]) if r["cons"] else np.nan,
            "d_kd": KD[mu] - KD[wt],
            "d_charge": CHARGE.get(mu, 0) - CHARGE.get(wt, 0),
        }
    )

am = [r for r in rows if r["deposit"] == "amyloid"]
gr = [r for r in rows if r["deposit"] == "granular"]
print(f"{len(am)} amyloid, {len(gr)} granular\n")

out = []
for key, label in (
    ("rsa", "relative accessibility"),
    ("d_kd", "change in hydrophobicity"),
    ("d_charge", "change in charge"),
    ("cons", "conservation"),
):
    a = [r[key] for r in am if not np.isnan(r[key])]
    b = [r[key] for r in gr if not np.isnan(r[key])]
    p = mannwhitneyu(a, b, alternative="two-sided")[1]
    out.append(
        {
            "descriptor": label,
            "median_amyloid": round(float(np.median(a)), 3),
            "median_granular": round(float(np.median(b)), 3),
            "p_mannwhitney": round(p, 4),
        }
    )
    print(f"{label:26s} {np.median(a):7.3f} vs {np.median(b):7.3f}   p = {p:.4f}")

X = np.array([[r["rsa"], r["d_kd"]] for r in rows])
y = np.array([r["deposit"] == "amyloid" for r in rows], dtype=float)
rho, p_rho = pearsonr(X[:, 0], X[:, 1])
print(
    f"\ncorrelation between accessibility and hydrophobicity change: "
    f"r = {rho:.2f}, p = {p_rho:.4f}"
)
with open("../results/chemistry_correlation.csv", "w", newline="") as fh:
    _w = csv.writer(fh)
    _w.writerow(["statistic", "r", "p"])
    _w.writerow(
        ["accessibility vs hydrophobicity change, Pearson", round(float(rho), 4), float(p_rho)]
    )

fit = sm.Logit(y, sm.add_constant(X)).fit(disp=0)
names = ["intercept", "accessibility", "hydrophobicity change"]
print("\nlogistic regression, deposit ~ accessibility + hydrophobicity change")
for n, c, se, p in zip(names, fit.params, fit.bse, fit.pvalues):
    print(f"   {n:22s} beta {c:8.3f}  SE {se:7.3f}  p = {p:.4f}")
    out.append(
        {
            "descriptor": f"logit {n}",
            "median_amyloid": round(float(c), 3),
            "median_granular": round(float(se), 3),
            "p_mannwhitney": round(float(p), 4),
        }
    )

single = sm.Logit(y, sm.add_constant(X[:, [0]])).fit(disp=0)
print(
    f"\naccessibility alone: pseudo-R2 {single.prsquared:.3f}; "
    f"with hydrophobicity {fit.prsquared:.3f}"
)

with open("../results/chemistry_vs_burial.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)
print("wrote results/chemistry_vs_burial.csv")
