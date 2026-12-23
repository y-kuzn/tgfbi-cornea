#!/usr/bin/env python3
"""Test sensitivity to domain and peptide boundaries."""
import csv

import numpy as np
import statsmodels.api as sm
from scipy.stats import chi2, fisher_exact, mannwhitneyu
from scipy.stats.contingency import odds_ratio

BURIED = 0.10
PEPTIDE = (611, 633)
FAS1_4 = (502, 632)
MIN_PER_CELL = 5  # Minimum per deposit class, not per cell.

rows = list(csv.DictReader(open("../results/figure_variants.csv")))
pos = np.array([int(r["pos"]) for r in rows])
rsa = np.array([float(r["rsa"]) for r in rows])
am = np.array([1 if r["deposit"] == "amyloid" else 0 for r in rows])
in_pep = (pos >= PEPTIDE[0]) & (pos <= PEPTIDE[1])
in_f4 = (pos >= FAS1_4[0]) & (pos <= FAS1_4[1])


def assoc(mask, label):
    """Test a subset and report a corrected estimate for zero cells."""
    a, r = am[mask], rsa[mask]
    b = r < BURIED
    tab = [
        [int((a == 1).__and__(b).sum()), int((a == 1).__and__(~b).sum())],
        [int((a == 0).__and__(b).sum()), int((a == 0).__and__(~b).sum())],
    ]
    _, p = fisher_exact(tab)
    orv = odds_ratio(np.array(tab), kind="conditional").statistic
    corrected = ""
    if min(min(tab[0]), min(tab[1])) == 0:
        t = [[c + 0.5 for c in row] for row in tab]
        orv_c = (t[0][0] * t[1][1]) / (t[0][1] * t[1][0])
        se = np.sqrt(sum(1 / c for row in t for c in row))
        lo, hi = np.exp(np.log(orv_c) - 1.96 * se), np.exp(np.log(orv_c) + 1.96 * se)
        corrected = f"{orv_c:.1f} ({lo:.1f}-{hi:.1f})"
    n_a, n_g = int((a == 1).sum()), int((a == 0).sum())
    usable = min(n_a, n_g) >= MIN_PER_CELL
    mw = mannwhitneyu(r[a == 1], r[a == 0])[1] if usable else float("nan")
    return {
        "subset": label,
        "n": int(mask.sum()),
        "n_amyloid": n_a,
        "n_granular": n_g,
        "buried_amyloid": tab[0][0],
        "exposed_amyloid": tab[0][1],
        "buried_granular": tab[1][0],
        "exposed_granular": tab[1][1],
        "odds_ratio": "inf" if np.isinf(orv) else round(float(orv), 2),
        "odds_ratio_haldane_95ci": corrected,
        "p_fisher": float(f"{p:.4g}"),
        "p_mannwhitney": float(f"{mw:.4g}") if usable else "not assessed",
        "interpretable": usable,
    }


out = [
    assoc(np.ones(len(rows), bool), "all variants"),
    assoc(~in_pep, f"drop the {PEPTIDE[0]}-{PEPTIDE[1]} amyloidogenic peptide"),
    assoc(in_f4, "within FAS1-4 only"),
    assoc(~in_f4, "outside FAS1-4 only"),
]


def fit(cols):
    X = sm.add_constant(np.column_stack(cols), has_constant="add")
    return sm.Logit(am, X).fit(disp=0, maxiter=200)


m_f4, m_rsa, m_both = fit([in_f4.astype(float)]), fit([rsa]), fit([rsa, in_f4.astype(float)])
models = [
    ("FAS1-4 indicator only", m_f4),
    ("accessibility only", m_rsa),
    ("accessibility + FAS1-4 indicator", m_both),
]
lr_rsa = 2 * (m_both.llf - m_f4.llf)
lr_f4 = 2 * (m_both.llf - m_rsa.llf)
p_lr_rsa, p_lr_f4 = float(chi2.sf(lr_rsa, 1)), float(chi2.sf(lr_f4, 1))

with open("../results/peptide_and_domain_control.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)
    fh.write("\n")
    w2 = csv.writer(fh)
    w2.writerow(["model", "logL", "pseudo_r2"])
    for label, m in models:
        w2.writerow([label, round(float(m.llf), 3), round(float(m.prsquared), 3)])
    w2.writerow(
        [
            "likelihood ratio, accessibility added to FAS1-4 indicator",
            round(lr_rsa, 2),
            f"{p_lr_rsa:.4g}",
        ]
    )
    w2.writerow(
        [
            "likelihood ratio, FAS1-4 indicator added to accessibility",
            round(lr_f4, 2),
            f"{p_lr_f4:.4g}",
        ]
    )

with open("../results/peptide_and_domain_tests.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["test", "p"])
    for r in out:
        if r["interpretable"] and r["subset"] != "all variants":
            w.writerow([f"burial against deposit class, {r['subset']}", r["p_fisher"]])
    w.writerow(["likelihood ratio, accessibility added to FAS1-4 indicator", f"{p_lr_rsa:.4g}"])
    w.writerow(["likelihood ratio, FAS1-4 indicator added to accessibility", f"{p_lr_f4:.4g}"])

print(f"{'subset':46s} {'n':>3s} {'A/G':>7s} {'OR':>7s} {'Fisher p':>10s} {'MW p':>12s}")
for r in out:
    print(
        f"{r['subset']:46s} {r['n']:3d} {r['n_amyloid']:3d}/{r['n_granular']:<3d}"
        f" {str(r['odds_ratio']):>7s} {r['p_fisher']:10.4g} {str(r['p_mannwhitney']):>12s}"
    )
for r in out:
    if r["odds_ratio_haldane_95ci"]:
        print(
            f"\n{r['subset']}: zero cell;"
            f" Haldane-corrected {r['odds_ratio_haldane_95ci']}"
        )
    if not r["interpretable"]:
        print(
            f"\n{r['subset']}: {r['n_amyloid']} amyloid and {r['n_granular']} granular"
            f" (minimum per class: {MIN_PER_CELL})"
        )

print(f"\n{'model':34s} {'logL':>9s} {'pseudo-R2':>10s}")
for label, m in models:
    print(f"{label:34s} {m.llf:9.3f} {m.prsquared:10.3f}")
print(f"\naccessibility added to FAS1-4 indicator: LR = {lr_rsa:5.2f}, 1 df, p = {p_lr_rsa:.4g}")
print(f"FAS1-4 indicator added to accessibility: LR = {lr_f4:5.2f}, 1 df, p = {p_lr_f4:.4g}")

pep = out[1]
assert pep["p_fisher"] < 0.01, "Check peptide and domain control results"
f4 = out[2]
assert f4["p_mannwhitney"] < 0.01, "Check peptide and domain control results"
assert p_lr_rsa < 0.001, "Check peptide and domain control results"
assert p_lr_f4 < 0.05, "Check peptide and domain control results"
print("wrote results/peptide_and_domain_control.csv")
