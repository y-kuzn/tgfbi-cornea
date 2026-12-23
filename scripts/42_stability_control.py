#!/usr/bin/env python3
"""Evaluate stability predictions alongside RSA."""
import csv

import numpy as np
import statsmodels.api as sm
from scipy.stats import chi2, fisher_exact, mannwhitneyu, spearmanr
from scipy.stats.contingency import odds_ratio

BURIED = 0.10

mcsm = {}
with open("../data/mcsm_stability_5nv6.tsv", encoding="utf-8") as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    for r in rd:
        mcsm[r["WILD_RES"] + r["RES_POS"] + r["MUT_RES"]] = (
            float(r["RSA"]) / 100.0,
            float(r["PRED_DDG"]),
        )

rows = list(csv.DictReader(open("../results/figure_variants.csv")))
missing = [r["variant"] for r in rows if r["variant"] not in mcsm]
assert not missing, f"no mCSM prediction for {missing}"
rsa = np.array([float(r["rsa"]) for r in rows])
am = np.array([1 if r["deposit"] == "amyloid" else 0 for r in rows])
rsa_mcsm = np.array([mcsm[r["variant"]][0] for r in rows])
ddg = np.array([mcsm[r["variant"]][1] for r in rows])


def fit(cols):
    X = sm.add_constant(np.column_stack(cols), has_constant="add")
    return sm.Logit(am, X).fit(disp=0, maxiter=300)


m_ddg, m_rsa, m_both = fit([ddg]), fit([rsa]), fit([rsa, ddg])
lr_rsa, lr_ddg = 2 * (m_both.llf - m_ddg.llf), 2 * (m_both.llf - m_rsa.llf)
p_rsa, p_ddg = float(chi2.sf(lr_rsa, 1)), float(chi2.sf(lr_ddg, 1))
rho_rsa, p_rho_rsa = spearmanr(rsa, rsa_mcsm)
rho_ddg, p_rho_ddg = spearmanr(ddg, rsa)
mw_ddg = mannwhitneyu(ddg[am == 1], ddg[am == 0])[1]

b = rsa_mcsm < BURIED
tab = [
    [int(((am == 1) & b).sum()), int(((am == 1) & ~b).sum())],
    [int(((am == 0) & b).sum()), int(((am == 0) & ~b).sum())],
]
_, p_mcsm = fisher_exact(tab)
or_mcsm = odds_ratio(np.array(tab), kind="conditional").statistic
mw_mcsm = mannwhitneyu(rsa_mcsm[am == 1], rsa_mcsm[am == 0])[1]

out = [
    {
        "quantity": "this study's RSA against mCSM's own RSA, Spearman",
        "value": round(float(rho_rsa), 3),
        "p": float(f"{p_rho_rsa:.4g}"),
    },
    {
        "quantity": "predicted ddG against RSA, Spearman",
        "value": round(float(rho_ddg), 3),
        "p": float(f"{p_rho_ddg:.4g}"),
    },
    {
        "quantity": "median predicted ddG, amyloid",
        "value": round(float(np.median(ddg[am == 1])), 3),
        "p": "",
    },
    {
        "quantity": "median predicted ddG, granular",
        "value": round(float(np.median(ddg[am == 0])), 3),
        "p": float(f"{mw_ddg:.4g}"),
    },
    {
        "quantity": "logL, stability only",
        "value": round(float(m_ddg.llf), 3),
        "p": round(float(m_ddg.prsquared), 3),
    },
    {
        "quantity": "logL, accessibility only",
        "value": round(float(m_rsa.llf), 3),
        "p": round(float(m_rsa.prsquared), 3),
    },
    {
        "quantity": "logL, accessibility + stability",
        "value": round(float(m_both.llf), 3),
        "p": round(float(m_both.prsquared), 3),
    },
    {
        "quantity": "LR, accessibility added to stability",
        "value": round(lr_rsa, 2),
        "p": float(f"{p_rsa:.4g}"),
    },
    {
        "quantity": "LR, stability added to accessibility",
        "value": round(lr_ddg, 2),
        "p": float(f"{p_ddg:.4g}"),
    },
    {
        "quantity": "sensitivity analysis using mCSM RSA, odds ratio",
        "value": round(float(or_mcsm), 2),
        "p": float(f"{p_mcsm:.4g}"),
    },
    {
        "quantity": "sensitivity analysis using mCSM RSA, Mann-Whitney",
        "value": "",
        "p": float(f"{mw_mcsm:.4g}"),
    },
]
with open("../results/stability_control.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["quantity", "value", "p"])
    w.writeheader()
    w.writerows(out)
with open("../results/stability_control_tests.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["test", "p"])
    w.writerow(["predicted stability against deposit class", f"{mw_ddg:.4g}"])
    w.writerow(["likelihood ratio, accessibility added to stability", f"{p_rsa:.4g}"])
    w.writerow(["likelihood ratio, stability added to accessibility", f"{p_ddg:.4g}"])
    w.writerow(["burial against deposit class, mCSM's independently computed RSA", f"{p_mcsm:.4g}"])

print(f"{len(rows)} variants, all matched to an mCSM prediction\n")
print(f"this study's RSA against mCSM's own: Spearman rho = {rho_rsa:+.3f}, p = {p_rho_rsa:.3g}")
print(f"predicted ddG against RSA:           Spearman rho = {rho_ddg:+.3f}, p = {p_rho_ddg:.3g}")
print(
    f"\nmedian predicted ddG  amyloid {np.median(ddg[am == 1]):+.3f}"
    f"  granular {np.median(ddg[am == 0]):+.3f}  Mann-Whitney p = {mw_ddg:.4g}"
)
print(f"\n{'model':26s} {'logL':>9s} {'pseudo-R2':>10s}")
for lab, m in [
    ("stability only", m_ddg),
    ("accessibility only", m_rsa),
    ("accessibility + stability", m_both),
]:
    print(f"{lab:26s} {m.llf:9.3f} {m.prsquared:10.3f}")
print(f"\naccessibility added to stability: LR = {lr_rsa:5.2f}, 1 df, p = {p_rsa:.4g}")
print(f"stability added to accessibility: LR = {lr_ddg:5.2f}, 1 df, p = {p_ddg:.4g}")
print("\nmCSM RSA")
print(
    f"  {tab}  odds ratio {or_mcsm:.2f}, Fisher p = {p_mcsm:.4g},"
    f" Mann-Whitney p = {mw_mcsm:.4g}"
)

assert rho_rsa > 0.9, "Check stability control results"
assert p_rsa < 0.01, "Check stability control results"
assert p_ddg > 0.05, "Check stability control results"
assert p_mcsm < 0.01, "Check stability control results"
print("wrote results/stability_control.csv and results/stability_control_tests.csv")
