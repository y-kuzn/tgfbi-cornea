#!/usr/bin/env python3
"""Evaluate solubility scores alongside RSA."""
import csv

import numpy as np
import statsmodels.api as sm
from scipy.stats import chi2, mannwhitneyu, spearmanr

CAMSOL = "../data/camsol_intrinsic_tgfbi.tsv"
WINDOW = 3

prof = {}
with open(CAMSOL, encoding="utf-8") as fh:
    next(fh)
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) >= 3:
            prof[f[0]] = (float(f[1]), np.array([float(x) for x in f[2].split(";") if x.strip()]))
assert "TGFBI_WT" in prof, "the CamSol file must contain the wild-type sequence"
wt_score, wt_prof = prof["TGFBI_WT"]
assert len({len(p) for _, p in prof.values()}) == 1, "profiles differ in length"

rows = list(csv.DictReader(open("../results/figure_variants.csv")))
rsa, am, measures = (
    [],
    [],
    {"whole protein": [], "substituted position": [], "seven-residue window": []},
)
for r in rows:
    key = [k for k in prof if k.startswith(r["variant"] + "_")]
    assert len(key) == 1, f"{r['variant']} is not matched exactly once in the CamSol file"
    s, p = prof[key[0]]
    i = int(r["pos"]) - 1
    lo, hi = max(0, i - WINDOW), i + WINDOW + 1
    rsa.append(float(r["rsa"]))
    am.append(1 if r["deposit"] == "amyloid" else 0)
    measures["whole protein"].append(s - wt_score)
    measures["substituted position"].append(p[i] - wt_prof[i])
    measures["seven-residue window"].append(float(p[lo:hi].mean() - wt_prof[lo:hi].mean()))
rsa, am = np.array(rsa), np.array(am)
measures = {k: np.array(v) for k, v in measures.items()}


def fit(cols):
    X = sm.add_constant(np.column_stack(cols), has_constant="add")
    return sm.Logit(am, X).fit(disp=0, maxiter=300)


m_rsa = fit([rsa])
out, tests = [], []
print(
    f"wild-type whole-protein CamSol score {wt_score:.4f}; "
    f"{len(rows)} variants, {int(am.sum())} amyloid\n"
)
print(
    f"{'CamSol measure':22s} {'med amyloid':>11s} {'med granular':>12s} {'MW p':>9s}"
    f" {'rho vs RSA':>10s}"
)
for name, x in measures.items():
    rho, p_rho = spearmanr(x, rsa)
    mw = mannwhitneyu(x[am == 1], x[am == 0])[1]
    print(
        f"{name:22s} {np.median(x[am == 1]):11.3f} {np.median(x[am == 0]):12.3f}"
        f" {mw:9.4g} {rho:10.3f}"
    )
    m_s, m_b = fit([x]), fit([rsa, x])
    lr_r, lr_s = 2 * (m_b.llf - m_s.llf), 2 * (m_b.llf - m_rsa.llf)
    p_r, p_s = float(chi2.sf(lr_r, 1)), float(chi2.sf(lr_s, 1))
    out.append(
        {
            "camsol_measure": name,
            "median_amyloid": round(float(np.median(x[am == 1])), 4),
            "median_granular": round(float(np.median(x[am == 0])), 4),
            "p_mannwhitney": float(f"{mw:.4g}"),
            "spearman_rho_vs_rsa": round(float(rho), 3),
            "p_spearman": float(f"{p_rho:.4g}"),
            "logL_solubility": round(float(m_s.llf), 3),
            "logL_accessibility": round(float(m_rsa.llf), 3),
            "logL_both": round(float(m_b.llf), 3),
            "pseudo_r2_solubility": round(float(m_s.prsquared), 3),
            "pseudo_r2_accessibility": round(float(m_rsa.prsquared), 3),
            "pseudo_r2_both": round(float(m_b.prsquared), 3),
            "lr_accessibility_over_solubility": round(lr_r, 2),
            "p_lr_accessibility": float(f"{p_r:.4g}"),
            "lr_solubility_over_accessibility": round(lr_s, 2),
            "p_lr_solubility": float(f"{p_s:.4g}"),
        }
    )
    tests += [
        (f"predicted solubility against deposit class, {name}", mw),
        (f"likelihood ratio, accessibility added to solubility ({name})", p_r),
        (f"likelihood ratio, solubility added to accessibility ({name})", p_s),
    ]

with open("../results/solubility_control.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)
with open("../results/solubility_control_tests.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["test", "p"])
    for t, p in tests:
        w.writerow([t, f"{p:.4g}"])

print(
    f"\n{'CamSol measure':22s} {'solubility':>10s} {'accessibility':>13s} {'both':>8s}"
    "   accessibility over   solubility over"
)
for r in out:
    print(
        f"{r['camsol_measure']:22s} {r['pseudo_r2_solubility']:10.3f}"
        f" {r['pseudo_r2_accessibility']:13.3f} {r['pseudo_r2_both']:8.3f}"
        f"   LR {r['lr_accessibility_over_solubility']:5.2f} p {r['p_lr_accessibility']:<8.4g}"
        f" LR {r['lr_solubility_over_accessibility']:4.2f} p {r['p_lr_solubility']:.4g}"
    )

assert all(
    r["median_amyloid"] > 0 > r["median_granular"] for r in out
), "Check solubility control results"
assert all(r["p_lr_accessibility"] < 0.01 for r in out), "Check solubility control results"
assert all(r["p_lr_solubility"] > 0.05 for r in out), "Check solubility control results"
print("wrote results/solubility_control.csv and results/solubility_control_tests.csv")
