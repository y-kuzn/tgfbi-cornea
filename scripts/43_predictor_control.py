#!/usr/bin/env python3
"""Compare AlphaMissense scores with RSA."""
import csv

import numpy as np
import statsmodels.api as sm
from scipy.stats import chi2, mannwhitneyu, spearmanr

AM = "../data/alphamissense_Q15582.tsv"

pred = {}
with open(AM, encoding="utf-8") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) == 4 and f[0] == "Q15582":
            pred[f[1]] = (float(f[2]), f[3])
assert len(pred) > 10000, f"expected the full substitution table, got {len(pred)} rows"

rows = list(csv.DictReader(open("../results/figure_variants.csv")))
missing = [r["variant"] for r in rows if r["variant"] not in pred]
assert not missing, f"no AlphaMissense prediction for {missing}"
rsa = np.array([float(r["rsa"]) for r in rows])
am = np.array([1 if r["deposit"] == "amyloid" else 0 for r in rows])
score = np.array([pred[r["variant"]][0] for r in rows])
call = [pred[r["variant"]][1] for r in rows]


def auc(y, x):
    """Compute AUC from Mann–Whitney ranks."""
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x), float)
    ranks[order] = np.arange(1, len(x) + 1)
    uniq = {}
    for v, r in zip(x, ranks):
        uniq.setdefault(v, []).append(r)
    ranks = np.array([np.mean(uniq[v]) for v in x])
    n1, n0 = int(y.sum()), int((1 - y).sum())
    return (ranks[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def fit(cols):
    X = sm.add_constant(np.column_stack(cols), has_constant="add")
    return sm.Logit(am, X).fit(disp=0, maxiter=300)


m_am, m_rsa, m_both = fit([score]), fit([rsa]), fit([rsa, score])
lr_rsa, lr_am = 2 * (m_both.llf - m_am.llf), 2 * (m_both.llf - m_rsa.llf)
p_rsa, p_am = float(chi2.sf(lr_rsa, 1)), float(chi2.sf(lr_am, 1))
mw = mannwhitneyu(score[am == 1], score[am == 0])[1]
rho, p_rho = spearmanr(score, rsa)

classes = sorted(set(call))
cross = {
    c: [
        sum(1 for k, j in zip(call, am) if k == c and j == 1),
        sum(1 for k, j in zip(call, am) if k == c and j == 0),
    ]
    for c in classes
}
benign = [
    (rows[i]["variant"], rows[i]["deposit"], rsa[i], score[i])
    for i in range(len(rows))
    if call[i] == "benign"
]

out = [
    {
        "quantity": "median AlphaMissense score, amyloid",
        "value": round(float(np.median(score[am == 1])), 4),
        "p": "",
    },
    {
        "quantity": "median AlphaMissense score, granular",
        "value": round(float(np.median(score[am == 0])), 4),
        "p": float(f"{mw:.4g}"),
    },
    {
        "quantity": "AUC for deposit class, AlphaMissense",
        "value": round(auc(am, score), 3),
        "p": "",
    },
    {"quantity": "AUC for deposit class, burial", "value": round(auc(am, -rsa), 3), "p": ""},
    {
        "quantity": "AlphaMissense score against RSA, Spearman",
        "value": round(float(rho), 3),
        "p": float(f"{p_rho:.4g}"),
    },
    {
        "quantity": "logL, AlphaMissense only",
        "value": round(float(m_am.llf), 3),
        "p": round(float(m_am.prsquared), 3),
    },
    {
        "quantity": "logL, accessibility only",
        "value": round(float(m_rsa.llf), 3),
        "p": round(float(m_rsa.prsquared), 3),
    },
    {
        "quantity": "logL, accessibility + AlphaMissense",
        "value": round(float(m_both.llf), 3),
        "p": round(float(m_both.prsquared), 3),
    },
    {
        "quantity": "LR, accessibility added to AlphaMissense",
        "value": round(lr_rsa, 2),
        "p": float(f"{p_rsa:.4g}"),
    },
    {
        "quantity": "LR, AlphaMissense added to accessibility",
        "value": round(lr_am, 2),
        "p": float(f"{p_am:.4g}"),
    },
]
for c in classes:
    out.append(
        {
            "quantity": f"variants called {c} (amyloid, granular)",
            "value": f"{cross[c][0]}, {cross[c][1]}",
            "p": "",
        }
    )
with open("../results/predictor_control.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["quantity", "value", "p"])
    w.writeheader()
    w.writerows(out)
with open("../results/predictor_control_tests.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["test", "p"])
    w.writerow(["AlphaMissense score against deposit class", f"{mw:.4g}"])
    w.writerow(["likelihood ratio, accessibility added to AlphaMissense", f"{p_rsa:.4g}"])
    w.writerow(["likelihood ratio, AlphaMissense added to accessibility", f"{p_am:.4g}"])

print(f"{len(pred)} AlphaMissense predictions for TGFBI; all {len(rows)} variants matched\n")
print(
    f"median score  amyloid {np.median(score[am == 1]):.4f}"
    f"  granular {np.median(score[am == 0]):.4f}  Mann-Whitney p = {mw:.4g}"
)
print(f"AUC for deposit class: AlphaMissense {auc(am, score):.3f}, burial {auc(am, -rsa):.3f}")
print(f"AlphaMissense against RSA: Spearman rho = {rho:+.3f}, p = {p_rho:.3g}\n")
print(f"{'model':30s} {'logL':>9s} {'pseudo-R2':>10s}")
for lab, m in [
    ("AlphaMissense only", m_am),
    ("accessibility only", m_rsa),
    ("accessibility + AlphaMissense", m_both),
]:
    print(f"{lab:30s} {m.llf:9.3f} {m.prsquared:10.3f}")
print(f"\naccessibility added to AlphaMissense: LR = {lr_rsa:5.2f}, 1 df, p = {p_rsa:.4g}")
print(f"AlphaMissense added to accessibility: LR = {lr_am:5.2f}, 1 df, p = {p_am:.4g}")
print(f"\n{'AlphaMissense call':20s} {'amyloid':>8s} {'granular':>9s}")
for c in classes:
    print(f"{c:20s} {cross[c][0]:8d} {cross[c][1]:9d}")
print(f"\nestablished disease variants called benign ({len(benign)}):")
for v, dep, r, s in sorted(benign, key=lambda t: t[2]):
    print(f"  {v:7s} {dep:9s} RSA {r:.3f}  score {s:.4f}")

assert len(rows) == 44
assert p_rsa < 0.05 and p_am > 0.05 and mw < 0.05, "Check nested models and ranks"
