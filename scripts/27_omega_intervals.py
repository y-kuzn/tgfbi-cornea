#!/usr/bin/env python3
"""Estimate omega intervals and compare paralogues."""
import csv, glob, json, os
import numpy as np
from scipy.stats import chi2, norm

os.chdir(os.path.dirname(os.path.abspath(__file__)))
Z = norm.ppf(0.975)
ORDER = ["EMI-CROPT", "FAS1-1", "FAS1-2", "FAS1-3", "FAS1-4"]
KEY = "non-synonymous/synonymous rate ratio"

rows = []
for path in sorted(glob.glob("../hpc_outputs_matched/fitmg94/*.MG94.json")):
    j = json.loads(open(path, encoding="utf-8").read(), strict=False)
    fit = j["fits"]["Standard MG94"]
    ci = fit["Confidence Intervals"][KEY]
    name = os.path.basename(path).replace(".MG94.json", "")
    gene, domain = name.split("_", 1)
    rows.append(
        {
            "partition": name,
            "gene": gene,
            "domain": domain,
            "omega": float(fit["Rate Distributions"][KEY]),
            "ci_lo": float(ci["LB"]),
            "ci_hi": float(ci["UB"]),
            "logL": float(fit["Log Likelihood"]),
            "n_sites": int(j["input"]["number of sites"]),
            "n_seq": int(j["input"]["number of sequences"]),
        }
    )
rows.sort(key=lambda r: (r["gene"], ORDER.index(r["domain"])))
for r in rows:
    r["log_omega"] = np.log(r["omega"])
    r["se_log_omega"] = (np.log(r["ci_hi"]) - np.log(r["ci_lo"])) / (2 * Z)

print(f"{'gene':6s} {'domain':10s} {'omega':>8s}  95% profile CI      sites")
for r in rows:
    print(
        f"{r['gene']:6s} {r['domain']:10s} {r['omega']:8.4f}  "
        f"{r['ci_lo']:.4f}-{r['ci_hi']:.4f}   {r['n_sites']:5d}"
    )


def shape_test(subset, label):
    """Test whether the ratio of omega between genes is constant across domains."""
    doms = [d for d in ORDER if any(r["domain"] == d for r in subset)]
    y = np.array([r["log_omega"] for r in subset])
    w = np.array([1 / r["se_log_omega"] ** 2 for r in subset])
    cols = [np.ones(len(subset)), np.array([float(r["gene"] == "tgfbi") for r in subset])]
    for dm in doms[1:]:
        cols.append(np.array([float(r["domain"] == dm) for r in subset]))
    X = np.column_stack(cols)
    W = np.diag(w)
    beta = np.linalg.solve(X.T @ W @ X, X.T @ W @ y)
    resid = y - X @ beta
    Q = float(resid @ W @ resid)
    df = len(y) - X.shape[1]
    print(f"\n{label}: Q = {Q:.2f} on {df} df, p = {chi2.sf(Q, df):.2e}")
    for dm in doms:
        t = next(r for r in subset if r["gene"] == "tgfbi" and r["domain"] == dm)
        p_ = next(r for r in subset if r["gene"] == "postn" and r["domain"] == dm)
        print(f"   {dm:10s} omega ratio TGFBI/POSTN = {t['omega'] / p_['omega']:.2f}")
    return Q, df, chi2.sf(Q, df)


shape_test([r for r in rows if r["domain"] != "EMI-CROPT"], "four FAS1 domains")
shape_test(rows, "all five partitions")


def slope_contrast(subset):
    """Compare slopes across domains."""
    y = np.array([r["log_omega"] for r in subset])
    w = np.array([1 / r["se_log_omega"] ** 2 for r in subset])
    g = np.array([float(r["gene"] == "tgfbi") for r in subset])
    d = np.array([float(ORDER.index(r["domain"])) for r in subset])
    X = np.column_stack([1 - g, g, (1 - g) * d, g * d])
    W = np.diag(w)
    XtWX = X.T @ W @ X
    beta = np.linalg.solve(XtWX, X.T @ W @ y)
    cov = np.linalg.inv(XtWX)
    resid = y - X @ beta
    Q = float(resid @ W @ resid)
    df = len(y) - X.shape[1]
    c = np.array([0.0, 0.0, -1.0, 1.0])  # TGFBI slope minus POSTN slope.
    diff = float(c @ beta)
    se = float(np.sqrt(c @ cov @ c))
    z_nom = diff / se
    z_cor = diff / (se * np.sqrt(Q / df))
    print("Exploratory slope contrast")
    print(f"   slopes per domain index: postn {beta[2]:.4f}, tgfbi {beta[3]:.4f}")
    print(f"   residual heterogeneity Q = {Q:.1f} on {df} df, p = {chi2.sf(Q, df):.2g}")
    print(f"   nominal contrast z = {z_nom:.2f}, p = {2 * norm.sf(abs(z_nom)):.2g}")
    print(f"   corrected for the misfit  z = {z_cor:.2f}, p = {2 * norm.sf(abs(z_cor)):.2f}")


slope_contrast([r for r in rows if r["domain"] != "EMI-CROPT"])

with open("../results/paralog_omega_ci.csv", "w", newline="") as fh:
    cols = [
        "partition",
        "gene",
        "domain",
        "omega",
        "ci_lo",
        "ci_hi",
        "log_omega",
        "se_log_omega",
        "logL",
        "n_sites",
        "n_seq",
    ]
    w_ = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
    w_.writeheader()
    w_.writerows(rows)
print("wrote results/paralog_omega_ci.csv")
