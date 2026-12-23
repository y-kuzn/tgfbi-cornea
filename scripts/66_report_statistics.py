#!/usr/bin/env python3
"""Export the four-domain log-omega fit and asymptotic rank tests."""
import csv
from decimal import Decimal
from pathlib import Path

import numpy as np
from scipy.stats import chi2, mannwhitneyu, norm

RESULTS = Path(__file__).resolve().parents[1] / "results"


def read(name):
    with (RESULTS / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with (RESULTS / name).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def omega_fit():
    """Use the coding and fixed inverse-variance weights of script 27."""
    domains = ["FAS1-1", "FAS1-2", "FAS1-3", "FAS1-4"]
    rows = [r for r in read("paralog_omega_ci.csv") if r["domain"] in domains]
    cells = {(r["gene"], r["domain"]) for r in rows}
    if len(rows) != 8 or cells != {(g, d) for g in ("postn", "tgfbi") for d in domains}:
        raise ValueError("Expected one estimate per gene and FAS1 domain")
    y = np.array([float(r["log_omega"]) for r in rows])
    se = np.array([float(r["se_log_omega"]) for r in rows])
    if not np.all(np.isfinite(y) & np.isfinite(se) & (se > 0)):
        raise ValueError("Invalid log-omega estimates or standard errors")
    x = np.array([
        [1, r["gene"] == "tgfbi", *(r["domain"] == d for d in domains[1:])]
        for r in rows
    ], dtype=float)
    xw = x / se[:, None]
    beta = np.linalg.lstsq(xw, y / se, rcond=None)[0]
    # The input variances set the scale. Q tests residual heterogeneity.
    errors = np.sqrt(np.diag(np.linalg.inv(xw.T @ xw)))
    q = np.sum(((y - x @ beta) / se) ** 2)
    df = len(y) - len(beta)
    names = ["intercept", "TGFBI_vs_POSTN"] + [f"{d}_vs_FAS1-1" for d in domains[1:]]
    out = []
    for term, b, err in zip(names, beta, errors, strict=True):
        z = b / err
        # Retain tail probabilities below the floating-point range.
        log_p = np.log(2) + norm.logsf(abs(z))
        p = Decimal(str(log_p)).exp()
        margin = norm.ppf(0.975) * err
        out.append(dict(
            term=term, beta=b, se=err, ci95_low=b - margin, ci95_high=b + margin,
            wald_z=z, p_wald=f"{p:.13E}", neg_log10_p_wald=-log_p / np.log(10),
            n_estimates=len(y),
            Q=q, df_Q=df, p_Q=chi2.sf(q, df),
        ))
    return out


def rank_test(name, rows, key, group, first, second):
    x = [float(r[key]) for r in rows if group(r)]
    y = [float(r[key]) for r in rows if not group(r)]
    u, p = mannwhitneyu(x, y, alternative="two-sided", method="asymptotic",
                        use_continuity=True)
    return dict(measure=name, group_1=first, group_2=second, n_1=len(x), n_2=len(y),
                U_1=u, p_two_sided=p)


if __name__ == "__main__":
    fit = omega_fit()
    tests = [
        rank_test("RSA", read("figure_variants.csv"), "rsa",
                  lambda r: r["deposit"] == "amyloid", "amyloid", "granular"),
        rank_test("frustration_index", read("frustraevo_motif_column.csv"), "frst",
                  lambda r: r["aa"] == "G", "glycine", "non-glycine"),
    ]
    write("S3_Data.csv", fit)
    write("mann_whitney.csv", tests)
    print(f"Q={fit[0]['Q']:.4f}  df={fit[0]['df_Q']}  p={fit[0]['p_Q']:.6g}")
    for t in tests:
        print(f"{t['measure']:20}  U={t['U_1']:g}  p={t['p_two_sided']:.6g}")
