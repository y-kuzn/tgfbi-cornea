#!/usr/bin/env python3
"""Compare constraint profiles across four proteins."""
import json, os, itertools
import numpy as np, pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.join(HERE, "..")
SRC = {
    "TGFBI": [(f"hpc_outputs_matched/fitmg94/tgfbi_FAS1-{i}.MG94.json") for i in range(1, 5)],
    "POSTN": [(f"hpc_outputs_matched/fitmg94/postn_FAS1-{i}.MG94.json") for i in range(1, 5)],
    "Fas1": [(f"hpc_outputs_insect/fas1/out/fas1dros_FAS1-{i}.MG94.json") for i in range(1, 5)],
    "Mfas": [(f"hpc_outputs_insect/mfas/out/mfasdros_FAS1-{i}.MG94.json") for i in range(1, 5)],
}
META = {
    "TGFBI": ("Chordata", "secreted"),
    "POSTN": ("Chordata", "secreted"),
    "Fas1": ("Arthropoda", "membrane"),
    "Mfas": ("Arthropoda", "membrane"),
}
KEY = "non-synonymous/synonymous rate ratio"


def read_fit(rel):
    with open(os.path.join(B, rel), encoding="utf-8") as fh:
        j = json.loads(fh.read(), strict=False)
    f = j["fits"]["Standard MG94"]
    om = f["Rate Distributions"][KEY]
    ci = f["Confidence Intervals"][KEY]
    return float(om), float(ci["LB"]), float(ci["UB"])


OM = {g: [read_fit(p) for p in ps] for g, ps in SRC.items()}
Z = 1.959964
logom = {g: np.log([a for a, _, _ in v]) for g, v in OM.items()}
se = {g: np.array([(np.log(h) - np.log(l)) / (2 * Z) for _, l, h in v]) for g, v in OM.items()}
w = {g: 1.0 / se[g] ** 2 for g in OM}

rows = []
for g, v in OM.items():
    o = np.array([a for a, _, _ in v])
    y = logom[g]
    s = se[g]
    idx = np.arange(1, len(o) + 1)
    rho, prho = stats.spearmanr(idx, o)
    X = np.vstack([np.ones_like(idx), idx]).T
    W = np.diag(w[g])
    beta = np.linalg.solve(X.T @ W @ X, X.T @ W @ y)
    cov = np.linalg.inv(X.T @ W @ X)
    d = y[-1] - y[0]
    sd = float(np.hypot(s[-1], s[0]))
    cl, loc = META[g]
    rows.append(
        dict(
            protein=g,
            clade=cl,
            localisation=loc,
            n_domains=len(o),
            omega_first=round(o[0], 4),
            omega_last=round(o[-1], 4),
            omega_min=round(o.min(), 4),
            omega_max=round(o.max(), 4),
            log_range=round(float(y.max() - y.min()), 3),
            spearman=round(float(rho), 3),
            spearman_p=round(float(prho), 3),
            slope_per_domain=round(float(beta[1]), 4),
            slope_z=round(float(beta[1] / np.sqrt(cov[1, 1])), 2),
            endpoint_log_ratio=round(float(d), 3),
            endpoint_se=round(sd, 3),
            endpoint_z=round(float(d / sd), 2),
            endpoint_p=float(2 * stats.norm.sf(abs(d / sd))),
        )
    )
prof = pd.DataFrame(rows)

TANDEM = ["TGFBI", "POSTN", "Fas1", "Mfas"]


def shape_Q(gs, m=4, iters=500):
    k = len(gs)
    a = np.zeros(k)
    b = np.zeros(m)
    for _ in range(iters):
        for j in range(m):
            b[j] = sum(w[g][j] * (logom[g][j] - a[i]) for i, g in enumerate(gs)) / sum(
                w[g][j] for g in gs
            )
        for i, g in enumerate(gs):
            a[i] = sum(w[g][j] * (logom[g][j] - b[j]) for j in range(m)) / sum(w[g][:m])
        a -= a.mean()
    Q = sum(w[g][j] * (logom[g][j] - a[i] - b[j]) ** 2 for i, g in enumerate(gs) for j in range(m))
    df = (k - 1) * (m - 1)
    return float(Q), df, float(stats.chi2.sf(Q, df))


tests = []
for pair in itertools.combinations(TANDEM, 2):
    Q, df, p = shape_Q(list(pair))
    tests.append(
        dict(
            comparison=" vs ".join(pair),
            same_clade=META[pair[0]][0] == META[pair[1]][0],
            same_localisation=META[pair[0]][1] == META[pair[1]][1],
            Q=round(Q, 2),
            df=df,
            p=p,
        )
    )
Q, df, p = shape_Q(TANDEM)
tests.append(
    dict(
        comparison="all four tandem",
        same_clade=False,
        same_localisation=False,
        Q=round(Q, 2),
        df=df,
        p=p,
    )
)
sh = pd.DataFrame(tests)

ch = [r["endpoint_log_ratio"] for r in rows if r["protein"] in ("TGFBI", "POSTN")]
ar = [r["endpoint_log_ratio"] for r in rows if r["protein"] in ("Fas1", "Mfas")]
t, pw = stats.ttest_ind(ch, ar, equal_var=False)

out = os.path.join(B, "results")
prof.to_csv(os.path.join(out, "tandem_profiles.csv"), index=False)
sh.to_csv(os.path.join(out, "four_protein_shape_tests.csv"), index=False)
print(prof.to_string(index=False))
print()
print(sh.to_string(index=False))
print(f"\ngene-level Welch t on the endpoint contrast: t = {t:.2f}, p = {pw:.3f}")
print("Three distinct 2 + 2 splits give a minimum permutation p of 1/3.")

_se = {r["protein"]: r["endpoint_se"] for r in rows}
_m = {r["protein"]: r["endpoint_log_ratio"] for r in rows}
_wc = [1 / _se[g] ** 2 for g in ("TGFBI", "POSTN")]
_wa = [1 / _se[g] ** 2 for g in ("Fas1", "Mfas")]
_mc = sum(w * _m[g] for w, g in zip(_wc, ("TGFBI", "POSTN"))) / sum(_wc)
_ma = sum(w * _m[g] for w, g in zip(_wa, ("Fas1", "Mfas"))) / sum(_wa)
_z = (_mc - _ma) / (1 / sum(_wc) + 1 / sum(_wa)) ** 0.5
print(f"Codon-level contrast (exploratory): z = {_z:.1f}")

EMI_SRC = {
    "TGFBI": "hpc_outputs_matched/fitmg94/tgfbi_EMI-CROPT.MG94.json",
    "periostin": "hpc_outputs_matched/fitmg94/postn_EMI-CROPT.MG94.json",
}
LABEL = {"TGFBI": "TGFBI", "POSTN": "periostin", "Fas1": "Fas1", "Mfas": "Mfas"}
ci_rows = []
for gene, label in LABEL.items():
    if label in EMI_SRC:
        o, lo, hi = read_fit(EMI_SRC[label])
        ci_rows.append(
            dict(
                gene=label,
                clade=META[gene][0],
                localisation=META[gene][1],
                domain="EMI",
                omega=o,
                ci_lo=lo,
                ci_hi=hi,
            )
        )
    for i, (o, lo, hi) in enumerate(OM[gene], 1):
        ci_rows.append(
            dict(
                gene=label,
                clade=META[gene][0],
                localisation=META[gene][1],
                domain="FAS1-%d" % i,
                omega=o,
                ci_lo=lo,
                ci_hi=hi,
            )
        )
pd.DataFrame(ci_rows).to_csv(os.path.join(out, "tandem_omega_ci.csv"), index=False)
print()
print("wrote results/tandem_omega_ci.csv: %d rows" % len(ci_rows))
