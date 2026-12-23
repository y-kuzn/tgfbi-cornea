#!/usr/bin/env python3
"""Summarise FEL results for matched species."""
import csv
import json
import os
import re

from scipy.stats import fisher_exact, mannwhitneyu

FELDIR = "../hpc_outputs_matched/fel"
TREES = {
    "tgfbi": "../hpc_outputs_matched/tgfbi_m_tree.treefile",
    "postn": "../hpc_outputs_matched/postn_m_tree.treefile",
}
PARTS = ["EMI-CROPT", "FAS1-1", "FAS1-2", "FAS1-3", "FAS1-4"]
GENES = ["tgfbi", "postn"]


def read_fel(path):
    """Allow unescaped control characters in HyPhy output."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        j = json.loads(fh.read(), strict=False)
    cols = [h[0] for h in j["MLE"]["headers"]]
    ia, ib, ip = cols.index("alpha"), cols.index("beta"), cols.index("p-value")
    return [(r[ia], r[ib], r[ip]) for r in j["MLE"]["content"]["0"]]


rows = []
for gene in GENES:
    for part in PARTS:
        path = f"{FELDIR}/fel_{gene}_{part}.json"
        if not os.path.exists(path):
            raise SystemExit(f"missing {path}; see scripts/run_postn_fel.sh")
        for i, (a, b, p) in enumerate(read_fel(path), 1):
            rows.append(
                {
                    "gene": gene,
                    "domain": part,
                    "site": i,
                    "alpha": a,
                    "beta": b,
                    "p": p,
                    "purifying": int(p < 0.05 and b < a),
                    "diversifying": int(p < 0.05 and b > a),
                }
            )

with open("../results/fel_matched_sites.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

frac = []
for part in PARTS:
    t = [r for r in rows if r["gene"] == "tgfbi" and r["domain"] == part]
    q = [r for r in rows if r["gene"] == "postn" and r["domain"] == part]
    ts, qs = sum(r["purifying"] for r in t), sum(r["purifying"] for r in q)
    orr, p = fisher_exact([[ts, len(t) - ts], [qs, len(q) - qs]])
    u_p = mannwhitneyu([r["beta"] - r["alpha"] for r in t], [r["beta"] - r["alpha"] for r in q])[1]
    frac.append(
        {
            "domain": part,
            "tgfbi_sig": ts,
            "tgfbi_n": len(t),
            "postn_sig": qs,
            "postn_n": len(q),
            "odds_ratio": round(orr, 3),
            "p": float(f"{p:.3g}"),
            "p_mannwhitney_beta_minus_alpha": float(f"{u_p:.3g}"),
        }
    )

with open("../results/fel_constrained_fraction.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(frac[0]))
    w.writeheader()
    w.writerows(frac)

print(
    "fraction of sites under significant purifying selection " "(FEL p < 0.05 and beta < alpha)\n"
)
print(
    f"{'domain':11s} {'TGFBI':>16s} {'periostin':>16s} {'OR':>6s} {'Fisher p':>10s}"
    f" {'MW on b-a':>10s}"
)
for r in frac:
    print(
        f"{r['domain']:11s} {r['tgfbi_sig']:4d}/{r['tgfbi_n']:<4d}"
        f" = {r['tgfbi_sig'] / r['tgfbi_n']:5.1%}"
        f" {r['postn_sig']:4d}/{r['postn_n']:<4d} = {r['postn_sig'] / r['postn_n']:5.1%}"
        f" {r['odds_ratio']:6.2f} {r['p']:10.3g}"
        f" {r['p_mannwhitney_beta_minus_alpha']:10.3g}"
    )

pat = re.compile(r":([\d.eE-]+)")
print()
for gene, path in TREES.items():
    total = sum(float(x) for x in pat.findall(open(path).read()))
    print(f"{gene} matched tree total branch length {total:.3f}")

bulk = [r["p_mannwhitney_beta_minus_alpha"] for r in frac if r["domain"] in ("FAS1-3", "FAS1-4")]
assert min(bulk) > 0.05, "Check fel matched results"
print("wrote results/fel_matched_sites.csv and results/fel_constrained_fraction.csv")
