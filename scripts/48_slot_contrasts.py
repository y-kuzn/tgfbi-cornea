#!/usr/bin/env python3
"""Compare domain pairs within constraint profiles."""
import pandas as pd
from statsmodels.stats.multitest import multipletests

SRC = "../results/descent_vs_position.csv"
OMEGA = "../results/paralog_omega_ci.csv"

d = pd.read_csv(SRC)
out = []
for gene, sub in d.groupby("gene", sort=False):
    rej, padj, _, _ = multipletests(sub.p.values, method="holm")
    s = sub.copy()
    s["p_holm"] = padj
    s["significant_holm"] = rej
    out.append(s)
adj = pd.concat(out)
adj.to_csv("../results/slot_contrasts.csv", index=False)

print("all six within-protein domain contrasts, Holm-corrected inside each protein\n")
print(
    f"{'gene':6s} {'pair':6s} {'relation':10s} {'%id':>6s} {'omega_i':>8s} "
    f"{'omega_j':>8s} {'z':>7s} {'p':>10s} {'p_Holm':>10s}"
)
for _, r in adj.iterrows():
    print(
        f"{r.gene:6s} {r.pair:6s} {r.relation:10s} {r.pct_identity:6.1f} "
        f"{r.omega_i:8.4f} {r.omega_j:8.4f} {r.z:7.2f} {r.p:10.2g} {r.p_holm:10.2g}"
    )

print("\nlargest contrast in each protein")
for gene, sub in adj.groupby("gene", sort=False):
    top = sub.loc[sub.z.abs().idxmax()]
    print(
        f"   {gene:6s} {top.pair} ({top.relation}), z = {top.z:.2f}, " f"Holm p = {top.p_holm:.2g}"
    )

om = pd.read_csv(OMEGA)
print("\namplitude of the gradient, least to most constrained FAS1 domain")
for gene, sub in om[om.domain.str.startswith("FAS1")].groupby("gene", sort=False):
    lo, hi = sub.omega.min(), sub.omega.max()
    print(f"   {gene:6s} {lo:.4f} to {hi:.4f}, ratio {hi / lo:.2f}")

sig = adj.groupby("gene").significant_holm.sum()
print(f"\nsignificant after Holm: tgfbi {int(sig['tgfbi'])}/6, postn {int(sig['postn'])}/6")
print("wrote results/slot_contrasts.csv")
