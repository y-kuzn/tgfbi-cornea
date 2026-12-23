#!/usr/bin/env python3
"""Prepare residue and variant tables for plotting."""
import csv

FAS1_4 = (502, 632)

burial = {int(r["pos"]): r for r in csv.DictReader(open("../results/burial.csv"))}
cons = {
    int(r["pos"]): float(r["conservation"])
    for r in csv.DictReader(open("../results/conservation.csv"))
}
footprint = {
    int(r["pos"])
    for r in csv.DictReader(open("../results/fas14_rsa_by_assembly.csv"))
    if float(r["d_from_FAS13"]) > 0.05
}
seq = {int(r["pos"]): r["aa"] for r in csv.DictReader(open("../results/fas14_rsa_by_assembly.csv"))}

variants = list(csv.DictReader(open("../results/deposit_vs_burial.csv")))
with open("../results/figure_variants.csv", "w", newline="") as fh:
    w = csv.DictWriter(
        fh, fieldnames=["variant", "pos", "deposit", "rsa", "cons"], extrasaction="ignore"
    )
    w.writeheader()
    w.writerows(variants)

rows = []
for p in range(FAS1_4[0], FAS1_4[1] + 1):
    b = burial.get(p)
    if not b:
        continue
    iso, full = b["rsa_2VXP"], b["rsa_5NV6"]
    rows.append(
        {
            "pos": p,
            "aa": seq.get(p, ""),
            "rsa_isolated": iso,
            "rsa_fulllength": full,
            "buried_on_assembly": b["buried_on_assembly"],
            "mafft": cons.get(p),
            "inv": cons.get(p) == 1.0,
            "path": p in footprint,
        }
    )
with open("../results/fas14_rsa_profile.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

am = [float(r["rsa"]) for r in variants if r["deposit"] == "amyloid"]
gr = [float(r["rsa"]) for r in variants if r["deposit"] == "granular"]
inside = [r for r in variants if FAS1_4[0] <= int(r["pos"]) <= FAS1_4[1]]
print(f"figure_variants.csv: {len(variants)} variants, {len(am)} amyloid / {len(gr)} granular")
print(f"   {len(inside)} of them inside FAS1-4 {FAS1_4[0]}-{FAS1_4[1]}")
print(
    f"fas14_rsa_profile.csv: {len(rows)} positions, {sum(r['path'] for r in rows)} in the FAS1-3 footprint"
)
print("wrote results/figure_variants.csv and results/fas14_rsa_profile.csv")
