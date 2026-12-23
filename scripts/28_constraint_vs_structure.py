#!/usr/bin/env python3
"""Relate FAS1-4 constraint to structural context."""
import csv, os
import numpy as np
from Bio import SeqIO
from scipy.stats import kruskal, mannwhitneyu

os.chdir(os.path.dirname(os.path.abspath(__file__)))
FAS1_4 = (502, 632)
CORE_RSA = 0.10  # Burial in isolated FAS1-4.
DELTA = 0.05  # RSA loss on assembly.

recs = {r.id: str(r.seq) for r in SeqIO.parse("../data/tgfbi_codon.fasta", "fasta")}
human = recs[next(k for k in recs if k.lower().startswith("homo"))]
cod2pos, aa = {}, 0
for ci in range(len(human) // 3):
    if human[ci * 3 : ci * 3 + 3] != "---":
        aa += 1
        cod2pos[ci + 1] = aa
assert max(cod2pos.values()) == 683, "the human row does not translate to 683 residues"

rates = {}
for r in csv.DictReader(open("../hpc_outputs/fel_alpha_profile.csv")):
    p = cod2pos.get(int(r["codon"]))
    if p is not None:
        rates[p] = (float(r["alpha"]), float(r["beta"]))

rows = []
for r in csv.DictReader(open("../results/fas14_rsa_by_assembly.csv")):
    p = int(r["pos"])
    if not (FAS1_4[0] <= p <= FAS1_4[1]) or p not in rates:
        continue
    alone = float(r["rsa_FAS14_alone"])
    d13 = float(r["d_from_FAS13"])
    cls = "core" if alone < CORE_RSA else ("interface" if d13 > DELTA else "surface")
    a, b = rates[p]
    rows.append(
        {
            "pos": p,
            "aa": r["aa"],
            "cls": cls,
            "rsa_alone": alone,
            "d_from_FAS13": d13,
            "alpha": a,
            "beta": b,
        }
    )

by = {c: [r for r in rows if r["cls"] == c] for c in ("core", "interface", "surface")}
print(f"{len(rows)} modelled FAS1-4 residues with a FEL rate")
print(f"{'class':10s} {'n':>3s} {'median beta':>12s} {'median alpha':>13s} {'mean beta':>10s}")
for c, v in by.items():
    bb = [r["beta"] for r in v]
    aa_ = [r["alpha"] for r in v]
    print(f"{c:10s} {len(v):3d} {np.median(bb):12.4f} {np.median(aa_):13.4f} {np.mean(bb):10.4f}")

H, pk = kruskal(*[[r["beta"] for r in by[c]] for c in by])
print(f"\nKruskal-Wallis on beta across the three classes: H = {H:.2f}, p = {pk:.4f}")
pairs = [("core", "surface"), ("interface", "surface"), ("core", "interface")]
res = {}
for x, y in pairs:
    u, pu = mannwhitneyu([r["beta"] for r in by[x]], [r["beta"] for r in by[y]])
    res[(x, y)] = pu
    print(f"   {x:9s} vs {y:9s} beta  Mann-Whitney p = {pu:.4f}")
print("Mann-Whitney tests compare nonsynonymous rates (beta).")

sig = [f"{x}<{y}" for x, y in pairs if res[(x, y)] < 0.05]
print(f"\nclasses that differ at 0.05: {sig if sig else 'none'}")

with open("../results/constraint_vs_structure.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("wrote results/constraint_vs_structure.csv")
