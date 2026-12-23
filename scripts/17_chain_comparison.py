#!/usr/bin/env python3
"""Compare the two chains of 5NV6."""
import csv
import numpy as np
from Bio.PDB import MMCIFParser, ShrakeRupley, Superimposer
from Bio.PDB.Polypeptide import protein_letters_3to1 as T31

FAS1_3, FAS1_4 = (375, 501), (502, 632)
TIEN = {
    "A": 129,
    "R": 274,
    "N": 195,
    "D": 193,
    "C": 167,
    "Q": 225,
    "E": 223,
    "G": 104,
    "H": 224,
    "I": 197,
    "L": 201,
    "K": 236,
    "M": 224,
    "F": 240,
    "P": 159,
    "S": 155,
    "T": 172,
    "W": 285,
    "Y": 263,
    "V": 174,
}
parser, sr = MMCIFParser(QUIET=True), ShrakeRupley()


def load(chain_id):
    st = parser.get_structure("x", "../data/5NV6.cif")
    ch = list(st)[0][chain_id]
    for res in [r for r in ch if r.id[0] != " " or r.get_resname() not in T31]:
        ch.detach_child(res.id)
    return ch


def ca(chain, lo, hi):
    return {r.id[1]: r["CA"] for r in chain if lo <= r.id[1] <= hi and "CA" in r}


A, B = load("A"), load("B")
a4, b4 = ca(A, *FAS1_4), ca(B, *FAS1_4)
a3, b3 = ca(A, *FAS1_3), ca(B, *FAS1_3)
shared4 = sorted(set(a4) & set(b4))
shared3 = sorted(set(a3) & set(b3))

sup = Superimposer()
sup.set_atoms([b4[p] for p in shared4], [a4[p] for p in shared4])
sup.apply([atom for r in A for atom in r])
rms4 = sup.rms
d3 = np.array([np.linalg.norm(a3[p].coord - b3[p].coord) for p in shared3])

A2, B2 = load("A"), load("B")
sup2 = Superimposer()
a3b, b3b = ca(A2, *FAS1_3), ca(B2, *FAS1_3)
sup2.set_atoms([b3b[p] for p in shared3], [a3b[p] for p in shared3])
rms3 = sup2.rms


def area(chain, spans):
    st = parser.get_structure("x", "../data/5NV6.cif")
    ch = list(st)[0][chain]
    keep = [
        r
        for r in ch
        if r.id[0] == " "
        and r.get_resname() in T31
        and any(lo <= r.id[1] <= hi for lo, hi in spans)
    ]
    for r in [r for r in ch if r not in keep]:
        ch.detach_child(r.id)
    sr.compute(ch, level="R")
    return sum(r.sasa for r in ch)


rows = []
for c in ("A", "B"):
    s3 = area(c, [FAS1_3])
    s4 = area(c, [FAS1_4])
    s34 = area(c, [FAS1_3, FAS1_4])
    rows.append(
        {
            "chain": c,
            "sasa_FAS1_3": round(s3, 1),
            "sasa_FAS1_4": round(s4, 1),
            "sasa_together": round(s34, 1),
            "buried_area": round((s3 + s4 - s34) / 2, 1),
        }
    )

with open("../results/chain_comparison.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

print(f"FAS1-4 superposed between chains: {len(shared4)} CA, RMSD {rms4:.2f} A")
print(f"FAS1-3 superposed on its own:     {len(shared3)} CA, RMSD {rms3:.2f} A")
print(
    f"after superposing FAS1-4, FAS1-3 CA differ by median {np.median(d3):.1f} A, "
    f"max {d3.max():.1f} A"
)
for r in rows:
    print(f"chain {r['chain']}: interface buries {r['buried_area']:.0f} A2 per side")
print("wrote results/chain_comparison.csv")
