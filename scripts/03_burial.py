#!/usr/bin/env python3
"""Compare isolated and assembled FAS1-4 accessibility."""
import csv, numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1 as T31

MAXASA = {
    "A": 129,
    "R": 274,
    "N": 195,
    "D": 193,
    "C": 167,
    "E": 223,
    "Q": 225,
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


def rsa(path, chain):
    """Compute RSA using protein atoms in one chain."""
    st = parser.get_structure("x", path)
    ch = list(st)[0][chain]
    for res in [r for r in ch if r.id[0] != " " or r.get_resname() not in T31]:
        ch.detach_child(res.id)
    sr.compute(ch, level="R")
    return {r.id[1]: r.sasa / MAXASA[T31[r.get_resname()]] for r in ch}


def rsa_with_het(path, chain):
    """Repeat the RSA calculation with waters and ligands."""
    st = parser.get_structure("x", path)
    ch = list(st)[0][chain]
    sr.compute(ch, level="R")
    return {
        r.id[1]: r.sasa / MAXASA[T31[r.get_resname()]]
        for r in ch
        if r.id[0] == " " and r.get_resname() in T31
    }


_st = parser.get_structure("het", "../data/5NV6.cif")
_ch = list(_st)[0]["A"]
_het = [r.get_resname() for r in _ch if r.id[0] != " "]
_clean, _dirty = rsa("../data/5NV6.cif", "A"), rsa_with_het("../data/5NV6.cif", "A")
_shifted = [q for q in _clean if _dirty[q] < _clean[q] - 1e-9]
print(
    f"heteroatoms in chain A of 5NV6: {len(_het)} "
    f"({', '.join(f'{n}x{_het.count(n)}' for n in sorted(set(_het)))})"
)
print(
    f"  RSA decrease with heteroatoms: n={len(_shifted)}/{len(_clean)}"
    f"  mean_affected={np.mean([_clean[q] - _dirty[q] for q in _shifted]):.3f}"
    f"  mean_chain={sum(_clean[q] - _dirty[q] for q in _shifted) / len(_clean):.3f}"
    f"  max={max(_clean[q] - _dirty[q] for q in _shifted):.3f}"
)

iso_x, iso_n, full = (
    rsa("../data/2VXP.cif", "A"),
    rsa("../data/2LTB.cif", "A"),
    rsa("../data/5NV6.cif", "A"),
)
rows = []
for p in sorted(set(iso_x) | set(iso_n) | set(full)):
    rows.append(
        {
            "pos": p,
            "rsa_2VXP": iso_x[p] if p in iso_x else float("nan"),
            "rsa_2LTB": iso_n[p] if p in iso_n else float("nan"),
            "rsa_5NV6": full[p] if p in full else float("nan"),
            "buried_on_assembly": iso_x[p] - full[p] if p in iso_x and p in full else float("nan"),
        }
    )
with open("../results/burial.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

m = [r for r in rows if 619 <= r["pos"] <= 624]
print("MATNGV 619-624")
for r in m:
    print(
        f"  {r['pos']}  isolated {r['rsa_2VXP']:.3f} / {r['rsa_2LTB']:.3f}"
        f"   full-length {r['rsa_5NV6']:.3f}   buried on assembly {r['buried_on_assembly']:+.3f}"
    )
dom = [r["rsa_5NV6"] for r in rows if not np.isnan(r["rsa_5NV6"])]
print(
    f"median RSA in full-length: MATNGV {np.median([r['rsa_5NV6'] for r in m]):.3f} "
    f"vs 5NV6 chain A {np.median(dom):.3f}"
)
print("wrote results/burial.csv")
