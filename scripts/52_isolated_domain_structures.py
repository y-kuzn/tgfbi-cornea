#!/usr/bin/env python3
"""Measure window RSA in isolated-domain structures."""
import csv
import warnings

from Bio.PDB import MMCIFParser, ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1 as T31
from window_rsa import TIEN, window_rsa

warnings.filterwarnings("ignore")
WINDOW = list(range(615, 625))
FAS1_4 = (502, 635)
SR = ShrakeRupley()

SOURCES = [
    ("5NV6", "A", "assembled protein", None),
    ("5NV6", "A", "FAS1-4 excised from the assembled structure", FAS1_4),
    ("2VXP", None, "isolated FAS1-4, crystal", None),
    ("2LTB", None, "isolated FAS1-4, NMR (first model)", None),
]


def rsa_map(pdb_id, cid, keep):
    model = MMCIFParser(QUIET=True).get_structure("x", f"../data/{pdb_id}.cif")[0]
    ch = model[cid] if cid else next(iter(model))
    for r in list(ch):
        if r.id[0] != " " or r.get_resname() not in T31:
            ch.detach_child(r.id)
        elif keep and not (keep[0] <= r.id[1] <= keep[1]):
            ch.detach_child(r.id)
    SR.compute(ch, level="R")
    return {r.id[1]: (r.sasa, T31[r.get_resname()]) for r in ch}


rows = []
for pdb_id, cid, label, keep in SOURCES:
    m = rsa_map(pdb_id, cid, keep)
    have = [p for p in WINDOW if p in m]
    if not have:
        print(f"{pdb_id}: window not present, skipped")
        continue
    win = window_rsa(m, have)
    m619 = m[619][0] / TIEN[m[619][1]] if 619 in m else float("nan")
    rows.append(
        {
            "pdb": pdb_id,
            "state": label,
            "residues_of_window_present": len(have),
            "rsa_window_615_624": round(win, 3),
            "rsa_M619": round(m619, 3),
        }
    )
    print(f"{pdb_id:6s} {label:46s} window {win:.3f}   M619 {m619:.3f}")

with open("../results/isolated_domain_structures.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

iso = [r for r in rows if r["state"] != "assembled protein"]
asm = [r for r in rows if r["state"] == "assembled protein"][0]
print(f"\nassembled: window {asm['rsa_window_615_624']:.3f}, M619 {asm['rsa_M619']:.3f}")
print(
    "isolated-domain values for M619 range "
    f"{min(r['rsa_M619'] for r in iso):.3f} to {max(r['rsa_M619'] for r in iso):.3f}; "
    "none is interchangeable with the assembled value"
)
print("wrote results/isolated_domain_structures.csv")
