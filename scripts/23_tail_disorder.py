#!/usr/bin/env python3
"""Assess disorder in the C-terminal tail."""
import csv, json, os, warnings
import numpy as np
from Bio.PDB import MMCIFParser, Superimposer

warnings.filterwarnings("ignore")
os.chdir(os.path.dirname(os.path.abspath(__file__)))
FAS1_4 = (502, 632)
TAIL = (638, 683)
PLDDT_DISORDER = 50
PAE_CONFIDENT = 10

model = MMCIFParser(QUIET=True).get_structure("af", "../data/AF-Q15582.cif")[0]["A"]
plddt = {r.id[1]: r["CA"].get_bfactor() for r in model if "CA" in r}
pae_doc = json.load(open("../data/AF-Q15582_pae.json"))
pae = np.array(
    (pae_doc[0] if isinstance(pae_doc, list) else pae_doc)["predicted_aligned_error"], dtype=float
)

xtal = {
    r.id[1]: r
    for r in MMCIFParser(QUIET=True).get_structure("x", "../data/5NV6.cif")[0]["A"]
    if r.id[0] == " " and "CA" in r
}


def rmsd(lo, hi):
    shared = [p for p in range(lo, hi + 1) if p in plddt and p in xtal]
    sup = Superimposer()
    sup.set_atoms([xtal[p]["CA"] for p in shared], [model[p]["CA"] for p in shared])
    return sup.rms, len(shared)


print("agreement with the crystal structure")
for label, (lo, hi) in (
    ("ordered region 43-637", (43, 637)),
    ("FAS1-4 alone", FAS1_4),
    ("FAS1-3 alone", (375, 501)),
):
    r, n = rmsd(lo, hi)
    print(f"    {label:24s} RMSD {r:.2f} A over {n} CA")

mean = lambda lo, hi: float(np.mean([plddt[i] for i in range(lo, hi + 1) if i in plddt]))
idx4 = np.arange(FAS1_4[0] - 1, FAS1_4[1])
idxt = np.arange(TAIL[0] - 1, TAIL[1])
block = pae[np.ix_(idx4, idxt)]
rows = [
    {
        "region": "FAS1-4 502-632",
        "mean_plddt": round(mean(*FAS1_4), 1),
        "median_pae_to_FAS14": round(float(np.median(pae[np.ix_(idx4, idx4)])), 1),
    },
    {
        "region": "tail 638-683",
        "mean_plddt": round(mean(*TAIL), 1),
        "median_pae_to_FAS14": round(float(np.median(block)), 1),
    },
]

print("\nconfidence in the tail")
for r in rows:
    print(
        f"    {r['region']:16s} mean pLDDT {r['mean_plddt']:5.1f}   "
        f"median PAE to FAS1-4 {r['median_pae_to_FAS14']:5.1f} A"
    )
print(
    f"    pairs of tail and FAS1-4 residues placed to better than "
    f"{PAE_CONFIDENT} A: {(block < PAE_CONFIDENT).mean():.1%}"
)
print(f"\nTail pLDDT threshold: {PLDDT_DISORDER}")

with open("../results/tail_disorder.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("\nwrote results/tail_disorder.csv")
