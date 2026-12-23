#!/usr/bin/env python3
"""Measure domain burial and motif accessibility."""
import csv
import numpy as np
from Bio.PDB import MMCIFParser, ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1 as T31
from window_rsa import window_rsa

CIF = "../data/5NV6.cif"
DOMAINS = {
    "EMI": (43, 102),
    "FAS1-1": (103, 236),
    "FAS1-2": (240, 371),
    "FAS1-3": (375, 498),
    "FAS1-4": (502, 632),
}
MOTIF = {"FAS1-1": (224, 228), "FAS1-2": (359, 363), "FAS1-3": (486, 490), "FAS1-4": (620, 624)}
parser, sr = MMCIFParser(QUIET=True), ShrakeRupley()


def chain_rsa(chain_id, keep=None):
    st = parser.get_structure("x", CIF)
    ch = st[0][chain_id]
    for res in [
        r
        for r in ch
        if r.id[0] != " "
        or r.get_resname() not in T31
        or (keep and not (keep[0] <= r.id[1] <= keep[1]))
    ]:
        ch.detach_child(res.id)
    sr.compute(ch, level="R")
    areas = {r.id[1]: r.sasa for r in ch}
    residues = {r.id[1]: (r.sasa, T31[r.get_resname()]) for r in ch}
    return areas, residues


rows, motif_rows = [], []
for cid in ("A", "B"):
    abs_full, full = chain_rsa(cid)
    for d, span in DOMAINS.items():
        abs_alone, alone = chain_rsa(cid, keep=span)
        a_tot = sum(abs_alone.values())
        i_tot = sum(v for p, v in abs_full.items() if span[0] <= p <= span[1])
        rows.append(
            {
                "chain": cid,
                "domain": d,
                "residues": len(abs_alone),
                "sasa_alone": round(a_tot),
                "sasa_in_chain": round(i_tot),
                "buried_by_neighbours": round(a_tot - i_tot),
                "fraction_buried": round((a_tot - i_tot) / a_tot, 3),
            }
        )
        if d in MOTIF:
            lo, hi = MOTIF[d]
            window = range(lo, hi + 1)
            ma = window_rsa(alone, window)
            mf = window_rsa(full, window)
            motif_rows.append(
                {
                    "chain": cid,
                    "domain": d,
                    "window": f"{lo}-{hi}",
                    "rsa_in_domain": round(ma, 3),
                    "rsa_in_protein": round(mf, 3),
                    "buried_on_assembly": round(ma - mf, 3),
                }
            )

st = parser.get_structure("x", CIF)
sg = [r for r in st[0]["A"] if r.get_resname() == "CYS" and "SG" in r]
bonds = [
    (x.id[1], y.id[1])
    for i, x in enumerate(sg)
    for y in sg[i + 1 :]
    if np.linalg.norm(x["SG"].coord - y["SG"].coord) < 2.5
]
dom_of = lambda p: next((d for d, (a, b) in DOMAINS.items() if a <= p <= b), "outside")

with open("../results/domain_anchoring.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
with open("../results/motif_burial_by_copy.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(motif_rows[0]))
    w.writeheader()
    w.writerows(motif_rows)

get = lambda c, d, k: next(r[k] for r in rows if r["chain"] == c and r["domain"] == d)
print("Burial by neighbouring domains")
print(f"{'domain':8s} {'chain A':>9s} {'chain B':>9s} {'cysteines':>10s} {'disulfides':>11s}")
for d in DOMAINS:
    n_cys = sum(1 for r in sg if dom_of(r.id[1]) == d)
    n_ss = sum(1 for p, q in bonds if d in (dom_of(p), dom_of(q)))
    print(
        f"{d:8s} {get('A', d, 'fraction_buried'):9.1%} {get('B', d, 'fraction_buried'):9.1%}"
        f" {n_cys:10d} {n_ss:11d}"
    )
least = min(DOMAINS, key=lambda d: get("A", d, "fraction_buried"))
print(
    f"least held: {least}, in both chains; disulfides "
    + ", ".join(f"{p}-{q} ({dom_of(p)}/{dom_of(q)})" for p, q in bonds)
)

print("\nthe motif window in each copy, chain A")
print(
    f"{'copy':8s} {'window':10s} {'in domain':>10s} {'in protein':>11s} {'buried on assembly':>19s}"
)
for r in motif_rows:
    if r["chain"] == "A":
        print(
            f"{r['domain']:8s} {r['window']:10s} {r['rsa_in_domain']:10.3f}"
            f" {r['rsa_in_protein']:11.3f} {r['buried_on_assembly']:19.3f}"
        )
from Bio import SeqIO

aln = {r.id: str(r.seq) for r in SeqIO.parse("../data/tgfbi_linsi.fasta", "fasta")}
human = next(k for k in aln if k.startswith("Homo"))
col, n = {}, 0
for i, c in enumerate(aln[human]):
    if c != "-":
        n += 1
        col[n] = i

print("\ncysteines per domain across 126 TGFBI orthologues")
print(f"{'domain':8s} {'human':>6s} {'species with >=1':>17s}")
cys_rows = []
for d, (a, b) in DOMAINS.items():
    cols = [col[p] for p in range(a, b + 1) if p in col]
    with_cys = sum(1 for s in aln.values() if any(s[i] == "C" for i in cols))
    h_cys = sum(1 for i in cols if aln[human][i] == "C")
    cys_rows.append(
        {"domain": d, "human_cys": h_cys, "species_with_cys": with_cys, "n_species": len(aln)}
    )
    print(f"{d:8s} {h_cys:6d} {with_cys:12d} / {len(aln)}")

para = {
    r.id: str(r.seq).replace("-", "") for r in SeqIO.parse("../data/fas1_domains.fasta", "fasta")
}
print("\nthe same four domains in the paralogue")
for k in sorted(para):
    if k.startswith(("TGFBI_human", "POSTN_human")):
        print(f"   {k:16s} Cys {para[k].count('C')}")
with open("../results/cysteines_by_domain.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(cys_rows[0]))
    w.writeheader()
    w.writerows(cys_rows)
print("wrote results/cysteines_by_domain.csv")
print("wrote results/domain_anchoring.csv and results/motif_burial_by_copy.csv")
