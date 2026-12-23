#!/usr/bin/env python3
"""Measure buried area between FAS1 domains."""
import csv
import itertools
import warnings

from Bio.PDB import MMCIFParser, ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1 as T31

warnings.filterwarnings("ignore")
CIF = "../data/5NV6.cif"
DOMAINS = {"FAS1-1": (103, 239), "FAS1-2": (240, 374), "FAS1-3": (375, 501), "FAS1-4": (502, 635)}
SR = ShrakeRupley()


def sasa(cid, keep):
    """Sum SASA over the selected residues."""
    ch = MMCIFParser(QUIET=True).get_structure("x", CIF)[0][cid]
    n = 0
    for r in list(ch):
        if r.id[0] != " " or r.get_resname() not in T31 or r.id[1] not in keep:
            ch.detach_child(r.id)
        else:
            n += 1
    SR.compute(ch, level="R")
    return sum(r.sasa for r in ch), n


present = {}
first = MMCIFParser(QUIET=True).get_structure("x", CIF)[0]
for cid in ("A", "B"):
    present[cid] = {r.id[1] for r in first[cid] if r.id[0] == " " and r.get_resname() in T31}

rows = []
for cid in ("A", "B"):
    sets = {d: {i for i in range(lo, hi + 1)} & present[cid] for d, (lo, hi) in DOMAINS.items()}
    alone = {d: sasa(cid, s) for d, s in sets.items()}
    for a, b in itertools.combinations(DOMAINS, 2):
        both, _ = sasa(cid, sets[a] | sets[b])
        buried = alone[a][0] + alone[b][0] - both
        rows.append(
            {
                "chain": cid,
                "pair": f"{a}/{b}",
                "adjacent": abs(list(DOMAINS).index(a) - list(DOMAINS).index(b)) == 1,
                "n_res_i": alone[a][1],
                "n_res_j": alone[b][1],
                "buried_total_A2": round(buried, 1),
                "buried_per_side_A2": round(buried / 2, 1),
            }
        )

with open("../results/domain_interfaces.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

print("buried surface area between the FAS1 domains of 5NV6\n")
print(
    f"{'pair':16s} {'adj':4s} {'A total':>9s} {'B total':>9s} " f"{'A / side':>9s} {'B / side':>9s}"
)
order = sorted(
    {r["pair"] for r in rows},
    key=lambda p: -[r["buried_total_A2"] for r in rows if r["pair"] == p and r["chain"] == "A"][0],
)
for pair in order:
    a = [r for r in rows if r["pair"] == pair and r["chain"] == "A"][0]
    b = [r for r in rows if r["pair"] == pair and r["chain"] == "B"][0]
    print(
        f"{pair:16s} {'yes' if a['adjacent'] else 'no':4s} "
        f"{a['buried_total_A2']:9.1f} {b['buried_total_A2']:9.1f} "
        f"{a['buried_per_side_A2']:9.1f} {b['buried_per_side_A2']:9.1f}"
    )

adj = [r for r in rows if r["adjacent"]]
lo = min(adj, key=lambda r: r["buried_total_A2"])
hi = max(adj, key=lambda r: r["buried_total_A2"])
print(
    f"\nconsecutive domains: smallest contact {lo['pair']} "
    f"({lo['buried_total_A2']:.0f} A2 total, {lo['buried_per_side_A2']:.0f} per side, "
    f"chain {lo['chain']}), largest {hi['pair']} "
    f"({hi['buried_total_A2']:.0f} A2 total, chain {hi['chain']})"
)
print("wrote results/domain_interfaces.csv")
