#!/usr/bin/env python3
"""Check periostin tail coverage."""
import csv
import json, os, statistics

os.chdir(os.path.dirname(os.path.abspath(__file__)))
SEGMENTS = [
    ("EMI", 40, 94),
    ("FAS1-1", 97, 230),
    ("FAS1-2", 234, 365),
    ("FAS1-3", 368, 492),
    ("FAS1-4", 496, 628),
    ("C-terminal region", 629, 836),
]

plddt = {}
for line in open("../data/AF-Q15063.cif", encoding="utf-8"):
    if line.startswith("ATOM"):
        f = line.split()
        if f[3] == "CA":
            plddt[int(f[8])] = float(f[14])
assert len(plddt) == 836, len(plddt)

ann = json.load(open("../data/Q15063_uniprot.json", encoding="utf-8"))
varseq = [
    (f["location"]["start"]["value"], f["location"]["end"]["value"])
    for f in ann.get("features", [])
    if f["type"] == "Alternative sequence"
]
isoforms = sum(
    len(c.get("isoforms", []))
    for c in ann.get("comments", [])
    if c["commentType"] == "ALTERNATIVE PRODUCTS"
)

rows = []
for name, lo, hi in SEGMENTS:
    v = [plddt[i] for i in range(lo, hi + 1)]
    rows.append(
        {
            "segment": name,
            "start": lo,
            "end": hi,
            "residues": len(v),
            "mean_plddt": round(statistics.mean(v), 1),
            "frac_below_50": round(sum(x < 50 for x in v) / len(v), 3),
            "frac_below_70": round(sum(x < 70 for x in v) / len(v), 3),
        }
    )
with open("../results/periostin_tail.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

for r in rows:
    print(
        f"{r['segment']:18s} {r['start']:4d}-{r['end']:4d}  {r['residues']:3d} res  "
        f"mean pLDDT {r['mean_plddt']:5.1f}  below 50 {r['frac_below_50']:.0%}"
    )
cov = json.load(open("../data/postn_pdb_coverage.json", encoding="utf-8"))
last, nocov = cov["last_residue_in_any_structure"], cov["residues_with_no_structure"]
ranges = ", ".join(
    f"{k} {v['uniprot_first_observed']}-{v['uniprot_last_observed']}"
    for k, v in sorted(cov["entries"].items())
)
print(
    f"\nstructural coverage ({ranges}): last residue modelled in any entry {last}; "
    f"of the {836 - SEGMENTS[-2][2]} residues beyond FAS1-4, {nocov} have no structure"
)

tail_lo, tail_hi = SEGMENTS[-1][1], SEGMENTS[-1][2]
inside = [s for s in varseq if s[0] >= tail_lo and s[1] <= tail_hi]
print(
    f"\nalternative-sequence segments: {len(varseq)}, of which {len(inside)} lie inside "
    f"{tail_lo}-{tail_hi}: {inside}"
)
print(f"annotated isoforms: {isoforms}")
print("wrote results/periostin_tail.csv")
