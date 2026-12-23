#!/usr/bin/env python3
"""Map alignment columns to human positions."""
import sys, csv
from Bio import SeqIO

alignment = sys.argv[1] if len(sys.argv) > 1 else "tgfbi_linsi.fasta"
records = {r.id: str(r.seq) for r in SeqIO.parse(alignment, "fasta")}

if len(sys.argv) > 2:
    human_name = sys.argv[2]
else:
    candidates = [k for k in records if "sapiens" in k.lower()]
    if len(candidates) != 1:
        sys.exit(
            f"cannot identify the human sequence, candidates: {candidates}. "
            f"Pass the name as the second argument."
        )
    human_name = candidates[0]
human = records[human_name]
print(f"{len(records)} sequences, {len(human)} columns, human = {human_name}")

rows, position = [], 0
for column, residue in enumerate(human, start=1):
    if residue != "-":
        position += 1
        rows.append({"column": column, "human_pos": position, "residue": residue})
if position != 683:
    print(f"WARNING: {human_name} has {position} residues, not the 683 of Q15582")

with open("../results/column_map.csv", "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=["column", "human_pos", "residue"])
    writer.writeheader()
    writer.writerows(rows)

by_pos = {r["human_pos"]: r for r in rows}
core = [by_pos[p] for p in range(611, 634) if p in by_pos]
if core:
    sequence = "".join(r["residue"] for r in core)
    print(
        f"core 611-633: columns {core[0]['column']}-{core[-1]['column']}, {sequence}, "
        f"matches Q15582: {sequence == 'EPVAEPDIMATNGVVHVITNVLQ'}"
    )
for p in (124, 555, 623, 626):
    if p in by_pos:
        print(f"  position {p}: column {by_pos[p]['column']}, residue {by_pos[p]['residue']}")
