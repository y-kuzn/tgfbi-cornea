#!/usr/bin/env python3
"""Compare residue conservation across two alignments."""
import csv
from scipy.stats import pearsonr
from Bio import SeqIO

ALN = "../data/tgfbi_linsi.fasta"
DOMAINS = {
    "EMI/CROPT": (43, 102),
    "FAS1-1": (103, 236),
    "FAS1-2": (240, 371),
    "FAS1-3": (375, 498),
    "FAS1-4": (502, 632),
}

recs = {r.id: str(r.seq) for r in SeqIO.parse(ALN, "fasta")}
human = recs[next(k for k in recs if k.startswith("Homo"))]
col, pos = {}, 0
for i, ch in enumerate(human, 1):
    if ch != "-":
        pos += 1
        col[pos] = i
seq = human.replace("-", "")
assert len(seq) == 683, f"human record has {len(seq)} residues, expected 683"

rows = []
for p in range(1, 684):
    c = [recs[k][col[p] - 1] for k in recs]
    ng = [x for x in c if x != "-"]  # Exclude gaps from the denominator.
    rows.append(
        {
            "pos": p,
            "residue": seq[p - 1],
            "conservation": round(c.count(seq[p - 1]) / len(ng), 4),
            "n_gaps": len(c) - len(ng),
            "n_states": len(set(ng)),
        }
    )

with open("../results/conservation.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

print(f"{len(recs)} species, {len(human)} alignment columns")
for name, (lo, hi) in DOMAINS.items():
    v = [r["conservation"] for r in rows if lo <= r["pos"] <= hi]
    inv = sum(1 for x in v if x >= 0.999)
    print(f"{name:11s} mean {sum(v)/len(v):.3f}  invariant {inv}/{len(v)}")
print("\nMATNGV 619-624:", [rows[p - 1]["conservation"] for p in range(619, 625)])
print("wrote results/conservation.csv")

famsa = {r.id: str(r.seq) for r in SeqIO.parse("../data/tgfbi_famsa.fasta", "fasta")}
fh_name = next(k for k in famsa if k.startswith("Homo"))
fcol, n = {}, 0
for i, c in enumerate(famsa[fh_name]):
    if c != "-":
        n += 1
        fcol[n] = i
fam_cons = {}
for p in fcol:
    column = [famsa[k][fcol[p]] for k in famsa]
    ungapped = [x for x in column if x != "-"]
    fam_cons[p] = column.count(seq[p - 1]) / len(ungapped) if ungapped else 0.0

shared = [r["pos"] for r in rows if r["pos"] in fam_cons]
a = [rows[p - 1]["conservation"] for p in shared]
b = [fam_cons[p] for p in shared]
diff = [abs(x - y) for x, y in zip(a, b)]
rho = pearsonr(a, b)[0]
print(
    f"\nMAFFT against FAMSA over {len(shared)} positions: r = {rho:.3f}, "
    f"mean |difference| {sum(diff) / len(diff):.3f}, largest {max(diff):.3f}"
)
inv_m = {p for p in shared if rows[p - 1]["conservation"] >= 0.999}
inv_f = {p for p in shared if fam_cons[p] >= 0.999}
print(
    f"    invariant positions: {len(inv_m)} by MAFFT, {len(inv_f)} by FAMSA, "
    f"{len(inv_m & inv_f)} shared"
)
for p in (616, 619, 620, 621, 622, 623, 624):
    if p in fam_cons:
        print(
            f"    position {p}: MAFFT {rows[p - 1]['conservation']:.3f}  "
            f"FAMSA {fam_cons[p]:.3f}"
        )

with open("../results/aligner_comparison.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["pos", "residue", "conservation_mafft", "conservation_famsa"])
    for p in shared:
        w.writerow([p, seq[p - 1], round(rows[p - 1]["conservation"], 4), round(fam_cons[p], 4)])
print("wrote results/aligner_comparison.csv")
