#!/usr/bin/env python3
"""Compare ATNGV conservation within species."""
import csv

from collections import Counter

import numpy as np
from Bio import SeqIO
from scipy.stats import wilcoxon

ORTHO = "../data/tgfbi_linsi.fasta"
HUMAN = "Homo_sapiens_Q15582"
WINDOWS = {
    "FAS1-1": range(224, 229),
    "FAS1-2": range(359, 364),
    "FAS1-3": range(486, 491),
    "FAS1-4": range(620, 625),
}

aln = {r.id: str(r.seq) for r in SeqIO.parse(ORTHO, "fasta")}
assert HUMAN in aln, f"{HUMAN} not in the alignment"
human = aln[HUMAN]

col = {}
n = 0
for c, ch in enumerate(human):
    if ch != "-":
        n += 1
        col[n] = c

counts = {}
for name, rng in WINDOWS.items():
    cols = [col[p] for p in rng]
    ref = "".join(human[c] for c in cols)
    per = []
    for sid, seq in aln.items():
        per.append(sum(1 for c, r in zip(cols, ref) if seq[c] == r))
    counts[name] = np.array(per)
    print(
        f"{name}  human {ref}  mean identity "
        f"{counts[name].mean() / len(cols):.3f}  "
        f"({int(counts[name].sum())}/{len(cols) * len(aln)} residue observations)"
    )

print(f"\n{len(aln)} orthologues, {len(WINDOWS)} windows, five columns each\n")

rows = []
order = ["FAS1-4", "FAS1-2", "FAS1-1", "FAS1-3"]
print("paired comparison against the FAS1-4 copy (signed-rank over species)\n")
for name in order[1:]:
    d = counts["FAS1-4"] - counts[name]
    nz = int((d != 0).sum())
    stat, p = wilcoxon(
        counts["FAS1-4"], counts[name], zero_method="wilcox", alternative="two-sided"
    )
    rows.append(
        {
            "window": name,
            "mean_identity": round(counts[name].mean() / 5, 4),
            "mean_identity_FAS1_4": round(counts["FAS1-4"].mean() / 5, 4),
            "species_FAS1_4_higher": int((d > 0).sum()),
            "species_other_higher": int((d < 0).sum()),
            "species_tied": int((d == 0).sum()),
            "wilcoxon_p": p,
        }
    )
    print(
        f"   FAS1-4 vs {name}:  {int((d > 0).sum())} species where FAS1-4 is more "
        f"conserved, {int((d < 0).sum())} where it is less, {int((d == 0).sum())} "
        f"tied   p = {p:.3g}"
    )

with open("../results/motif_copy_conservation.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

fam = {r.id: str(r.seq) for r in SeqIO.parse("../data/fas1_domains_aln.fasta", "fasta")}
ref = fam["Chordata_Q15582_D4"]
ungapped = [i for i, ch in enumerate(ref) if ch != "-"]
off = ref.replace("-", "").find("ATNGV")
assert off >= 0, "the human FAS1-4 row does not carry the motif"
gcol = ungapped[off + 3]
comp = Counter(s[gcol] for s in fam.values())
print(
    f"\nthe same column across {len(fam)} FAS1 domains of the wider family: "
    f"glycine in {comp['G']} ({100 * comp['G'] / len(fam):.1f}%)"
)
print("   " + ", ".join(f"{a} {n}" for a, n in comp.most_common()))
byclade = {}
for k, s in fam.items():
    cl = k.split("_")[0]
    g, n = byclade.get(cl, (0, 0))
    byclade[cl] = (g + (s[gcol] == "G"), n + 1)
print("   by clade: " + ", ".join(f"{c} {g}/{n}" for c, (g, n) in sorted(byclade.items())))
with open("../results/motif_glycine_column.csv", "w", newline="") as fh:
    wr = csv.writer(fh)
    wr.writerow(["clade", "glycine", "domains"])
    for c, (g, n) in sorted(byclade.items()):
        wr.writerow([c, g, n])
    wr.writerow(["all", comp["G"], len(fam)])

best = max(WINDOWS, key=lambda k: counts[k].mean())
print(f"\nthe most conserved of the four windows is {best}")
print("wrote results/motif_copy_conservation.csv")
