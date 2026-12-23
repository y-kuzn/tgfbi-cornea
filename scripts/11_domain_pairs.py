#!/usr/bin/env python3
"""Measure sequence identity between FAS1 repeats."""
import csv, os, re
from collections import defaultdict
from Bio import SeqIO, Align

OUT = "../results"
DOMS = "../data/fas1_domains.fasta"
EXPANDED = "../data/fas1_domains_expanded.fasta"
MOTIF_RE = re.compile(r"ATNGV|TTNGV")  # Search for both motif sequences.

aligner = Align.PairwiseAligner(scoring="blastp", mode="global")
STANDARD = set("ACDEFGHIKLMNPQRSTVWY")


def clean(seq):
    """Keep residues in the BLOSUM62 alphabet."""
    return "".join(c for c in seq.upper() if c in STANDARD)


def identity(a, b):
    """Count matches over all columns of the global alignment."""
    aln = aligner.align(clean(a), clean(b))[0]
    top, bottom = str(aln[0]), str(aln[1])
    same = sum(1 for x, y in zip(top, bottom) if x == y and x != "-")
    return same / len(top)


def mask_motif(seq):
    return MOTIF_RE.sub("", seq)


def by_protein(path):
    out = defaultdict(dict)
    for rec in SeqIO.parse(path, "fasta"):
        m = re.match(r"(.+)_D(\d)$", rec.id)
        if m:
            out[m.group(1)][int(m.group(2))] = str(rec.seq)
    return out


os.makedirs(OUT, exist_ok=True)

prot = by_protein(DOMS)
rows = []
for name in ("TGFBI_human", "POSTN_human"):
    if name not in prot:
        continue
    d = prot[name]
    for masked in (False, True):
        seqs = {k: (mask_motif(v) if masked else v) for k, v in d.items()}
        for i in sorted(seqs):
            for j in sorted(seqs):
                if i < j:
                    rows.append(
                        {
                            "protein": name,
                            "motif_masked": int(masked),
                            "pair": f"D{i}-D{j}",
                            "identity": round(identity(seqs[i], seqs[j]), 3),
                        }
                    )
with open(f"{OUT}/intra_domain_identity.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

for name in sorted({r["protein"] for r in rows}):
    for masked in (0, 1):
        sub = [r for r in rows if r["protein"] == name and r["motif_masked"] == masked]
        best = max(sub, key=lambda r: r["identity"])
        second = sorted(sub, key=lambda r: -r["identity"])[1]
        tag = "motif masked" if masked else "as is       "
        print(
            f"{name:12s} {tag}: max {best['pair']} {best['identity']:.3f} "
            f"(next {second['pair']} {second['identity']:.3f})"
        )

fam = by_protein(EXPANDED)
four = {k: v for k, v in fam.items() if set(v) >= {1, 2, 3, 4}}
fam_rows = []
for name, d in sorted(four.items()):
    vals = {f"D{i}-D{j}": identity(d[i], d[j]) for i in (1, 2, 3, 4) for j in (1, 2, 3, 4) if i < j}
    best = max(vals, key=vals.get)
    fam_rows.append(
        {
            "protein": name,
            "max_pair": best,
            "max_identity": round(vals[best], 3),
            "D2_D4": round(vals["D2-D4"], 3),
            "mean": round(sum(vals.values()) / len(vals), 3),
        }
    )
with open(f"{OUT}/fas1_pair_identity.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(fam_rows[0]))
    w.writeheader()
    w.writerows(fam_rows)

n24 = sum(1 for r in fam_rows if r["max_pair"] == "D2-D4")
print(f"\nproteins with four FAS1 domains: {len(fam_rows)}; D2-D4 is the maximum in {n24}")
for r in fam_rows:
    if r["max_pair"] == "D2-D4":
        print(f"    {r['protein']:24s} {r['max_identity']:.3f}")
print("wrote intra_domain_identity.csv and fas1_pair_identity.csv")
