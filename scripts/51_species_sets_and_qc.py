#!/usr/bin/env python3
"""Summarise orthologue coverage and alignment quality."""
import csv

import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq

WINDOW, MISMATCH, MIN_SEG, CLOSE = 25, 0.40, 10, 0.80

SETS = {
    "protein orthologues (conservation, motif)": "../data/tgfbi_linsi.fasta",
    "TGFBI codon alignment (selection)": "../data/tgfbi_codon.fasta",
    "matched TGFBI (paralogue comparison)": "../hpc_outputs_matched/tgfbi_codon_m.fasta",
    "matched periostin (paralogue comparison)": "../hpc_outputs_matched/postn_codon_m.fasta",
}


def ids(path):
    return {r.id for r in SeqIO.parse(path, "fasta")}


def species(name):
    """Strip the accession suffix from a species identifier."""
    parts = name.split("_")
    return "_".join(parts[:2]) if len(parts) >= 2 else name


sets = {k: {species(i) for i in ids(v)} for k, v in SETS.items()}
rows = []
print("species sets\n")
for k, v in sets.items():
    print(f"   {k:44s} {len(v)}")
    rows.append({"set": k, "n_species": len(v)})

prot = sets["protein orthologues (conservation, motif)"]
codon = sets["TGFBI codon alignment (selection)"]
match = sets["matched TGFBI (paralogue comparison)"]
lost_codon = sorted(prot - codon)
lost_match = sorted(codon - match)
print(f"\nin the protein set but not the codon set: {len(lost_codon)}")
print("   " + ", ".join(lost_codon))
print(f"\nin the codon set but not the matched set: {len(lost_match)}")
print("   " + ", ".join(lost_match))
print(f"\nin the codon set but not the protein set: {sorted(codon - prot)}")

with open("../results/species_sets.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["set", "n_species"])
    for r in rows:
        w.writerow([r["set"], r["n_species"]])
    w.writerow([])
    w.writerow(["lost between protein and codon set", len(lost_codon)])
    for s in lost_codon:
        w.writerow(["", s])
    w.writerow(["lost between codon and matched set", len(lost_match)])
    for s in lost_match:
        w.writerow(["", s])


def screen(path):
    """Apply both stages of the TGFBI alignment screen."""
    aln = {r.id: str(r.seq) for r in SeqIO.parse(path, "fasta")}
    names = sorted(aln)
    A = np.array([list(str(Seq(aln[n].replace("-", "N")).translate())) for n in names])
    valid = (A != "X") & (A != "*")
    n = len(names)
    ident = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            m = valid[i] & valid[j]
            ident[i, j] = ident[j, i] = (A[i][m] == A[j][m]).mean() if m.sum() else 0.0
    flagged, masked_windows, worst = [], 0, {}
    for i, name in enumerate(names):
        j = int(np.argmax(ident[i]))
        best = ident[i, j]
        m = valid[i] & valid[j]
        idx = np.flatnonzero(m)
        w = 0.0
        for s in range(0, max(1, len(idx) - WINDOW + 1)):
            seg = idx[s : s + WINDOW]
            if len(seg) < WINDOW:
                break
            w = max(w, float((A[i][seg] != A[j][seg]).mean()))
        worst[name] = (best, w)
        if best > CLOSE and w > MISMATCH:
            flagged.append(name)
            L = A.shape[1]
            for s in range(0, L - WINDOW + 1, WINDOW):
                seg = np.arange(s, min(s + WINDOW, L))
                comp = seg[m[seg]]
                if len(comp) < MIN_SEG:
                    continue
                if (A[i][comp] != A[j][comp]).mean() > MISMATCH:
                    masked_windows += 1
    return len(names), flagged, masked_windows, worst


print("\nthe same screen on both matched alignments\n")
out = []
for gene, path in (
    ("tgfbi", "../hpc_outputs_matched/tgfbi_codon_m.fasta"),
    ("postn", "../hpc_outputs_matched/postn_codon_m.fasta"),
):
    n, flagged, nwin, worst = screen(path)
    out.append(
        {
            "gene": gene,
            "n_species": n,
            "n_flagged": len(flagged),
            "n_windows_masked": nwin,
            "flagged_species": ";".join(sorted(flagged)),
        }
    )
    print(f"   {gene}: {len(flagged)} of {n} species flagged, " f"{nwin} windows would be masked")
    if flagged:
        print("      " + ", ".join(sorted(flagged)))

with open("../results/matched_qc_symmetric.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)
print("\nwrote results/species_sets.csv and results/matched_qc_symmetric.csv")
