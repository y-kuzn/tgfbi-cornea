#!/usr/bin/env python3
"""Separate synonymous and nonsynonymous differences."""

import itertools
from functools import cache
import os

import numpy as np
import pandas as pd
from Bio.Seq import Seq

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.join(HERE, "..")

OMEGA = {
    "TGFBI": [0.0450, 0.0811, 0.1434, 0.1246],
    "POSTN": [0.0640, 0.0877, 0.1008, 0.0934],
    "Fas1": [0.1238, 0.0735, 0.0550, 0.0561],
    "Mfas": [0.0845, 0.0566, 0.0555, 0.0568],
}
SETS = {
    "TGFBI": "hpc_outputs_matched/partitions/tgfbi_FAS1-%d.fasta",
    "POSTN": "hpc_outputs_matched/partitions/postn_FAS1-%d.fasta",
    "Fas1": "hpc_outputs_insect/fas1/fas1dros_FAS1-%d.fasta",
    "Mfas": "hpc_outputs_insect/mfas/mfasdros_FAS1-%d.fasta",
}
MIN_CODONS = 30


def read_fasta(path):
    seqs, key = {}, None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                key = line[1:].split()[0]
                seqs[key] = []
            elif line:
                seqs[key].append(line)
    return {k: "".join(v).upper() for k, v in seqs.items()}


@cache
def translate(codon):
    return str(Seq(codon).translate())


def decompose(aln):
    names = list(aln)
    gc3 = []
    for k in names:
        s = aln[k]
        third = [s[3 * i + 2] for i in range(len(s) // 3) if "-" not in s[3 * i : 3 * i + 3]]
        gc3.append(sum(c in "GC" for c in third) / max(len(third), 1))
    pn, ps = [], []
    for a, b in itertools.combinations(names, 2):
        s1, s2 = aln[a], aln[b]
        n_diff = n_tot = s_diff = s_tot = 0
        for i in range(min(len(s1), len(s2)) // 3):
            c1, c2 = s1[3 * i : 3 * i + 3], s2[3 * i : 3 * i + 3]
            if len(c1) < 3 or len(c2) < 3 or "-" in c1 or "-" in c2:
                continue
            if translate(c1) == translate(c2):
                s_tot += 1
                s_diff += c1 != c2
            else:
                n_diff += 1
            n_tot += 1
        if n_tot > MIN_CODONS:
            pn.append(n_diff / n_tot)
            ps.append(s_diff / max(s_tot, 1))
    return float(np.mean(pn)), float(np.mean(ps)), float(np.mean(gc3)), len(names)


rows = []
for gene, tmpl in SETS.items():
    for dom in range(1, 5):
        aln = read_fasta(os.path.join(B, tmpl % dom))
        p_n, p_s, gc3, n = decompose(aln)
        rows.append(
            dict(
                gene=gene,
                dom=dom,
                omega=OMEGA[gene][dom - 1],
                n=n,
                GC3=round(gc3, 4),
                pN=round(p_n, 4),
                pS=round(p_s, 4),
            )
        )

out = pd.DataFrame(rows)
out.to_csv(os.path.join(B, "results", "omega_decomposition.csv"), index=False)

WHOLE = {
    "TGFBI": "hpc_outputs_matched/tgfbi_codon_m.fasta",
    "POSTN": "hpc_outputs_matched/postn_codon_m.fasta",
    "TGFBI (76 spp., unmatched)": "data/tgfbi_codon.fasta",
    "Fas1": "hpc_outputs_insect/fas1/fas1_dros_codon.fasta",
    "Mfas": "hpc_outputs_insect/mfas/mfas_dros_codon.fasta",
}
sat = []
for gene, rel in WHOLE.items():
    path = os.path.join(B, rel)
    if not os.path.exists(path):
        continue
    aln = read_fasta(path)
    vals = []
    for a, b in itertools.combinations(sorted(aln), 2):
        s1, s2 = aln[a], aln[b]
        tot = match = 0
        for i in range(min(len(s1), len(s2)) // 3):
            c1, c2 = s1[3 * i : 3 * i + 3], s2[3 * i : 3 * i + 3]
            if len(c1) < 3 or len(c2) < 3 or "-" in c1 or "-" in c2:
                continue
            tot += 1
            match += c1[2] == c2[2]
        if tot:
            vals.append(match / tot)
    arr = np.array(vals)
    sat.append(
        dict(
            alignment=gene,
            n_seqs=len(aln),
            n_pairs=len(arr),
            median_p3=round(float(np.median(arr)), 4),
            min_p3=round(float(arr.min()), 4),
            max_p3=round(float(arr.max()), 4),
        )
    )
sdf = pd.DataFrame(sat)
sdf.to_csv(os.path.join(B, "results", "saturation_check.csv"), index=False)
print()
print(sdf.to_string(index=False))

ci = pd.read_csv(os.path.join(B, "results", "tandem_omega_ci.csv"))
ci = ci[ci.domain.str.startswith("FAS1")].copy()
ci["protein"] = ci.gene.replace({"periostin": "POSTN"})
dec = out.copy()
dec["domain"] = "FAS1-" + dec.dom.astype(str)
dec = dec.rename(columns={"gene": "protein", "n": "n_species"})
sumtab = (
    ci.merge(
        dec[["protein", "domain", "n_species", "pN", "pS", "GC3"]],
        on=["protein", "domain"],
        how="inner",
    )
    .loc[
        :, ["protein", "clade", "n_species", "domain", "omega", "ci_lo", "ci_hi", "pN", "pS", "GC3"]
    ]
    .rename(columns={"ci_lo": "ci_low", "ci_hi": "ci_high"})
)
for c, k in (("omega", 4), ("ci_low", 4), ("ci_high", 4), ("pN", 4), ("pS", 4), ("GC3", 3)):
    sumtab[c] = sumtab[c].round(k)
order = {p: i for i, p in enumerate(["TGFBI", "POSTN", "Fas1", "Mfas"])}
sumtab = sumtab.sort_values(
    ["protein", "domain"], key=lambda s: s.map(order) if s.name == "protein" else s
)
sumtab.to_csv(os.path.join(B, "results", "four_protein_omega.csv"), index=False)
print()
print(sumtab.to_string(index=False))

for gene in SETS:
    s = out[out.gene == gene]
    print(
        "%-6s omega %.2f  pN %.2f  pS %.2f   (ratio of FAS1-4 to FAS1-1)"
        % (
            gene,
            s.omega.iloc[3] / s.omega.iloc[0],
            s.pN.iloc[3] / s.pN.iloc[0],
            s.pS.iloc[3] / s.pS.iloc[0],
        )
    )
print()
print(out.to_string(index=False))
