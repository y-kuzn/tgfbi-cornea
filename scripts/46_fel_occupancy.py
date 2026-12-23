#!/usr/bin/env python3
"""Repeat FEL comparisons at two occupancy cutoffs."""

import pandas as pd
from Bio import SeqIO
from scipy.stats import fisher_exact

PARTDIR = "../hpc_outputs_matched/partitions"
SITES = "../results/fel_matched_sites.csv"
PARTS = ["EMI-CROPT", "FAS1-1", "FAS1-2", "FAS1-3", "FAS1-4"]
GENES = ["tgfbi", "postn"]
THRESHOLDS = [0.0, 0.5, 0.8]
GAPCHARS = set("-?Nn")


def occupancy(path):
    """Fraction of unambiguous codons at each aligned site."""
    seqs = [str(r.seq).upper() for r in SeqIO.parse(path, "fasta")]
    n, L = len(seqs), len(seqs[0])
    assert L % 3 == 0, f"{path}: length {L} is not a multiple of three"
    assert all(len(s) == L for s in seqs), f"{path}: ragged alignment"
    occ = []
    for c in range(L // 3):
        k = sum(1 for s in seqs if not (set(s[3 * c : 3 * c + 3]) & GAPCHARS))
        occ.append(k / n)
    return occ, n


sites = pd.read_csv(SITES)
rows, occmap = [], {}
for gene in GENES:
    for part in PARTS:
        occ, n = occupancy(f"{PARTDIR}/{gene}_{part}.fasta")
        for i, v in enumerate(occ, start=1):
            occmap[(gene, part, i)] = v
        s = pd.Series(occ)
        rows.append(
            {
                "gene": gene,
                "partition": part,
                "n_species": n,
                "n_codons": len(occ),
                "mean_occupancy": round(s.mean(), 4),
                "p10_occupancy": round(s.quantile(0.10), 4),
                "min_occupancy": round(s.min(), 4),
                "n_below_0.5": int((s < 0.5).sum()),
                "n_below_0.8": int((s < 0.8).sum()),
            }
        )

occ_summary = pd.DataFrame(rows)
sites["occupancy"] = [occmap[(g, d, s)] for g, d, s in zip(sites.gene, sites.domain, sites.site)]

tests = []
for thr in THRESHOLDS:
    sub = sites[sites.occupancy >= thr] if thr > 0 else sites
    for part in PARTS:
        a = sub[(sub.gene == "tgfbi") & (sub.domain == part)]
        b = sub[(sub.gene == "postn") & (sub.domain == part)]
        ta, na = int(a.purifying.sum()), len(a)
        tb, nb = int(b.purifying.sum()), len(b)
        orv, p = fisher_exact([[ta, na - ta], [tb, nb - tb]])
        tests.append(
            {
                "threshold": thr,
                "partition": part,
                "tgfbi_purifying": ta,
                "tgfbi_sites": na,
                "tgfbi_frac": round(ta / na, 4),
                "postn_purifying": tb,
                "postn_sites": nb,
                "postn_frac": round(tb / nb, 4),
                "odds_ratio": round(orv, 4),
                "p_fisher": p,
            }
        )
tests = pd.DataFrame(tests)

occ_summary.to_csv("../results/fel_occupancy_summary.csv", index=False)
tests.to_csv("../results/fel_occupancy.csv", index=False)

print("occupancy of the codon columns handed to FEL\n")
print(occ_summary.to_string(index=False))
print("\nfraction of columns FEL calls purifying, by occupancy filter\n")
for thr in THRESHOLDS:
    t = tests[tests.threshold == thr]
    label = "as shipped (no filter)" if thr == 0 else f"occupancy >= {thr:.1f}"
    print(f"   {label}")
    for _, r in t.iterrows():
        print(
            f"      {r.partition:10s} tgfbi {r.tgfbi_purifying:3d}/{r.tgfbi_sites:3d} "
            f"({r.tgfbi_frac:.3f})  postn {r.postn_purifying:3d}/{r.postn_sites:3d} "
            f"({r.postn_frac:.3f})  OR {r.odds_ratio:5.2f}  p = {r.p_fisher:.3g}"
        )
    print()

worst = occ_summary.sort_values("n_below_0.5", ascending=False).iloc[0]
print(
    f"gappiest partition: {worst.gene} {worst.partition}, "
    f"{worst['n_below_0.5']} of {worst.n_codons} columns below 50% occupancy"
)
print("wrote results/fel_occupancy_summary.csv and results/fel_occupancy.csv")
