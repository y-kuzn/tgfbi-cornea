#!/usr/bin/env python3
"""Compare sequence entropy with residue RSA in FAS1-4."""

import csv
import math
from collections import Counter
from pathlib import Path

import numpy as np
from Bio import SeqIO
from Bio.PDB import MMCIFParser, ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1 as AA
from window_rsa import TIEN

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"


def main():
    aligned = SeqIO.to_dict(SeqIO.parse(DATA / "tgfbi_linsi.fasta", "fasta"))
    human = str(aligned["Homo_sapiens_Q15582"].seq)
    columns = [i for i, c in enumerate(human) if c != "-"]
    if len(columns) != 683 or len(aligned) != 126:
        raise ValueError("Check the human reference and the orthologue set")
    ch = MMCIFParser(QUIET=True).get_structure("5NV6", str(DATA / "5NV6.cif"))[0]["A"]
    for r in list(ch):
        if r.id[0] != " " or r.resname not in AA:
            ch.detach_child(r.id)
    ShrakeRupley().compute(ch, level="R")
    rows = {}
    for p in range(502, 633):
        col = columns[p - 1]
        if AA[ch[p].resname] != human[col]:
            raise ValueError(f"Coordinate and alignment mismatch at {p}")
        counts = Counter(str(record.seq[col]) for record in aligned.values())
        gaps = counts.pop("-", 0)
        n = sum(counts.values())
        h = -math.fsum((v / n) * math.log2(v / n) for v in counts.values())
        rsa = ch[p].sasa / TIEN[human[col]]
        composition = " ".join(f"{a}:{v}" for a, v in sorted(counts.items()))
        rows[p] = dict(
            pos=p,
            residue=human[col],
            rsa=rsa,
            entropy_bits=abs(h),
            n_sequences=n,
            gaps=gaps,
            counts=composition,
        )
    if rows[622]["rsa"] != 0 or rows[505]["rsa"] != 0:
        raise ValueError("Review N622 and V505 burial in 5NV6 chain A")
    if rows[622]["counts"] != "D:1 N:124 P:1" or rows[505]["counts"] != "D:1 I:17 L:3 V:105":
        raise ValueError("Review the residue counts at N622 and V505")
    corr = np.corrcoef(
        [r["rsa"] for r in rows.values()], [r["entropy_bits"] for r in rows.values()]
    )[0, 1]
    print(
        f"FAS1-4: {len(rows)} sites, {sum(r['rsa'] == 0 for r in rows.values())} at zero RSA, "
        f"descriptive Pearson r = {corr:.6f}"
    )
    RESULTS.mkdir(exist_ok=True)
    x = np.array([r["rsa"] for r in rows.values()])
    y = np.array([r["entropy_bits"] for r in rows.values()])
    slope, intercept = np.polyfit(x, y, 1)
    expected = slope * x + intercept
    residual = y - expected
    z = residual / residual.std(ddof=2)
    # Rank residuals within FAS1-4.
    rank = np.argsort(np.argsort(z)) + 1
    with (RESULTS / "entropy_residuals.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pos", "residue", "expected_entropy", "residual", "z", "percentile"])
        for i, r in enumerate(rows.values()):
            w.writerow(
                [
                    r["pos"],
                    r["residue"],
                    round(expected[i], 4),
                    round(residual[i], 4),
                    round(z[i], 4),
                    round(100 * rank[i] / len(rows)),
                ]
            )
    with (RESULTS / "stitch_conservation_vs_burial.csv").open(
        "w", newline="", encoding="utf-8"
    ) as fh:
        writer = csv.DictWriter(fh, fieldnames=rows[502].keys())
        writer.writeheader()
        for row in rows.values():
            writer.writerow({k: round(v, 8) if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    main()
