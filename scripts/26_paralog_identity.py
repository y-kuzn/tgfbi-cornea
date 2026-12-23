#!/usr/bin/env python3
"""Measure per-domain identity to human sequences."""
import csv, os
import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq

os.chdir(os.path.dirname(os.path.abspath(__file__)))
PARTITIONS = "../hpc_outputs_matched/partitions"
DOMAINS = ["EMI-CROPT", "FAS1-1", "FAS1-2", "FAS1-3", "FAS1-4"]
HUMAN = "homo_sapiens"


def identity_to_human(path):
    """Average identity to the human residue across alignment columns."""
    records = list(SeqIO.parse(path, "fasta"))
    translated = {r.id: str(Seq(str(r.seq).upper()).translate()) for r in records}
    human = next(v for k, v in translated.items() if HUMAN in k.lower())
    columns = []
    for j, residue in enumerate(human):
        if residue == "-":
            continue
        column = [s[j] for s in translated.values() if j < len(s) and s[j] != "-"]
        if column:
            columns.append(column.count(residue) / len(column))
    return float(np.mean(columns)), len(records)


rows = []
print(f"{'domain':11s} {'TGFBI':>7s} {'POSTN':>7s} {'species':>8s}")
for domain in DOMAINS:
    t, n_t = identity_to_human(f"{PARTITIONS}/tgfbi_{domain}.fasta")
    p, n_p = identity_to_human(f"{PARTITIONS}/postn_{domain}.fasta")
    assert n_t == n_p, f"{domain}: {n_t} against {n_p} species"
    rows.append({"domain": domain, "TGFBI": round(t, 3), "POSTN": round(p, 3), "n_species": n_t})
    print(f"{domain:11s} {t:7.3f} {p:7.3f} {n_t:8d}")

fas = [r for r in rows if r["domain"] != "EMI-CROPT"]
print(
    f"\nacross the four FAS1 domains identity falls by "
    f"{fas[0]['TGFBI'] - fas[-1]['TGFBI']:.3f} in TGFBI and "
    f"{fas[0]['POSTN'] - fas[-1]['POSTN']:.3f} in periostin"
)

with open("../results/paralog_identity_matched.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("wrote results/paralog_identity_matched.csv")
