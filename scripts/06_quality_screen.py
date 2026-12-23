#!/usr/bin/env python3
"""Screen codon alignments for local mismatches."""
import csv
import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq

WINDOW = 25
MISMATCH = 0.40
MIN_SEG = 10
CLOSE = 0.80

aln = {r.id: str(r.seq) for r in SeqIO.parse("../data/tgfbi_codon.fasta", "fasta")}
names = sorted(aln)
A = np.array([list(str(Seq(aln[n].replace("-", "N")).translate())) for n in names])
valid = (A != "X") & (A != "*")
n = len(names)

ident = np.zeros((n, n))
for i in range(n):
    for j in range(i + 1, n):
        m = valid[i] & valid[j]
        ident[i, j] = ident[j, i] = (A[i, m] == A[j, m]).mean() if m.sum() > 50 else np.nan
np.fill_diagonal(ident, np.nan)


def worst_window(i, j):
    """Largest mismatch fraction across windows of comparable sites."""
    idx = np.where(valid[i] & valid[j])[0]
    best = 0.0
    for s in range(0, len(idx) - WINDOW, WINDOW):
        sl = idx[s : s + WINDOW]
        best = max(best, float((A[i, sl] != A[j, sl]).mean()))
    return best


def bad_windows(i, j):
    """Find windows to mask in alignment coordinates."""
    out = []
    for s in range(0, A.shape[1] - WINDOW, WINDOW):
        a, b = A[i, s : s + WINDOW], A[j, s : s + WINDOW]
        m = (a != "X") & (b != "X")
        if m.sum() < MIN_SEG:
            continue
        if (a[m] != b[m]).mean() > MISMATCH:
            out.append(s // WINDOW)
    return out


qc, masked = [], {}
for i, sp in enumerate(names):
    j = int(np.nanargmax(ident[i]))
    idn, worst = round(float(ident[i, j]), 3), round(worst_window(i, j), 3)
    flag = idn > CLOSE and worst > MISMATCH
    qc.append(
        {
            "species": sp,
            "nearest": names[j],
            "id_nearest": idn,
            "max_window_mismatch": worst,
            "flag": flag,
        }
    )
    if flag:
        w = bad_windows(i, j)
        if w:
            masked[sp] = w

with open("../results/alignment_qc.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(qc[0]))
    w.writeheader()
    w.writerows(qc)

rebuilt = {}
for sp, seq in aln.items():
    s = list(seq)
    for w in masked.get(sp, []):
        s[w * WINDOW * 3 : (w + 1) * WINDOW * 3] = "-" * (WINDOW * 3)
    rebuilt[sp] = "".join(s)
shipped = {r.id: str(r.seq) for r in SeqIO.parse("../data/tgfbi_codon_masked.fasta", "fasta")}
differs = sorted(sp for sp in shipped if shipped[sp] != rebuilt[sp])

print(f"{len(names)} species, {A.shape[1]} codons")
print(f"flagged (identity > {CLOSE}, worst window > {MISMATCH:.0%}): {sum(r['flag'] for r in qc)}")
print(f"masked: {sum(len(v) for v in masked.values())} windows in {len(masked)} species")
for sp in sorted(masked):
    spans = ";".join(f"{w * WINDOW + 1}-{(w + 1) * WINDOW}" for w in masked[sp])
    print(f"   {sp:28s} {spans}")
import json as _json

_P = {
    k: v
    for k, v in _json.load(open("../data/codon_partitions.json"))["partitions"].items()
    if k != "core_611_633"
}
_P = {k: ((lo + 2) // 3, hi // 3) for k, (lo, hi) in _P.items()}  # Convert nucleotide bounds to codon numbers.
_hits, _outside = {}, 0
for sp, ws in masked.items():
    for w in ws:
        a_, b_ = w * WINDOW + 1, (w + 1) * WINDOW
        touched = [k for k, (lo, hi) in _P.items() if not (b_ < lo or a_ > hi)]
        if touched:
            for k in touched:
                _hits[k] = _hits.get(k, 0) + 1
        else:
            _outside += 1
_tot = sum(len(v) for v in masked.values())
print(
    f"of those {_tot} windows, {_outside} lie entirely outside all five analysed "
    f"partitions (before codon {min(v[0] for v in _P.values())} or after "
    f"{max(v[1] for v in _P.values())});"
)
print("   windows touching a partition: " + ", ".join(f"{k} {_hits[k]}" for k in _P if k in _hits))
print(
    f"rebuilt masked alignment identical to the one used for the fits: {not differs}"
    + (f" - differs for {differs}" if differs else "")
)
print("wrote results/alignment_qc.csv")
