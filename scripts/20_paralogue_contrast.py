"""Compare the two paralogues across FAS1 repeats."""

import os, csv
import numpy as np
from Bio import SeqIO, Align

os.chdir(os.path.dirname(os.path.abspath(__file__)))
KD = {
    "A": 1.8,
    "R": -4.5,
    "N": -3.5,
    "D": -3.5,
    "C": 2.5,
    "Q": -3.5,
    "E": -3.5,
    "G": -0.4,
    "H": -3.2,
    "I": 4.5,
    "L": 3.8,
    "K": -3.9,
    "M": 1.9,
    "F": 2.8,
    "P": -1.6,
    "S": -0.8,
    "T": -0.7,
    "W": -0.9,
    "Y": -1.3,
    "V": 4.2,
}
FIBRIL_CORE = (571, 588)  # MS fragment within the 9OEK modelled range (569–609).
AMYLOID = (611, 633)  # Peptide used in fibril studies.
MOTIF = (620, 624)
D4_START = 502

print("1. whole-gene constraint in gnomAD")
for row in csv.DictReader(open("../data/gnomad_gene_constraint.csv")):
    print(
        f"   {row['gene']:6s} missense o/e {row['oe_mis']} "
        f"[{row['oe_mis_lower']}-{row['oe_mis_upper']}]   LoF o/e {row['oe_lof']}"
    )

dom = {
    r.id: str(r.seq).replace("-", "") for r in SeqIO.parse("../data/fas1_domains.fasta", "fasta")
}
aligner = Align.PairwiseAligner(
    mode="global",
    open_gap_score=-11,
    extend_gap_score=-1,
    substitution_matrix=Align.substitution_matrices.load("BLOSUM62"),
)
pair = aligner.align(dom["TGFBI_human_D4"], dom["POSTN_human_D4"])[0]
cols, n = [], D4_START - 1
for ct, cp in zip(str(pair[0]), str(pair[1])):
    if ct != "-":
        n += 1
        cols.append((n, ct, cp))


def window(lo, hi):
    w = [(x, y) for p, x, y in cols if lo <= p <= hi]
    t = "".join(x for x, _ in w)
    q = "".join(y for _, y in w)
    return t, q, sum(1 for x, y in w if x == y) / len(w)


print("2. FAS1-4 sequence identity")
whole = sum(1 for _, x, y in cols if x == y) / len(cols)
print(f"   domain overall  {whole:.0%} identical")
rows = []
for name, (lo, hi) in [
    ("fibril core 571-588", FIBRIL_CORE),
    ("amyloid peptide 611-633", AMYLOID),
    ("ATNGV 620-624", MOTIF),
]:
    t, q, idn = window(lo, hi)
    kd_t = np.mean([KD[c] for c in t])
    kd_q = np.mean([KD[c] for c in q if c in KD])
    rows.append(
        {
            "segment": name,
            "tgfbi": t,
            "postn": q,
            "identity": round(idn, 3),
            "kd_tgfbi": round(kd_t, 2),
            "kd_postn": round(kd_q, 2),
        }
    )
    print(f"   {name:24s} {idn:4.0%}   {t}  /  {q}")

# The legacy "fibril core" label refers to the 18-residue MS fragment.
W = FIBRIL_CORE[1] - FIBRIL_CORE[0] + 1
ident = np.array(
    [sum(1 for _, x, y in cols[i : i + W] if x == y) / W for i in range(len(cols) - W + 1)]
)
start = np.array([cols[i][0] for i in range(len(cols) - W + 1)])
here = ident[np.where(start == FIBRIL_CORE[0])[0][0]]
print(
    f"   among all {len(ident)} windows of {W} residues the MS fragment ranks "
    f"{int((ident < here).sum()) + 1} from the bottom"
)
print(f"   (lowest window {ident.min():.0%} at {start[ident.argmin()]})")

_rng = np.random.default_rng(0)
_match = np.array([x == y for _, x, y in cols])
_kern = np.ones(W)
_core_idx = int(np.where(start == FIBRIL_CORE[0])[0][0])
_N = 20000
_null_min = np.empty(_N)
_null_core = np.empty(_N)
for _i in range(_N):
    _perm = _rng.permutation(_match)
    _conv = np.convolve(_perm, _kern, mode="valid") / W
    _null_min[_i] = _conv.min()
    _null_core[_i] = _conv[_core_idx]
_p_min = (_null_min <= ident.min()).mean()
_p_core = (_null_core <= here).mean()
print(
    f"   (a) lowest window: observed {ident.min():.3f} against a null of minima with "
    f"mean {_null_min.mean():.3f} (5-95% {np.percentile(_null_min, 5):.3f}-"
    f"{np.percentile(_null_min, 95):.3f}); p = {_p_min:.3f}"
)
print(
    f"   (b) MS fragment {FIBRIL_CORE[0]}-{FIBRIL_CORE[1]}: observed {here:.3f} against "
    f"its own null with mean {_null_core.mean():.3f} (5-95% "
    f"{np.percentile(_null_core, 5):.3f}-{np.percentile(_null_core, 95):.3f}); "
    f"p = {_p_core:.3f}"
)
with open("../results/paralogue_contrast_nulls.csv", "w", newline="") as fh:
    _w = csv.writer(fh)
    _w.writerow(["statistic", "observed", "null_mean", "null_p5", "null_p95", "p", "n_draws"])
    _w.writerow(
        [
            "lowest window of %d residues" % W,
            round(float(ident.min()), 4),
            round(float(_null_min.mean()), 4),
            round(float(np.percentile(_null_min, 5)), 4),
            round(float(np.percentile(_null_min, 95)), 4),
            round(float(_p_min), 4),
            _N,
        ]
    )
    _w.writerow(
        [
            "fibril core %d-%d" % FIBRIL_CORE,
            round(float(here), 4),
            round(float(_null_core.mean()), 4),
            round(float(np.percentile(_null_core, 5)), 4),
            round(float(np.percentile(_null_core, 95)), 4),
            round(float(_p_core), 4),
            _N,
        ]
    )

print("\n3. position of the fourth domain in the chain")
for row in csv.DictReader(open("../data/fas1_reference_proteins.csv")):
    if row["protein"] in ("TGFBI_human", "POSTN_human"):
        d4_end = int(eval(row["spans"])[-1][1])
        tail = int(row["length"]) - d4_end
        print(
            f"   {row['protein']:12s} length {row['length']:>4s}  fourth domain ends "
            f"{d4_end}  tail {tail}"
        )
        rows.append(
            {
                "segment": f"tail after D4 ({row['protein']})",
                "tgfbi": "",
                "postn": "",
                "identity": "",
                "kd_tgfbi": tail,
                "kd_postn": "",
            }
        )

print("4. Cysteine-free domains by position")
fam = {}
for rec in SeqIO.parse("../data/fas1_domains_expanded.fasta", "fasta"):
    idx = rec.id.rsplit("_D", 1)[-1]
    if idx.isdigit():
        fam.setdefault(int(idx), []).append(str(rec.seq).replace("-", "").count("C"))
total = sum(len(v) for v in fam.values())
print(f"   {total} domains, positions 1-{max(fam)}")
free = []
for i in sorted(fam):
    v = fam[i]
    pct = sum(1 for c in v if c == 0) / len(v)
    if i <= 4:
        free.append(pct)
    print(f"   position {i}: n = {len(v):3d}, cysteine-free {pct:4.0%}")
print(
    f"   across positions 1-4 the cysteine-free fraction spans "
    f"{min(free):.0%} to {max(free):.0%}"
)

print("5. Cysteine counts in matched orthologues")
from Bio.Seq import Seq

print(f"   {'partition':16s} {'n':>4s} {'with >=1 Cys':>13s} {'mean Cys':>9s}")
cys_matched = []
for d in ("FAS1-1", "FAS1-2", "FAS1-3", "FAS1-4"):
    for prot in ("tgfbi", "postn"):
        recs = list(SeqIO.parse(f"../hpc_outputs_matched/partitions/{prot}_{d}.fasta", "fasta"))
        counts = [
            str(Seq(str(r.seq).upper().replace("-", "")).translate()).count("C") for r in recs
        ]
        cys_matched.append(
            {
                "partition": f"{prot}_{d}",
                "n_species": len(recs),
                "species_with_cys": sum(1 for c in counts if c > 0),
                "mean_cys": round(sum(counts) / len(counts), 2),
            }
        )
        print(
            f"   {prot}_{d:10s} {len(recs):4d} {cys_matched[-1]['species_with_cys']:13d} "
            f"{cys_matched[-1]['mean_cys']:9.2f}"
        )

with open("../results/cysteines_matched_species.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(cys_matched[0]))
    w.writeheader()
    w.writerows(cys_matched)
print("   wrote results/cysteines_matched_species.csv")

with open("../results/paralogue_contrast.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("\nwrote results/paralogue_contrast.csv")
