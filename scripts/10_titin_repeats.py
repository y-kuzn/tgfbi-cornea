#!/usr/bin/env python3
"""Compare repeat divergence with titin."""
import csv, json, os, random, re, statistics, sys, urllib.request
from Bio import SeqIO, Align

OUT = "../results"
BOUNDS = "../data/titin_ig_domains.json"
DOMS = "../data/fas1_domains.fasta"
SEQF = "../data/titin_Q8WZ42.fasta"
URL = "https://rest.uniprot.org/uniprotkb/Q8WZ42.fasta"
SAMPLE = 400
SEED = 0

aligner = Align.PairwiseAligner(scoring="blastp", mode="global")
STANDARD = set("ACDEFGHIKLMNPQRSTVWY")


def identity(a, b):
    a = "".join(c for c in a.upper() if c in STANDARD)
    b = "".join(c for c in b.upper() if c in STANDARD)
    aln = aligner.align(a, b)[0]
    top, bottom = str(aln[0]), str(aln[1])
    return sum(1 for x, y in zip(top, bottom) if x == y and x != "-") / len(top)


meta = json.load(open(BOUNDS))


def download():
    with urllib.request.urlopen(URL, timeout=120) as fh:
        return "".join(fh.read().decode().splitlines()[1:])


if not os.path.exists(SEQF):
    raise SystemExit(
        f"{SEQF} is missing. It ships with the bundle; restore it, or recreate it with\n"
        f"    curl -o {SEQF} {URL}\n"
        "This script does not fetch at run time, so that a network outage cannot\n"
        "silently change or suppress the result."
    )
seq = "".join(l.strip() for l in open(SEQF) if not l.startswith(">"))

if "--refetch" in sys.argv:
    live = download()
    if live == seq:
        print(f"--refetch: UniProt {meta['uniprot']} unchanged, {len(seq)} residues")
    else:
        print(
            f"--refetch: DRIFT - UniProt now returns {len(live)} residues against "
            f"{len(seq)} shipped; the shipped copy was NOT overwritten"
        )

assert (
    len(seq) == meta["protein_length"]
), f"shipped sequence has {len(seq)} residues, expected {meta['protein_length']} - wrong entry?"

dom = [seq[d["start"] - 1 : d["end"]] for d in meta["domains"]]
print(f"titin {meta['uniprot']}: {len(seq)} residues, {len(dom)} {meta['name']} domains")

adjacent = [identity(dom[i], dom[i + 1]) for i in range(len(dom) - 1)]
rng = random.Random(SEED)
pairs = [(i, j) for i in range(len(dom)) for j in range(i + 2, len(dom))]
nonadj = [identity(dom[i], dom[j]) for i, j in rng.sample(pairs, min(SAMPLE, len(pairs)))]

fas = {}
for rec in SeqIO.parse(DOMS, "fasta"):
    m = re.match(r"(.+)_D(\d)$", rec.id)
    if m:
        fas.setdefault(m.group(1), {})[int(m.group(2))] = str(rec.seq)

rows = [
    {
        "set": "titin adjacent",
        "n": len(adjacent),
        "median": round(statistics.median(adjacent), 3),
        "max": round(max(adjacent), 3),
    },
    {
        "set": "titin non-adjacent",
        "n": len(nonadj),
        "median": round(statistics.median(nonadj), 3),
        "max": round(max(nonadj), 3),
    },
]
for name in ("TGFBI_human", "POSTN_human"):
    d = fas.get(name)
    if not d:
        continue
    adj = [identity(d[i], d[i + 1]) for i in (1, 2, 3)]
    non = [identity(d[1], d[3]), identity(d[1], d[4]), identity(d[2], d[4])]
    rows += [
        {
            "set": f"{name} adjacent",
            "n": len(adj),
            "median": round(statistics.median(adj), 3),
            "max": round(max(adj), 3),
        },
        {
            "set": f"{name} non-adjacent",
            "n": len(non),
            "median": round(statistics.median(non), 3),
            "max": round(max(non), 3),
        },
    ]

os.makedirs(OUT, exist_ok=True)
with open(f"{OUT}/titin_vs_tgfbi_repeats.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print(f"  {r['set']:24s} n={r['n']:4d}  median {r['median']:.3f}  max {r['max']:.3f}")
print("\nwrote titin_vs_tgfbi_repeats.csv")
