#!/usr/bin/env python3
"""Scan outgroup proteins for ATNGV."""
import csv
import re

from Bio import Align, SeqIO

PROTEINS = "../data/outgroup_proteins.fasta"
SEEDFILE = "../data/fas1_domains.fasta"
MIN_SCORE = 45
MOTIF = "ATNGV"

loc = Align.PairwiseAligner(scoring="blastp", mode="local")
glo = Align.PairwiseAligner(scoring="blastp", mode="global")
SEEDS = {
    r.id: str(r.seq).replace("-", "")
    for r in SeqIO.parse(SEEDFILE, "fasta")
    if r.id.startswith(("TGFBI_human", "POSTN_human"))
}
assert len(SEEDS) == 8, f"expected eight seeds, got {len(SEEDS)}"

SKIPPED = []


def find_domains(prot, min_score=MIN_SCORE, max_dom=8):
    s, hits = list(prot.upper()), []
    for _ in range(max_dom):
        best, cur = None, "".join(s)
        for sd in SEEDS.values():
            try:
                a = loc.align(cur, sd)[0]
            except Exception:
                SKIPPED.append((prot[:12], sd[:12]))
                continue
            if best is None or a.score > best[0]:
                best = (a.score, a.aligned[0])
        if best is None or best[0] < min_score:
            break
        st, en = int(best[1][0][0]), int(best[1][-1][-1])
        hits.append((st, en))
        for i in range(st, en):
            s[i] = "X"
    return sorted(hits)


prots = {r.id: str(r.seq) for r in SeqIO.parse(PROTEINS, "fasta")}
scan, motif_rows = [], []
for pid, seq in prots.items():
    species = pid.split("|")[0]
    if not (300 <= len(seq) <= 1400):
        scan.append(
            {
                "id": pid,
                "species": species,
                "aa": len(seq),
                "n_dom": "",
                "span": "",
                "note": "length outside 300-1400",
            }
        )
        continue
    h = find_domains(seq)
    scan.append(
        {
            "id": pid,
            "species": species,
            "aa": len(seq),
            "n_dom": len(h),
            "span": f"{h[0][0] + 1}-{h[-1][1]}" if h else "",
            "note": "",
        }
    )
    if len(h) != 4:
        continue
    pos = [m.start() for m in re.finditer(MOTIF, seq)]
    where = [
        next((f"D{i + 1}" for i, (st, en) in enumerate(h) if st <= p < en), "outside") for p in pos
    ]
    motif_rows.append(
        {"id": pid, "species": species, "n_ATNGV": len(pos), "domains": ",".join(where) or "-"}
    )

for name, data in [("outgroup_domain_scan", scan), ("outgroup_motif_scan", motif_rows)]:
    with open(f"../results/{name}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)

four = [r for r in scan if r["n_dom"] == 4]
print(
    f"{len(prots)} proteins, {len(four)} four-domain tandems in "
    f"{len({r['species'] for r in four})} species\n"
)
for sp in sorted({r["species"] for r in four}):
    print(f"   {sp:32s} {sum(1 for r in four if r['species'] == sp):2d}")

print(f"\n{MOTIF} copies per tandem and the domains holding them\n")
for r in sorted(motif_rows, key=lambda r: (-r["n_ATNGV"], r["species"])):
    print(f"   {r['id']:42s} x{r['n_ATNGV']}  {r['domains']}")

triple = [r for r in motif_rows if r["n_ATNGV"] == 3]
print(f"\n{len(triple)} tandems carry it three times, all in domains 1, 2 and 4:")
for r in triple:
    print(f"   {r['species']}")
assert triple and all(
    set(r["domains"].split(",")) == {"D1", "D2", "D4"} for r in triple
), "the D1/D2/D4 arrangement did not reproduce"
assert {r["species"] for r in triple} <= {
    "Ptychodera_flava",
    "Saccoglossus_kowalevskii",
}, "unexpected species carries the triple arrangement"
print("See script 49 for alignment-based motif calls.")
print("wrote results/outgroup_domain_scan.csv and results/outgroup_motif_scan.csv")

if SKIPPED:
    print(
        f"\n{len(SKIPPED)} seed alignments were skipped because the aligner refused "
        f"the sequence; affected proteins: {len({p for p, _ in SKIPPED})}"
    )
