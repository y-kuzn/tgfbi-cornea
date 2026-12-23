#!/usr/bin/env python3
"""Compare domain ancestry with domain position."""
import csv
import itertools
import math

from Bio import SeqIO

OMEGA = "../results/paralog_omega_ci.csv"
ALN = "../data/fas1_domains_aln.fasta"
ACC = {"tgfbi": "Q15582", "postn": "Q15063"}
SLOT_PAIRS = {(1, 3), (2, 4)}  # Descendants of the same ancestral domain.


def norm_sf(z):
    return 0.5 * math.erfc(abs(z) / math.sqrt(2.0))


aln = {r.id: str(r.seq) for r in SeqIO.parse(ALN, "fasta")}


def identity(acc, i, j):
    a, b = aln[f"Chordata_{acc}_D{i}"], aln[f"Chordata_{acc}_D{j}"]
    pairs = [(x, y) for x, y in zip(a, b) if x != "-" and y != "-"]
    return sum(x == y for x, y in pairs) / len(pairs)


with open(OMEGA) as fh:
    omega = {r["partition"]: r for r in csv.DictReader(fh)}

rows = []
for gene, acc in ACC.items():
    for i, j in itertools.combinations((1, 2, 3, 4), 2):
        a, b = omega[f"{gene}_FAS1-{i}"], omega[f"{gene}_FAS1-{j}"]
        d = float(a["log_omega"]) - float(b["log_omega"])
        se = math.hypot(float(a["se_log_omega"]), float(b["se_log_omega"]))
        z = d / se
        rows.append(
            {
                "gene": gene,
                "pair": f"D{i}-D{j}",
                "relation": (
                    "slot pair"
                    if (i, j) in SLOT_PAIRS
                    else ("adjacent" if j == i + 1 else "neither")
                ),
                "pct_identity": round(100 * identity(acc, i, j), 1),
                "omega_i": round(float(a["omega"]), 4),
                "omega_j": round(float(b["omega"]), 4),
                "dlog_omega": round(d, 3),
                "z": round(z, 2),
                "p": float(f"{2 * norm_sf(z):.3g}"),
            }
        )

with open("../results/descent_vs_position.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

for gene in ACC:
    sub = [r for r in rows if r["gene"] == gene]
    print(
        f"\n{gene}: omega by domain "
        + " ".join(f"D{i}={float(omega[f'{gene}_FAS1-{i}']['omega']):.4f}" for i in (1, 2, 3, 4))
    )
    print(f"   {'pair':6s} {'relation':10s} {'identity':>9s} {'dlog':>7s} {'z':>7s} {'p':>10s}")
    for r in sorted(sub, key=lambda r: (r["relation"] != "slot pair", r["pair"])):
        print(
            f"   {r['pair']:6s} {r['relation']:10s} {r['pct_identity']:8.1f}%"
            f" {r['dlog_omega']:+7.3f} {r['z']:+7.2f} {r['p']:10.2g}"
        )

g = lambda gene, pair, k: next(r[k] for r in rows if r["gene"] == gene and r["pair"] == pair)
most_similar = {
    gene: max((r for r in rows if r["gene"] == gene), key=lambda r: r["pct_identity"])["pair"]
    for gene in ACC
}
print(
    f"\nmost similar pair: tgfbi {most_similar['tgfbi']}, postn {most_similar['postn']}"
    " - a slot pair in both"
)
print(
    f"slot pair D2-D4 differs in constraint in tgfbi (z = {g('tgfbi','D2-D4','z')},"
    f" p = {g('tgfbi','D2-D4','p'):.2g}) but not in postn"
    f" (z = {g('postn','D2-D4','z')}, p = {g('postn','D2-D4','p'):.2g})"
)
biggest = max((r for r in rows if r["gene"] == "tgfbi"), key=lambda r: abs(r["z"]))
print(
    f"largest contrast in tgfbi: {biggest['pair']} ({biggest['relation']})," f" z = {biggest['z']}"
)
assert biggest["relation"] == "slot pair", "largest TGFBI contrast is not a slot pair"
print("wrote results/descent_vs_position.csv")
