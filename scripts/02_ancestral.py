#!/usr/bin/env python3
"""Read ancestral states at six vertebrate nodes."""
import csv, gzip, os, re
from io import StringIO
from Bio import Phylo, SeqIO

OUT = "../hpc_outputs"
DOMAINS = {
    "EMI/CROPT": (43, 102),
    "FAS1-1": (103, 236),
    "FAS1-2": (240, 371),
    "FAS1-3": (375, 498),
    "FAS1-4": (502, 632),
}
OUTGROUP = "Callorhinchus_milii_A0A4W3HCF1"

recs = {r.id: str(r.seq) for r in SeqIO.parse("../data/tgfbi_linsi.fasta", "fasta")}
human = recs[next(k for k in recs if k.startswith("Homo"))]
col, p = {}, 0
for i, c in enumerate(human, 1):
    if c != "-":
        p += 1
        col[p] = i
site2pos = {v: k for k, v in col.items()}
seq = human.replace("-", "")

iq = open(f"{OUT}/tgfbi_asr.iqtree", encoding="utf-8", errors="replace").read()
nw = re.search(r"Tree in newick format:\s*\n+\s*(\(.+?;)", iq, re.S).group(1).replace("\n", "")
tree = Phylo.read(StringIO(nw), "newick")
tree.root_with_outgroup(OUTGROUP)
tips = [t.name for t in tree.get_terminals()]


def mrca_name(members):
    present = [
        t
        for t in tips
        if t.split("_")[0] + " " + t.split("_")[1] in members
        or "_".join(t.split("_")[:2]).lower() in members
    ]
    return tree.common_ancestor(present).name if len(present) > 1 else None


def read_state(node):
    out = {}
    _sp = f"{OUT}/tgfbi_asr.state"
    _open = (
        (lambda: gzip.open(_sp + ".gz", "rt", encoding="utf-8"))
        if os.path.exists(_sp + ".gz")
        else (lambda: open(_sp, encoding="utf-8"))
    )
    with _open() as fh:
        hdr = None
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if hdr is None:
                hdr = f
                continue
            if f[0] == node and int(f[1]) in site2pos:
                out[site2pos[int(f[1])]] = (f[2], max(float(x) for x in f[3:]))
    return out


CLADES = {
    "Euteleostomi": ("Homo_sapiens", "Danio_rerio"),
    "Tetrapoda": ("Homo_sapiens", "Xenopus_laevis"),
    "Amniota": ("Homo_sapiens", "Gallus_gallus", "Anolis_carolinensis"),
    "Mammalia": ("Homo_sapiens", "Ornithorhynchus_anatinus", "Monodelphis_domestica"),
    "Eutheria": ("Homo_sapiens", "Loxodonta_africana", "Erinaceus_europaeus", "Mus_musculus"),
    "Primates": ("Homo_sapiens", "Microcebus_murinus", "Callithrix_jacchus"),
}

node_of = {}
for clade, anchors in CLADES.items():
    members = [next(t for t in tips if t.startswith(a)) for a in anchors]
    node_of[clade] = tree.common_ancestor(*members).name
    print(f"{clade:14s} -> {node_of[clade]}")

rows = []
for clade, nd in node_of.items():
    S = read_state(nd)
    if not S:
        print(f"{nd}: not in .state")
        continue
    for dn, (lo, hi) in DOMAINS.items():
        s = "".join(S[i][0] for i in range(lo, hi + 1) if i in S)
        low = sum(1 for i in range(lo, hi + 1) if i in S and S[i][1] < 0.9)
        art = []
        for i in range(lo, hi + 1):
            if i in S and S[i][1] > 0.9:
                v = [recs[k][col[i] - 1] for k in recs]
                if v.count(S[i][0]) / len(v) < 0.15:
                    art.append(f"{i}{S[i][0]}")
        rows.append(
            {
                "node": clade,
                "iqtree_node": nd,
                "domain": dn,
                "length": len(s),
                "n_cys": s.count("C"),
                "ident_human": round(
                    sum(a == b for a, b in zip(s, seq[lo - 1 : hi])) / (hi - lo + 1), 3
                ),
                "low_pp": low,
                "flagged": ",".join(art) or "none",
                "sequence": s,
            }
        )
with open("../results/ancestral_domains.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
for r in rows:
    if r["domain"] == "FAS1-4":
        print(
            f"{r['node']:8s} FAS1-4 identity {r['ident_human']} low-pp {r['low_pp']:2d} "
            f"cys {r['n_cys']} flagged {r['flagged']}"
        )
with open("../results/ancestral_fas14_ladder.fasta", "w") as fh:
    for r in rows:
        if r["domain"] != "FAS1-4":
            continue
        fh.write(
            f">anc_{r['node']}_FAS1-4_502-632 iqtree_node={r['iqtree_node']} "
            f"ident_human={r['ident_human']} lowpp={r['low_pp']} "
            f"flagged={r['flagged']}\n{r['sequence']}\n"
        )
    fh.write(f">human_FAS1-4_502-632\n{seq[501:632]}\n")
_tot = sum(r["length"] for r in rows)
_low = sum(r["low_pp"] for r in rows)
_flags = [a for r in rows if r["flagged"] != "none" for a in r["flagged"].split(",")]
_f4 = [
    a
    for r in rows
    if r["domain"] == "FAS1-4" and r["flagged"] != "none"
    for a in r["flagged"].split(",")
]
print(
    f"\nartefact screen over all five domains at all six nodes: {_tot} node-positions, "
    f"{_tot - _low} of them resolved at pp > 0.9"
)
print(
    f"  {len(_flags)} node-states flagged, {len(set(_flags))} of them distinct; "
    f"{len(_f4)} fall in FAS1-4 ({', '.join(sorted(_f4))})"
)

print("wrote results/ancestral_fas14_ladder.fasta")
print("wrote results/ancestral_domains.csv")
