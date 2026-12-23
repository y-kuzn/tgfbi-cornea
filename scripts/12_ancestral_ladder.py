#!/usr/bin/env python3
"""Extract ancestral states around ATNGV."""
import csv, gzip, os
from Bio import SeqIO

LADDER = "../results/ancestral_fas14_ladder.fasta"  # From script 02.
STATE = "../hpc_outputs/tgfbi_asr.state.gz"
ALIGN = "../data/tgfbi_linsi.fasta"
ALN, _k = {}, None
for _ln in open(ALIGN, encoding="utf-8"):
    _ln = _ln.strip()
    if _ln.startswith(">"):
        _k = _ln[1:].split()[0]
        ALN[_k] = []
    elif _ln:
        ALN[_k].append(_ln)
ALN = {a: "".join(b) for a, b in ALN.items()}
OUT = "../results"
START, END = 611, 632  # The reconstruction ends at residue 632.
MOTIF = (620, 624)
ORDER = ["Euteleostomi", "Tetrapoda", "Amniota", "Mammalia", "Eutheria", "Primates"]

recs = {r.id: str(r.seq) for r in SeqIO.parse(LADDER, "fasta")}
DESC = {r.id: r.description for r in SeqIO.parse(LADDER, "fasta")}
seg = lambda s: s[START - 502 : END - 502 + 1]

human = next(seg(v) for k, v in recs.items() if k.startswith("human"))
assert len(human) == END - START + 1

NODE_ID = {}
for k, d in DESC.items():
    if k.startswith("anc_"):
        tags = dict(kv.split("=", 1) for kv in d.split() if "=" in kv)
        NODE_ID[k.split("_")[1]] = tags["iqtree_node"]

human_aln = next(v for k, v in ALN.items() if "Homo" in k)
pos_to_col, _i = {}, 0
for _c, _ch in enumerate(human_aln, 1):
    if _ch != "-":
        _i += 1
        pos_to_col[_i] = _c
want = {pos_to_col[q]: q for q in range(START, END + 1)}

pp = {}
with gzip.open(STATE, "rt") as fh:
    head = None
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if head is None:
            head = f
            i_node, i_site = head.index("Node"), head.index("Site")
            i_prob = [j for j, h in enumerate(head) if h.startswith("p_")]
            aa_of = {j: head[j][2:] for j in i_prob}
            continue
        site = int(f[i_site])
        if site in want and f[i_node] in NODE_ID.values():
            d = {aa_of[j]: float(f[j]) for j in i_prob}
            pp[(f[i_node], want[site])] = d

rows = []
for node in ORDER:
    key = next(k for k in recs if k.startswith(f"anc_{node}"))
    s = seg(recs[key])
    nid = NODE_ID[node]
    diffs = [START + i for i, (a, b) in enumerate(zip(s, human)) if a != b]
    support = [
        max(pp[(nid, q)].values()) if (nid, q) in pp else float("nan")
        for q in range(START, END + 1)
    ]
    rows.append(
        {
            "node": node,
            "seq": s,
            "n_diff_from_human": len(diffs),
            "diff_positions": " ".join(map(str, diffs)),
            "pp": " ".join(f"{v:.3f}" for v in support),
            "n_below_0.9": sum(v < 0.9 for v in support),
            "p_human_residue_at_616": round(pp[(nid, 616)].get(human[616 - START], 0.0), 4),
        }
    )
rows.append(
    {
        "node": "human",
        "seq": human,
        "n_diff_from_human": 0,
        "diff_positions": "",
        "pp": "",
        "n_below_0.9": 0,
        "p_human_residue_at_616": 1.0,
    }
)

os.makedirs(OUT, exist_ok=True)
with open(f"{OUT}/fas14_ancestral_ladder.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

print(f"segment {START}-{END}, human: {human}")
for r in rows:
    print(f"  {r['node']:15s} {r['seq']}  {r['n_diff_from_human']} diff")

motif = {r["node"]: r["seq"][MOTIF[0] - START : MOTIF[1] - START + 1] for r in rows}
print(f"\nmotif {MOTIF[0]}-{MOTIF[1]} at every node: {set(motif.values())}")
assert len(set(motif.values())) == 1, "the motif is not constant - check the reconstruction"

col616 = {r["node"]: r["seq"][616 - START] for r in rows}
print(f"position 616: {col616}")
print(
    "  posterior on the human residue at 616, per node: "
    + ", ".join(
        f"{r['node']} {r['p_human_residue_at_616']:.4f}" for r in rows if r["node"] != "human"
    )
)
print(
    "  cells below posterior 0.9: "
    + ", ".join(f"{r['node']} {r['n_below_0.9']}/22" for r in rows if r["node"] != "human")
)
print(
    f"  ancestors carrying the human residue "
    f"{human[616 - START]}: {sum(1 for n, c in col616.items() if n != 'human' and c == human[616 - START])} of {len(ORDER)}"
)
print("wrote fas14_ancestral_ladder.csv")
