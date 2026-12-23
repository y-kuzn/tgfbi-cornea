#!/usr/bin/env python3
"""Compare TGFBI and POSTN by domain."""
from Bio import SeqIO, Align

dom = {r.id: str(r.seq) for r in SeqIO.parse("../data/fas1_domains_expanded.fasta", "fasta")}
al = Align.PairwiseAligner(
    mode="global", open_gap_score=-11, extend_gap_score=-1, match_score=2, mismatch_score=-1
)


def ident(a, b):
    x = al.align(a, b)[0]
    s, t = str(x[0]), str(x[1])
    pairs = [(u, v) for u, v in zip(s, t) if u != "-" and v != "-"]
    return sum(u == v for u, v in pairs) / len(pairs), s, t


print("Domain   Identity (Q15582/Q15063)")
for d in ("D1", "D2", "D3", "D4"):
    t = dom[f"Chordata_Q15582_{d}"]
    p = dom[f"Chordata_Q15063_{d}"]
    print(f"FAS1-{d[1]}   {ident(t, p)[0]:.3f}")

t4, p4 = dom["Chordata_Q15582_D4"], dom["Chordata_Q15063_D4"]
_, s, q = ident(t4, p4)
core = "EPVAEPDIMATNGVVHVITNVLQ"
i0 = s.replace("-", "").find(core)
k, cols = 0, []
for x, ch in enumerate(s):
    if ch != "-":
        if i0 <= k < i0 + len(core):
            cols.append(x)
        k += 1
rt = "".join(s[c] for c in cols)
rp = "".join(q[c] for c in cols)
same = [a == b for a, b in zip(rt, rp)]
m0 = core.find("MATNGV")
print(f"\nTGFBI    611-633 {rt}")
print(f"periostin        {rp}")
print(
    f"identity: whole region {sum(same)/len(same):.3f} | "
    f"MATNGV {sum(same[m0:m0+6])/6:.3f} ({rt[m0:m0+6]} vs {rp[m0:m0+6]}) | "
    f"flanks {sum(x for i,x in enumerate(same) if not m0<=i<m0+6)/(len(same)-6):.3f}"
)
