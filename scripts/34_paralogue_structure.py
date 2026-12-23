#!/usr/bin/env python3
"""Compare burial and window RSA in both paralogues."""
import csv
import warnings

from Bio import SeqIO
from Bio.PDB import MMCIFParser, PDBParser, ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1 as T31
from window_rsa import window_rsa

warnings.filterwarnings("ignore")

STRUCTURES = [
    ("TGFBI", "5NV6", "../data/5NV6.cif", ["A", "B"], "TGFBI_human"),
    ("periostin", "5YJG", "../data/5YJG.pdb", ["A"], "POSTN_human"),
    ("periostin", "5YJH", "../data/5YJH.pdb", ["A"], "POSTN_human"),
]
DOMAIN_FASTA = "../data/fas1_domains.fasta"
ALN = "../data/fas1_domains_aln.fasta"
TGFBI_WINDOW = (615, 624)  # EPDIM and ATNGV.
sr = ShrakeRupley()
DOMS = {r.id: str(r.seq).replace("-", "") for r in SeqIO.parse(DOMAIN_FASTA, "fasta")}


def parser_for(path):
    return MMCIFParser(QUIET=True) if path.endswith(".cif") else PDBParser(QUIET=True)


def chain_sequence(path, cid):
    ch = parser_for(path).get_structure("x", path)[0][cid]
    res = [r for r in ch if r.id[0] == " " and r.get_resname() in T31]
    return "".join(T31[r.get_resname()] for r in res), [r.id[1] for r in res]


def domain_spans(path, cid, prefix):
    """Locate each ungapped domain sequence in the chain."""
    seq, num = chain_sequence(path, cid)
    span = {}
    for key in sorted(k for k in DOMS if k.startswith(prefix)):
        i = seq.find(DOMS[key])
        if i < 0:
            raise SystemExit(f"{prefix} {key} not found in {path} chain {cid}")
        span[key.split("_")[-1]] = (num[i], num[i + len(DOMS[key]) - 1])
    keys = sorted(span)
    for a, b in zip(keys, keys[1:]):  # Assign overlaps to the earlier domain.
        if span[b][0] <= span[a][1]:
            span[b] = (span[a][1] + 1, span[b][1])
    return span


def sasa(path, cid, keep=None):
    """Compute residue SASA and RSA for the retained spans."""
    ch = parser_for(path).get_structure("x", path)[0][cid]
    for r in [
        r
        for r in ch
        if r.id[0] != " "
        or r.get_resname() not in T31
        or (keep and not any(lo <= r.id[1] <= hi for lo, hi in keep))
    ]:
        ch.detach_child(r.id)
    sr.compute(ch, level="R")
    areas = {r.id[1]: r.sasa for r in ch}
    residues = {r.id[1]: (r.sasa, T31[r.get_resname()]) for r in ch}
    return areas, residues


def equivalent_window(prefix):
    """Map TGFBIp 615–624 to periostin through the domain alignment."""
    if prefix.startswith("TGFBI"):
        return list(range(TGFBI_WINDOW[0], TGFBI_WINDOW[1] + 1))
    aln = {r.id: str(r.seq) for r in SeqIO.parse(ALN, "fasta")}
    tg, po = aln["Chordata_Q15582_D4"], aln["Chordata_Q15063_D4"]
    tg_start = domain_spans("../data/5NV6.cif", "A", "TGFBI_human")["D4"][0]
    col, k = {}, 0
    for c, ch in enumerate(tg):
        if ch != "-":
            col[k] = c
            k += 1
    cols = [col[p - tg_start] for p in range(TGFBI_WINDOW[0], TGFBI_WINDOW[1] + 1)]
    idx, k = {}, 0
    for c, ch in enumerate(po):
        if ch != "-":
            idx[c] = k
            k += 1
    seq, num = chain_sequence("../data/5YJG.pdb", "A")
    p0 = seq.find(DOMS["POSTN_human_D4"])
    return [num[p0 + idx[c]] for c in cols if c in idx and po[c] != "-"]


rows, motif_rows = [], []
losses = {"TGFBI": [], "periostin": []}
for protein, pdb, path, cids, prefix in STRUCTURES:
    window = equivalent_window(prefix)
    for cid in cids:
        span = domain_spans(path, cid, prefix)
        abs_full, full = sasa(path, cid)
        for dom, (lo, hi) in span.items():
            abs_alone, _ = sasa(path, cid, keep=[(lo, hi)])
            alone = sum(abs_alone.values())
            inside = sum(v for p, v in abs_full.items() if lo <= p <= hi)
            rows.append(
                {
                    "protein": protein,
                    "pdb": pdb,
                    "chain": cid,
                    "domain": dom,
                    "span": f"{lo}-{hi}",
                    "residues": len(abs_alone),
                    "sasa_alone": round(alone),
                    "sasa_in_chain": round(inside),
                    "buried_by_neighbours": round(alone - inside),
                    "fraction_buried": round((alone - inside) / alone, 3),
                }
            )
        (l3, h3), (l4, h4) = span["D3"], span["D4"]
        s3 = sum(sasa(path, cid, keep=[(l3, h3)])[0].values())
        s4 = sum(sasa(path, cid, keep=[(l4, h4)])[0].values())
        s34 = sum(sasa(path, cid, keep=[(l3, h3), (l4, h4)])[0].values())
        rows.append(
            {
                "protein": protein,
                "pdb": pdb,
                "chain": cid,
                "domain": "D3/D4 interface",
                "span": f"{l3}-{h4}",
                "residues": "",
                "sasa_alone": round(s3 + s4),
                "sasa_in_chain": round(s34),
                "buried_by_neighbours": round(s3 + s4 - s34),
                "fraction_buried": "",
            }
        )

        if len(window) != 10:
            raise ValueError(f"{pdb}: incomplete ten-residue window")
        _, alone4 = sasa(path, cid, keep=[span["D4"]])
        in_domain = window_rsa(alone4, window)
        in_protein = window_rsa(full, window)
        losses[protein].append(in_domain - in_protein)
        seq, num = chain_sequence(path, cid)
        motif_rows.append(
            {
                "protein": protein,
                "pdb": pdb,
                "chain": cid,
                "window": f"{window[0]}-{window[-1]}",
                "sequence": "".join(seq[num.index(p)] for p in window),
                "rsa_in_isolated_D4": round(in_domain, 3),
                "rsa_in_protein": round(in_protein, 3),
                "lost_on_assembly": round(in_domain - in_protein, 3),
            }
        )

for name, data in [("paralogue_structure", rows), ("motif_occlusion_paralogue", motif_rows)]:
    with open(f"../results/{name}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)

get = lambda pdb, c, d: next(
    r["fraction_buried"] for r in rows if r["pdb"] == pdb and r["chain"] == c and r["domain"] == d
)
cols = [("5NV6", "A"), ("5NV6", "B"), ("5YJG", "A"), ("5YJH", "A")]
print("fraction of each domain's own surface buried by its neighbours")
print(f"{'domain':8s}" + "".join(f"{p+' '+c:>10s}" for p, c in cols))
for dom in ("D1", "D2", "D3", "D4"):
    print(f"{dom:8s}" + "".join(f"{get(p, c, dom):10.3f}" for p, c in cols))
print(
    f"{'D3/D4 A^2':8s}"
    + "".join(
        f"{next(r['buried_by_neighbours'] for r in rows if r['pdb'] == p and r['chain'] == c and r['domain'] == 'D3/D4 interface'):10d}"
        for p, c in cols
    )
)

t4 = [get(p, c, "D4") for p, c in cols]
assert max(t4) < min(
    get(p, c, d) for p, c in cols for d in ("D1", "D2", "D3")
), "D4 is not the least buried domain in every structure"

print("\nthe TGFBI 615-624 window and its structural equivalent in periostin")
print(
    f"{'protein':10s} {'pdb':5s} {'window':10s} {'sequence':12s}"
    f" {'isolated D4':>12s} {'in protein':>11s} {'lost':>6s}"
)
for r in motif_rows:
    print(
        f"{r['protein']:10s} {r['pdb']:5s} {r['window']:10s} {r['sequence']:12s}"
        f" {r['rsa_in_isolated_D4']:12.3f} {r['rsa_in_protein']:11.3f}"
        f" {r['lost_on_assembly']:6.3f}"
    )
for protein, values in losses.items():
    print(f"{protein} mean decrease in area-weighted window RSA: {sum(values)/len(values):.6f}")
print("wrote results/paralogue_structure.csv and results/motif_occlusion_paralogue.csv")
