#!/usr/bin/env python3
"""Compare the three ATNGV copies."""
import csv
import warnings

import numpy as np
from Bio import SeqIO
from Bio.PDB import MMCIFParser, PPBuilder, ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1 as T31
from window_rsa import window_rsa

warnings.filterwarnings("ignore")

STRUCT = "../data/5NV6.cif"
CHAINS = ["A", "B"]
DOMAIN_FASTA = "../data/fas1_domains.fasta"
ALN = "../data/fas1_domains_aln.fasta"
ORTHO = "../data/tgfbi_linsi.fasta"
HUMAN = "Homo_sapiens_Q15582"
MOTIF = list(range(620, 625))
sr = ShrakeRupley()
DOMS = {r.id: str(r.seq).replace("-", "") for r in SeqIO.parse(DOMAIN_FASTA, "fasta")}
ALNS = {r.id: str(r.seq) for r in SeqIO.parse(ALN, "fasta")}


def chain_residues(cid):
    ch = MMCIFParser(QUIET=True).get_structure("x", STRUCT)[0][cid]
    res = [r for r in ch if r.id[0] == " " and r.get_resname() in T31]
    return "".join(T31[r.get_resname()] for r in res), [r.id[1] for r in res]


def sasa_map(cid, keep=None):
    ch = MMCIFParser(QUIET=True).get_structure("x", STRUCT)[0][cid]
    for r in list(ch):
        if r.id[0] != " " or r.get_resname() not in T31:
            ch.detach_child(r.id)
        elif keep and not (keep[0] <= r.id[1] <= keep[1]):
            ch.detach_child(r.id)
    sr.compute(ch, level="R")
    return {r.id[1]: (r.sasa, T31[r.get_resname()]) for r in ch}


def dihedrals(cid):
    ch = MMCIFParser(QUIET=True).get_structure("x", STRUCT)[0][cid]
    out = {}
    for pp in PPBuilder().build_peptides(ch):
        for res, (phi, psi) in zip(pp, pp.get_phi_psi_list()):
            if phi is not None and psi is not None:
                out[res.id[1]] = (np.degrees(phi), np.degrees(psi))
    return out


seqA, numA = chain_residues("A")
spans = {}
for d in ["D1", "D2", "D3", "D4"]:
    s = DOMS[f"TGFBI_human_{d}"]
    p0 = seqA.find(s)
    assert p0 >= 0, f"{d} not found in the modelled chain"
    assert (
        ALNS[f"Chordata_Q15582_{d}"].replace("-", "") == s
    ), f"the alignment row for {d} does not match the shipped domain sequence"
    spans[d] = (p0, numA[p0], numA[p0 + len(s) - 1])


def ungapped_to_col(a):
    out, k = {}, 0
    for c, ch in enumerate(a):
        if ch != "-":
            out[k] = c
            k += 1
    return out


def col_to_ungapped(a):
    out, k = {}, 0
    for c, ch in enumerate(a):
        if ch != "-":
            out[c] = k
            k += 1
    return out


cols = [ungapped_to_col(ALNS["Chordata_Q15582_D4"])[numA.index(p) - spans["D4"][0]] for p in MOTIF]
windows = {}
for d in ["D1", "D2", "D3", "D4"]:
    c2u = col_to_ungapped(ALNS[f"Chordata_Q15582_{d}"])
    idx = [c2u[c] for c in cols if c in c2u]
    if len(idx) == len(MOTIF):
        windows[d] = [numA[spans[d][0] + i] for i in idx]
assert set(windows) == {"D1", "D2", "D3", "D4"}, "a window was gapped out of the alignment"
assert [windows[d][0] for d in ["D1", "D2", "D3", "D4"]] == [
    224,
    359,
    486,
    620,
], "the projection no longer recovers the published windows"

ortho = list(SeqIO.parse(ORTHO, "fasta"))
href = next(r for r in ortho if r.id == HUMAN)
hs = str(href.seq)
ung = [i for i, c in enumerate(hs) if c != "-"]


def conservation(pos):
    col = [str(r.seq)[ung[pos - 1]] for r in ortho]
    col = [x for x in col if x != "-"]
    top = max(set(col), key=col.count)
    return col.count(top) / len(col), len(col)


rows = []
for cid in CHAINS:
    full, dih = sasa_map(cid), dihedrals(cid)
    for d, w in windows.items():
        lo, hi = spans[d][1], spans[d][2]
        alone = sasa_map(cid, keep=(lo, hi))
        ra = window_rsa(alone, w)
        rf = window_rsa(full, w)
        seq = "".join(full[p][1] for p in w)
        eq = w[MOTIF.index(623)]
        gly = [eq] if full[eq][1] == "G" else []
        phi, psi = dih[eq] if eq in dih else (float("nan"),) * 2
        cons = [conservation(p)[0] for p in w]
        rows.append(
            {
                "chain": cid,
                "domain": d,
                "window": f"{w[0]}-{w[-1]}",
                "sequence": seq,
                "rsa_isolated_domain": round(ra, 3),
                "rsa_in_protein": round(rf, 3),
                "lost_on_assembly": round(ra - rf, 3),
                "mean_conservation": round(float(np.mean(cons)), 3),
                "min_conservation": round(float(np.min(cons)), 3),
                "glycine": gly[0] if gly else "",
                "phi": round(phi, 1),
                "psi": round(psi, 1),
            }
        )

with open("../results/motif_copies.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

print(f"{len(ortho)} orthologues; windows projected through the FAS1 alignment\n")
hdr = (
    f"{'ch':2s} {'dom':4s} {'window':9s} {'seq':6s} {'alone':>6s} {'in chain':>9s}"
    f" {'lost':>6s} {'cons':>6s} {'Gly':>5s} {'phi':>7s} {'psi':>7s}"
)
print(hdr)
for r in rows:
    print(
        f"{r['chain']:2s} {r['domain']:4s} {r['window']:9s} {r['sequence']:6s}"
        f" {r['rsa_isolated_domain']:6.3f} {r['rsa_in_protein']:9.3f}"
        f" {r['lost_on_assembly']:6.3f} {r['mean_conservation']:6.3f}"
        f" {str(r['glycine']):>5s} {r['phi']:+7.1f} {r['psi']:+7.1f}"
    )

allres = []
for cid in CHAINS:
    chn = MMCIFParser(QUIET=True).get_structure("x", STRUCT)[0][cid]
    dih = dihedrals(cid)
    for r in chn:
        if r.id[0] == " " and r.get_resname() in T31 and r.id[1] in dih:
            allres.append((r.get_resname() == "GLY", *dih[r.id[1]]))
allres = np.array(allres)
bands = [
    ("phi > 0", allres[allres[:, 1] > 0]),
    ("phi > +90", allres[allres[:, 1] > 90]),
    ("phi > +140 and psi < -120", allres[(allres[:, 1] > 140) & (allres[:, 2] < -120)]),
]
print(
    f"\nGlycine frequency by backbone angle range"
    f"  ({len(allres)} residues with defined angles)"
)
for lab, sub in bands:
    frac = sub[:, 0].mean() if len(sub) else float("nan")
    print(f"  {lab:28s} n = {len(sub):4d}  glycine {frac * 100:5.1f}%")
corner = bands[-1][1]
assert (
    len(corner) and corner[:, 0].all()
), "Expected a nonempty angle range containing only glycine"


def near(phi, psi, tol=25):
    dp = np.minimum(abs(allres[:, 1] - phi), 360 - abs(allres[:, 1] - phi))
    ds = np.minimum(abs(allres[:, 2] - psi), 360 - abs(allres[:, 2] - psi))
    return allres[(dp < tol) & (ds < tol)]


print("\nthe mirror relationship, observed point against its reflection:")
for r in [x for x in rows if x["chain"] == "A" and x["sequence"] == "ATNGV"]:
    o, m = near(r["phi"], r["psi"]), near(-r["phi"], -r["psi"])
    print(
        f"  G{r['glycine']}  ({r['phi']:+.0f},{r['psi']:+.0f}): n = {len(o):3d},"
        f" glycine {o[:, 0].mean() * 100:5.1f}%"
        f"   | mirror ({-r['phi']:+.0f},{-r['psi']:+.0f}): n = {len(m):3d},"
        f" glycine {m[:, 0].mean() * 100:5.1f}%"
    )
    assert o[:, 0].all(), "a non-glycine has appeared at the motif conformation"
    assert not m[:, 0].any(), "a glycine has appeared at the mirror conformation"

d1 = [r for r in rows if r["domain"] == "D1"]
assert all(
    abs(r["lost_on_assembly"]) < 0.005 for r in d1
), "Absolute RSA change for FAS1-1 reached 0.005"
assert all(
    r["mean_conservation"] > 0.9 for r in d1
), "the FAS1-1 copy is no longer strongly conserved"
motif = [r for r in rows if r["sequence"] == "ATNGV"]
assert len(motif) == 3 * len(CHAINS), f"expected three ATNGV copies per chain, got {motif}"
assert all(
    r["phi"] > 90 for r in motif
), "Expected phi > 90 degrees at each motif glycine"
d3 = [r for r in rows if r["domain"] == "D3"]
assert all(
    r["sequence"][3] == "G" for r in d3
), "FAS1-3 no longer carries a glycine at the equivalent position"
assert all(
    r["phi"] < 0 for r in d3
), "Expected negative phi at the FAS1-3 glycine"
assert max(r["mean_conservation"] for r in d3) < min(
    r["mean_conservation"] for r in motif
), "FAS1-3 is no longer the least conserved of the four windows"

print("wrote results/motif_copies.csv")
