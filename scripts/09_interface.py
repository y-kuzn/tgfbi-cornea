#!/usr/bin/env python3
"""Map exposure changes across the FAS1-3/4 interface."""
import csv, os, re, warnings
import numpy as np
from scipy.stats import fisher_exact
from Bio.PDB import MMCIFParser, ShrakeRupley

warnings.filterwarnings("ignore")
CIF = "../data/5NV6.cif"
OUT = "../results"
KHEIR = "../data/kheir_table1.csv"

FAS1_3 = (375, 501)  # Include linker residues 499–501.
FAS1_3_UNIPROT = (375, 498)  # UniProt excludes the linker.
FAS1_4 = (502, 632)
MOTIF = (615, 624)  # EPDIM followed by ATNGV.
DELTA = 0.05  # RSA loss must exceed this cutoff.

TIEN = {
    "A": 129,
    "R": 274,
    "N": 195,
    "D": 193,
    "C": 167,
    "Q": 225,
    "E": 223,
    "G": 104,
    "H": 224,
    "I": 197,
    "L": 201,
    "K": 236,
    "M": 224,
    "F": 240,
    "P": 159,
    "S": 155,
    "T": 172,
    "W": 285,
    "Y": 263,
    "V": 174,
}
THREE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}


def rsa_for(lo, hi, chain="A"):
    """Calculate residue RSA within a given span."""
    st = MMCIFParser(QUIET=True).get_structure("x", CIF)
    model = st[0]
    for ch in list(model):
        if ch.id != chain:
            model.detach_child(ch.id)
            continue
        for res in list(ch):
            if res.id[0] != " " or res.get_resname() not in THREE or not (lo <= res.id[1] <= hi):
                ch.detach_child(res.id)
    ShrakeRupley().compute(model, level="R")
    return {
        r.id[1]: (r.sasa / TIEN[THREE[r.get_resname()]], THREE[r.get_resname()])
        for r in model[chain]
    }


alone = rsa_for(*FAS1_4)
with_d3 = rsa_for(FAS1_3[0], FAS1_4[1])
whole = rsa_for(-(10**6), 10**6)
d3_alone = rsa_for(*FAS1_3)

os.makedirs(OUT, exist_ok=True)

rows4 = []
for pos in range(FAS1_4[0], FAS1_4[1] + 1):
    if pos not in alone:
        continue
    r_alone, aa = alone[pos]
    rows4.append(
        {
            "pos": pos,
            "aa": aa,
            "rsa_FAS14_alone": round(r_alone, 3),
            "rsa_with_FAS13": round(with_d3[pos][0], 3),
            "rsa_whole_chain": round(whole[pos][0], 3),
            "d_from_FAS13": round(r_alone - with_d3[pos][0], 3),
            "d_from_rest": round(with_d3[pos][0] - whole[pos][0], 3),
        }
    )
with open(f"{OUT}/fas14_rsa_by_assembly.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows4[0]))
    w.writeheader()
    w.writerows(rows4)

foot4 = [r for r in rows4 if r["d_from_FAS13"] > DELTA]
in_motif = [r for r in rows4 if MOTIF[0] <= r["pos"] <= MOTIF[1]]
print(
    f"FAS1-3 footprint on FAS1-4: {len(foot4)} residues, "
    f"{sum(r['d_from_FAS13'] for r in foot4):.2f} RSA units hidden"
)
print("  " + ", ".join(f"{r['aa']}{r['pos']}" for r in sorted(foot4, key=lambda r: r["pos"])))
print(
    f"inside the motif {MOTIF[0]}-{MOTIF[1]}: FAS1-3 contributes "
    f"{sum(r['d_from_FAS13'] for r in in_motif):.2f}, the other domains "
    f"{sum(r['d_from_rest'] for r in in_motif):.2f}"
)
for r in in_motif:
    if r["d_from_FAS13"] > 0.01:
        print(f"    {r['aa']}{r['pos']}: {r['rsa_FAS14_alone']:.3f} -> {r['rsa_with_FAS13']:.3f}")

rows3 = []
for pos in range(FAS1_3[0], FAS1_3[1] + 1):
    if pos not in d3_alone:
        continue
    r_alone, aa = d3_alone[pos]
    rows3.append(
        {
            "pos": pos,
            "aa": aa,
            "rsa_alone": round(r_alone, 3),
            "rsa_with_FAS14": round(with_d3[pos][0], 3),
            "delta": round(r_alone - with_d3[pos][0], 3),
        }
    )
with open(f"{OUT}/fas13_rsa_by_assembly.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows3[0]))
    w.writeheader()
    w.writerows(rows3)

iface = {r["pos"] for r in rows3 if r["delta"] > DELTA}
ranked = sorted(rows3, key=lambda r: -r["delta"])
rank = {r["pos"]: i + 1 for i, r in enumerate(ranked)}

amyloid = set()
for r in csv.DictReader(open(KHEIR)):
    if r["zygosity"] in ("compound", "non-missense") or not r["variant"]:
        continue
    m = re.match(r"[A-Z](\d+)[A-Z]", r["variant"])
    ph = (r["phenotype"] or "").upper()
    if m and (ph.startswith("LCD") or "PCA" in ph):
        pos = int(m.group(1))
        if FAS1_3[0] <= pos <= FAS1_3[1]:
            amyloid.add(pos)

print(f"\nreciprocal footprint on FAS1-3: {len(iface)} of {len(rows3)} modelled residues")
print(f"amyloid variants in {FAS1_3[0]}-{FAS1_3[1]}: {sorted(amyloid)}")
for p in sorted(amyloid):
    print(
        f"    position {p}: in interface = {p in iface}, "
        f"burial rank {rank.get(p)} of {len(rows3)}"
    )

a = len(amyloid & iface)
b = len(amyloid - iface)
c = len(iface - amyloid)
d = len(rows3) - a - b - c
print(
    f"\nFisher one-sided, table [[{a},{b}],[{c},{d}]]: "
    f"p = {fisher_exact([[a, b], [c, d]], alternative='greater')[1]:.4g}"
)
for thr in (0.02, 0.05, 0.10, 0.20):
    s = {r["pos"] for r in rows3 if r["delta"] > thr}
    aa_ = len(amyloid & s)
    pp = fisher_exact(
        [[aa_, len(amyloid) - aa_], [len(s) - aa_, len(rows3) - len(s) - (len(amyloid) - aa_)]],
        alternative="greater",
    )[1]
    print(
        f"    threshold dRSA>{thr:<4}: {len(s):3d} residues, {aa_}/{len(amyloid)} variants inside, p = {pp:.4g}"
    )

print("\ncircular-shift null on the FAS1-3 enrichment")
_rng = np.random.default_rng(0)
for lo_s, hi_s, lab_s in (
    (FAS1_3[0], FAS1_3[1], "375-501, with the linker"),
    (FAS1_3_UNIPROT[0], FAS1_3_UNIPROT[1], "375-498, UniProt domain"),
):
    sub = sorted([r for r in rows3 if lo_s <= r["pos"] <= hi_s], key=lambda r: r["pos"])
    pos_s = np.array([r["pos"] for r in sub])
    fp_s = np.array([r["delta"] > DELTA for r in sub])
    var_s = np.isin(pos_s, [v for v in (496, 501) if lo_s <= v <= hi_s])
    obs_s = int((fp_s & var_s).sum())
    null_s = np.array([int((np.roll(fp_s, k) & var_s).sum()) for k in range(len(sub))])
    print(
        f"    {lab_s:26s} {int(var_s.sum())} variants, {obs_s} in the footprint, "
        f"circular-shift p = {(null_s >= obs_s).mean():.3f}"
    )

print("\noverlap between the FAS1-3 footprint and the amyloidogenic segment")
modelled = sorted(r["pos"] for r in rows4)
n_res = len(modelled)
idx = {p: i for i, p in enumerate(modelled)}
rng = np.random.default_rng(0)
runs = []
flag = [r["d_from_FAS13"] > DELTA for r in sorted(rows4, key=lambda r: r["pos"])]
for i, v in enumerate(flag):
    if v and (i == 0 or not flag[i - 1]):
        runs.append([modelled[i], modelled[i]])
    elif v:
        runs[-1][1] = modelled[i]
print(
    f"    the footprint at dRSA>{DELTA} is {len(runs)} contiguous runs: "
    + ", ".join(f"{a}-{b}" if a != b else str(a) for a, b in runs)
)
for lo_c, hi_c, label_c in (
    (571, 588, "Y571-R588, MS fragment"),
    (569, 609, "L569-N609, 9OEK modelled range"),
):
    seg = np.array([lo_c <= p <= hi_c for p in modelled])
    for thr in (0.05, 0.10):
        fp = np.array([r["d_from_FAS13"] > thr for r in sorted(rows4, key=lambda r: r["pos"])])
        obs = int((fp & seg).sum())
        tab = [
            [obs, int(fp.sum()) - obs],
            [int(seg.sum()) - obs, n_res - int(fp.sum()) - int(seg.sum()) + obs],
        ]
        p_fisher = fisher_exact(tab, alternative="greater")[1]
        null = np.array([int((np.roll(fp, k) & seg).sum()) for k in range(n_res)])
        p_shift = float((null >= obs).mean())
        print(
            f"    {label_c:30s} dRSA>{thr:<5} {int(fp.sum()):2d} residues, {obs} inside, "
            f"Fisher p = {p_fisher:.4f}, circular-shift p = {p_shift:.3f}"
        )

tot_d3 = sum(r["d_from_FAS13"] for r in rows4)
tot_rest = sum(r["d_from_rest"] for r in rows4)
tot_loss = sum(r["rsa_FAS14_alone"] - r["rsa_whole_chain"] for r in rows4)
print(
    f"\naccessibility budget for FAS1-4 over all modelled residues: "
    f"{tot_loss:.3f} summed RSA units lost on assembly, of which FAS1-3 accounts "
    f"for {tot_d3:.3f} ({100 * tot_d3 / tot_loss:.0f} %) and the rest of the chain "
    f"for {tot_rest:.3f} ({100 * tot_rest / tot_loss:.0f} %)"
)
print("Components use rounded RSA values, so their sum may differ slightly from the total.")

print("\nwrote fas14_rsa_by_assembly.csv and fas13_rsa_by_assembly.csv")

print("\ndistance definition of the FAS1-3/FAS1-4 interface (chain A of 5NV6)")
_st = MMCIFParser(QUIET=True).get_structure("d", CIF)
_ch = _st[0]["A"]


def _heavy(lo, hi):
    out = {}
    for res in _ch:
        if res.id[0] != " " or not (lo <= res.id[1] <= hi):
            continue
        out[res.id[1]] = np.array([a.coord for a in res if a.element != "H"])
    return out


_d3, _d4 = _heavy(*FAS1_3), _heavy(*FAS1_4)
_c3 = np.vstack(list(_d3.values()))
min_to_FAS13 = {
    p4: float(np.min(np.linalg.norm(_c3[None, :, :] - c4[:, None, :], axis=2)))
    for p4, c4 in _d4.items()
}
acc_fp = {r["pos"] for r in rows4 if r["d_from_FAS13"] > DELTA}
for cut in (4.0, 4.5, 5.0):
    dist_fp = {q for q, d in min_to_FAS13.items() if d <= cut}
    print(
        f"    cut-off {cut:.1f} A: {len(dist_fp):2d} residues, "
        f"{len(dist_fp & acc_fp)} of them also in the {len(acc_fp)}-residue "
        f"accessibility footprint"
    )

_mot = np.vstack([_d4[q] for q in range(MOTIF[0], MOTIF[1] + 1) if q in _d4])
_r496 = _d3.get(496)
if _r496 is not None:
    d496 = float(np.min(np.linalg.norm(_mot[None, :, :] - _r496[:, None, :], axis=2)))
    print(
        f"    R496 to the nearest heavy atom of 615-624: {d496:.3f} A "
        f"- {'inside' if d496 <= 4.0 else 'outside'} a 4.0 A cut-off, "
        f"{'inside' if d496 <= 4.5 else 'outside'} a 4.5 A one"
    )
