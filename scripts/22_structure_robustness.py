#!/usr/bin/env python3
"""Repeat area and deposit analyses across structures."""
import csv, os, statistics, warnings
from Bio.PDB import MMCIFParser, ShrakeRupley

warnings.filterwarnings("ignore")
os.chdir(os.path.dirname(os.path.abspath(__file__)))
STRUCTURES = [
    ("5NV6", "wild type", 2.93),
    ("7ASG", "R555W", 2.0),
    ("7AS7", "R124H", 2.65),
    ("7ASC", "A546T", 4.8),
]
DOMAINS = {
    "EMI": (43, 102),
    "FAS1-1": (103, 236),
    "FAS1-2": (240, 371),
    "FAS1-3": (375, 501),
    "FAS1-4": (502, 632),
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


def areas(chain, keep):
    ch = chain.copy()
    for r in list(ch):
        if r.id[0] != " " or r.resname not in THREE or r.id[1] not in keep:
            ch.detach_child(r.id)
    ShrakeRupley().compute(ch, level="R")
    return {r.id[1]: r.sasa for r in ch}


rows = []
for pdb_id, label, res_a in STRUCTURES:
    path = f"../data/{pdb_id}.cif"
    model = MMCIFParser(QUIET=True).get_structure("x", path)[0]
    for ch in model:
        present = {r.id[1] for r in ch if r.id[0] == " " and r.get_resname() in THREE}
        if len(present) < 400:
            continue
        full = areas(ch, present)
        for dom, (lo, hi) in DOMAINS.items():
            keep = {p for p in present if lo <= p <= hi}
            if len(keep) < 40:
                continue
            isolated = areas(ch, keep)
            alone, n = sum(isolated.values()), len(isolated)
            in_chain = sum(v for i, v in full.items() if i in keep)
            rows.append(
                {
                    "pdb": pdb_id,
                    "variant": label,
                    "resolution": res_a,
                    "chain": ch.id,
                    "domain": dom,
                    "residues": n,
                    "sasa_alone": round(alone),
                    "sasa_in_chain": round(in_chain),
                    "buried": round(alone - in_chain),
                    "fraction_buried": round((alone - in_chain) / alone, 3),
                }
            )

print(f"{'domain':8s} {'n chains':>8s} {'fraction buried':>30s}")
for dom in DOMAINS:
    vals = [r["fraction_buried"] for r in rows if r["domain"] == dom]
    good = [r["fraction_buried"] for r in rows if r["domain"] == dom and r["pdb"] != "7ASC"]
    print(
        f"{dom:8s} {len(vals):8d}   {min(vals):.3f}-{max(vals):.3f} "
        f"(median {statistics.median(vals):.3f}; "
        f"excluding 7ASC {min(good):.3f}-{max(good):.3f})"
    )

last = max(max(r["residues"] for r in rows if r["domain"] == "FAS1-4"), 0)

with open("../results/anchoring_across_structures.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("wrote results/anchoring_across_structures.csv")

import numpy as np
from scipy.stats import mannwhitneyu, fisher_exact
from scipy.stats.contingency import odds_ratio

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
BURIED = 0.10


def rsa_by_position(pdb_id, chain_id="A"):
    model = MMCIFParser(QUIET=True).get_structure("x", f"../data/{pdb_id}.cif")[0]
    for ch in list(model):
        if ch.id != chain_id:
            model.detach_child(ch.id)
            continue
        for res in list(ch):
            if res.id[0] != " " or res.get_resname() not in THREE:
                ch.detach_child(res.id)
    ShrakeRupley().compute(model, level="R")
    return {r.id[1]: r.sasa / TIEN[THREE[r.get_resname()]] for r in model[chain_id]}


variants = list(csv.DictReader(open("../results/deposit_vs_burial.csv")))
print(
    f"\n{'structure':10s} {'n':>3s} {'med amyloid':>12s} {'med granular':>13s} "
    f"{'MW p':>9s} {'OR':>6s} {'95% CI':>16s} {'Fisher p':>9s}"
)
checks = []
for pdb_id, label, res_a in STRUCTURES:
    if pdb_id == "7ASC":
        continue
    rsa = rsa_by_position(pdb_id)
    vals = [(v["deposit"], rsa[int(v["pos"])]) for v in variants if int(v["pos"]) in rsa]
    am = [x for d, x in vals if d == "amyloid"]
    gr = [x for d, x in vals if d == "granular"]
    a = sum(1 for d, x in vals if d == "amyloid" and x < BURIED)
    b = len(am) - a
    c = sum(1 for d, x in vals if d == "granular" and x < BURIED)
    e = len(gr) - c
    cm = odds_ratio(np.array([[a, b], [c, e]]), kind="conditional")
    lo, hi = cm.confidence_interval(0.95)
    p_f = fisher_exact([[a, b], [c, e]])[1]  # Two-sided Fisher test.
    print(
        f"{pdb_id} {label:8s} {len(vals):3d} {np.median(am):12.3f} {np.median(gr):13.3f} "
        f"{mannwhitneyu(am, gr).pvalue:9.1e} {cm.statistic:6.1f} "
        f"[{lo:5.1f},{hi:7.1f}] {p_f:9.4f}"
    )
    checks.append(
        {
            "pdb": pdb_id,
            "variant": label,
            "resolution": res_a,
            "n": len(vals),
            "median_amyloid": round(float(np.median(am)), 3),
            "median_granular": round(float(np.median(gr)), 3),
            "p_mannwhitney": f"{mannwhitneyu(am, gr).pvalue:.2e}",
            "odds_ratio": round(cm.statistic, 2),
            "or_lo": round(lo, 2),
            "or_hi": round(hi, 2),
            "p_fisher": f"{p_f:.4f}",
        }
    )

with open("../results/deposit_across_structures.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(checks[0]))
    w.writeheader()
    w.writerows(checks)
print("wrote results/deposit_across_structures.csv")
