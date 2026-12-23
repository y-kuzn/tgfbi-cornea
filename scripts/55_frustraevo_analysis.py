#!/usr/bin/env python3
"""Summarise archived FrustraEvo results."""
import csv, glob, os, tempfile, zipfile, warnings
import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu

warnings.filterwarnings("ignore")
from Bio.PDB import PDBParser, PPBuilder

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "frustraevo_outputs")
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
MOTIF = 623  # Motif glycine in Q15582.
RUNS = ["run1_ourMSA_models", "run2_serverMSA_models", "run3_ourMSA_crystal", "run4_family"]


def unpack(name, into):
    with zipfile.ZipFile(os.path.join(OUT, name + ".zip")) as z:
        z.extractall(into)
    return glob.glob(os.path.join(into, "pdb", "FrustraEvo_*"))[0]


def read_ic(base):
    """Read the column table using reference residue numbers (Num_Ref)."""
    path = [
        p
        for p in glob.glob(os.path.join(base, "OutPutFiles", "IC_SingleRes_*"))
        if not p.endswith(".txt")
    ][0]
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    for r in rows:
        for k in ("%Min", "%Neu", "%Max", "ICTot"):
            r[k] = float(r[k])
        for k in ("Res", "Num_Ref", "CantMin", "CantNeu", "CantMax"):
            r[k] = int(r[k])
    return rows


def read_domains(base, column):
    """Read residue identities, positions and states for one alignment column."""
    out = []
    for f in sorted(glob.glob(os.path.join(base, "Data", "*.done", "Equival_*.txt"))):
        name = os.path.basename(f)[len("Equival_") : -4]
        for line in open(f):
            p = line.split()
            if len(p) >= 5 and int(p[0]) == column:
                out.append(
                    {
                        "domain": name,
                        "clade": name.split("_")[0],
                        "aa": p[2],
                        "frst": float(p[3]),
                        "state": p[4],
                        "resnum": int(float(p[1])),
                    }
                )
                break
    return out


def phi_at(base, domain, resnum):
    st = PDBParser(QUIET=True).get_structure("x", os.path.join(base, "Data", domain + ".pdb"))
    for poly in PPBuilder().build_peptides(st):
        for res, (ph, _) in zip(poly, poly.get_phi_psi_list()):
            if res.id[1] == resnum and ph is not None:
                return float(np.degrees(ph))
    return float("nan")


tmp = tempfile.mkdtemp()
bases = {r: unpack(r, os.path.join(tmp, r)) for r in RUNS}
ic = {r: read_ic(b) for r, b in bases.items()}
tests = []

for r in RUNS[:3]:
    row = [x for x in ic[r] if x["Num_Ref"] == MOTIF][0]
    print(f"{r:24s} motif column ICTot {row['ICTot']:.3f}  state {row['FrustIC']}")
    tests.append({"test": f"motif column ICTot, {r}", "value": round(row["ICTot"], 3)})

base_states = {x["Num_Ref"]: x["FrustIC"] for x in ic["run1_ourMSA_models"]}
for r in ("run2_serverMSA_models", "run3_ourMSA_crystal"):
    diff = [x["Num_Ref"] for x in ic[r] if base_states[x["Num_Ref"]] != x["FrustIC"]]
    print(f"  consensus state differs from run 1 at {len(diff)} of {len(ic[r])} positions: {diff}")
    tests.append({"test": f"positions with a different consensus state, {r}", "value": len(diff)})

fam = ic["run4_family"]
row = [x for x in fam if x["Num_Ref"] == MOTIF][0]
rank = sum(1 for x in fam if x["ICTot"] > row["ICTot"]) + 1
n_contrib = row["CantMin"] + row["CantNeu"] + row["CantMax"]
print(
    f"\nfamily run: motif column ICTot {row['ICTot']:.3f}, rank {rank} of {len(fam)}, "
    f"{n_contrib} domains contribute, %Neu {row['%Neu']:.3f}, %Max {row['%Max']:.3f}"
)
tests += [
    {"test": "family motif column ICTot", "value": round(row["ICTot"], 3)},
    {"test": "family motif column rank", "value": rank},
    {"test": "domains contributing at the motif column", "value": n_contrib},
]

states = [x["FrustIC"] for x in fam]
only_max = [x["Num_Ref"] for x in fam if x["FrustIC"] == "MAX"]
print(
    f"consensus states over {len(fam)} positions: "
    f"NEU {states.count('NEU')}, MIN {states.count('MIN')}, MAX {states.count('MAX')} at {only_max}"
)
tests.append({"test": "positions with a highly frustrated consensus state", "value": len(only_max)})

doms = read_domains(bases["run4_family"], row["Res"])
for d in doms:
    d["phi"] = phi_at(bases["run4_family"], d["domain"], d["resnum"])

g = [d for d in doms if d["aa"] == "G"]
o = [d for d in doms if d["aa"] != "G"]
tab = [
    [sum(d["phi"] > 0 for d in g), sum(d["phi"] <= 0 for d in g)],
    [sum(d["phi"] > 0 for d in o), sum(d["phi"] <= 0 for d in o)],
]
orr, p_phi = fisher_exact(tab)
p_frst = mannwhitneyu([d["frst"] for d in g], [d["frst"] for d in o]).pvalue
t2 = [
    [sum(d["state"] == "MIN" for d in g), sum(d["state"] != "MIN" for d in g)],
    [sum(d["state"] == "MIN" for d in o), sum(d["state"] != "MIN" for d in o)],
]
_, p_cls = fisher_exact(t2)
pos = [d for d in doms if d["phi"] > 0]
neg = [d for d in doms if d["phi"] <= 0]
p_conf = mannwhitneyu([d["frst"] for d in pos], [d["frst"] for d in neg]).pvalue

print(f"\nglycine {len(g)} domains, other residues {len(o)}")
print(
    f"  positive phi: {tab[0][0]} of {len(g)} glycines, {tab[1][0]} of {len(o)} others, "
    f"odds ratio {orr:.1f}, Fisher p = {p_phi:.3g}"
)
print(
    f"  minimally frustrated: {t2[0][0]} of {len(g)} against {t2[1][0]} of {len(o)}, Fisher p = {p_cls:.3g}"
)
print(f"  frustration index by residue: Mann-Whitney p = {p_frst:.3g}")
print(
    f"  frustration index by backbone region: {len(pos)} at positive phi "
    f"(mean {np.mean([d['frst'] for d in pos]):+.3f}, {sum(d['state']=='MIN' for d in pos)} minimally frustrated), "
    f"{len(neg)} at negative phi (mean {np.mean([d['frst'] for d in neg]):+.3f}, "
    f"{sum(d['state']=='MIN' for d in neg)} minimally frustrated), Mann-Whitney p = {p_conf:.3g}"
)
tests += [
    {"test": "glycines at positive phi", "value": f"{tab[0][0]}/{len(g)}"},
    {"test": "non-glycines at positive phi", "value": f"{tab[1][0]}/{len(o)}"},
    {"test": "odds ratio, positive phi against glycine", "value": round(float(orr), 1)},
    {"test": "Fisher p, positive phi against glycine", "value": f"{p_phi:.3g}"},
    {"test": "Mann-Whitney p, index by residue identity", "value": f"{p_frst:.3g}"},
    {"test": "Fisher p, minimal frustration against glycine", "value": f"{p_cls:.3g}"},
    {"test": "Mann-Whitney p, index by backbone region", "value": f"{p_conf:.3g}"},
]

with open(os.path.join(RES, "frustraevo_per_position.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(fam[0].keys()))
    w.writeheader()
    w.writerows(fam)
with open(os.path.join(RES, "frustraevo_motif_column.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["domain", "clade", "aa", "resnum", "frst", "state", "phi"])
    w.writeheader()
    w.writerows([{k: d[k] for k in w.fieldnames} for d in doms])
with open(os.path.join(RES, "frustraevo_tests.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["test", "value"])
    w.writeheader()
    w.writerows(tests)
print(
    "\nwrote results/frustraevo_per_position.csv, results/frustraevo_motif_column.csv "
    "and results/frustraevo_tests.csv"
)
