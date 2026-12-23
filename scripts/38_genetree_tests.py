#!/usr/bin/env python3
"""Summarise gene-tree topology tests."""
import csv
import re

from Bio import Phylo

TREES = {
    "LG+I+G4": "../hpc_outputs_genetree/lg_i_g4.treefile",
    "LG+C20+F+G": "../hpc_outputs_genetree/pmsf_c20.treefile",
    "LG+C60+F+G": "../hpc_outputs_genetree/pmsf_c60.treefile",
}
AUFILE = "../hpc_outputs_genetree/autest.iqtree"


def groups(tips):
    hemi = {t for t in tips if "Saccoglossus" in t or "Ptychodera" in t}
    ins = {t for t in tips if t.startswith(("FAS1_", "MFAS_"))}
    tg = {t for t in tips if t.startswith("TGFBI_")}
    po = {t for t in tips if t.startswith("POSTN_")}
    return hemi, ins, tg, po, tips - hemi - ins


def splits(tree):
    """Represent each unrooted split by one set of tips."""
    tips = {t.name for t in tree.get_terminals()}
    out = set()
    for cl in tree.get_nonterminals():
        side = frozenset(t.name for t in cl.get_terminals())
        if 1 < len(side) < len(tips):
            out.add(side)
            out.add(frozenset(tips - side))
    return out, tips


rows = []
for model, path in TREES.items():
    tr = Phylo.read(path, "newick")
    sp, tips = splits(tr)
    hemi, ins, tg, po, chord = groups(tips)
    for label, grp in [
        ("TGFBI + periostin form a clade", tg | po),
        ("hemichordate sequences form a clade", hemi),
        ("all chordate sequences form a clade", chord),
        ("the two insect sequences form a clade", ins),
    ]:
        rows.append(
            {
                "model": model,
                "bipartition": label,
                "recovered": "yes" if frozenset(grp) in sp else "no",
            }
        )

with open("../results/genetree_bipartitions.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["model", "bipartition", "recovered"])
    w.writeheader()
    w.writerows(rows)

labels = sorted(
    {r["bipartition"] for r in rows}, key=lambda s: [r["bipartition"] for r in rows].index(s)
)
print(f"{'bipartition':42s}" + "".join(f"{m:>13s}" for m in TREES))
for lab in labels:
    line = "".join(
        f"{next(r['recovered'] for r in rows if r['model'] == m and r['bipartition'] == lab):>13s}"
        for m in TREES
    )
    print(f"{lab:42s}{line}")

au_rows = []
text = open(AUFILE, encoding="utf-8", errors="replace").read()
block = text[text.find("Tree      logL") :]
for line in block.splitlines():
    m = re.match(
        r"\s*(\d+)\s+(-[\d.]+)\s+([\d.]+)\s+([\d.]+)\s*\+?\s+([\d.]+)\s*\+?"
        r"\s+([\d.]+)\s*\+?\s+([\d.]+)\s*\+?\s+([\d.]+)",
        line,
    )
    if m:
        au_rows.append(
            {
                "tree": int(m.group(1)),
                "logL": float(m.group(2)),
                "deltaL": float(m.group(3)),
                "bp_RELL": float(m.group(4)),
                "p_KH": float(m.group(5)),
                "p_SH": float(m.group(6)),
                "c_ELW": float(m.group(7)),
                "p_AU": float(m.group(8)),
            }
        )
assert len(au_rows) == 2, f"expected two topologies in the AU test, parsed {len(au_rows)}"
au_rows[0]["description"] = "unconstrained maximum likelihood"
au_rows[1]["description"] = "constrained: hemichordates outside all chordate sequences"

with open("../results/genetree_au_test.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(au_rows[0]))
    w.writeheader()
    w.writerows(au_rows)

print(f"\n{'topology':56s} {'deltaL':>8s} {'p-AU':>7s} {'p-KH':>7s} {'p-SH':>7s}")
for r in au_rows:
    print(
        f"{r['description']:56s} {r['deltaL']:8.2f} {r['p_AU']:7.3f}"
        f" {r['p_KH']:7.3f} {r['p_SH']:7.3f}"
    )

con = au_rows[1]
assert con["p_AU"] > 0.05, "Check genetree tests results"
print("wrote results/genetree_bipartitions.csv and results/genetree_au_test.csv")
