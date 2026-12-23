#!/usr/bin/env python3
"""Identify clades in the FAS1 domain tree."""
import csv, os
from Bio import Phylo

os.chdir(os.path.dirname(os.path.abspath(__file__)))
TREE = "../hpc_outputs/fas1_ml.treefile"
PROTEINS = ("Q15582", "P82198", "Q15063", "Q62009")

tree = Phylo.read(TREE, "newick")
tips = [t.name for t in tree.get_terminals()]
print(f"{len(tips)} tips in the FAS1 tree")

rows = []
for position in range(1, 6):
    wanted = [t for t in tips if any(p in t for p in PROTEINS) and t.endswith(f"_D{position}")]
    if len(wanted) < 2:
        continue
    clade = tree.common_ancestor(wanted)
    size = len(clade.get_terminals())
    support = clade.name or ""
    rows.append(
        {
            "domain_position": f"D{position}",
            "n_chordate_tips": len(wanted),
            "smallest_clade_size": size,
            "tree_size": len(tips),
            "monophyletic": size == len(wanted),
            "support_shalrt_ufboot": support,
        }
    )
    print(
        f"  D{position}: {len(wanted)} chordate tips, smallest clade containing them "
        f"{size} of {len(tips)}, support {support}"
        + ("  (monophyletic)" if size == len(wanted) else "")
    )


with open("../results/domain_clades.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("wrote results/domain_clades.csv")
