# Rebuilding panel a of figure 2 in iTOL

The tree was re-inferred, so the exported image has to be remade. The four
annotation files are the same ones used for the first version and are unchanged:
all 194 tip names are identical between the two trees, so nothing needed editing.

1. Upload `fas1_tree.treefile` to https://itol.embl.de
2. Drag all four files onto the tree:
     colorstrip_domain.txt   inner ring, position of the domain in its protein
     colorstrip_taxon.txt    outer ring, lineage
     labels.txt              readable names for the 24 chordate and fasciclin tips
     tree_colors.txt         shaded wedges and thickened branches for the three
                             chordate clades, and - this is the part that keeps the
                             ring readable - every other tip label set to white at
                             0.01 size, so only those 24 names are visible
3. Circular mode, show the tree scale, no branch support labels.
4. Export SVG and save it over `tgfbi_figures/data/itol_tree_export.svg`.

Note on the shaded wedges: `tree_colors.txt` defines them by tip pairs
(`Chordata_P82198_D1|Chordata_Q62009_D1` and the same for D2 and D3). Those
three clades are still monophyletic in the new tree, with SH-aLRT/UFBoot
99.7/100, 99.1/100 and 97.9/100, so the wedges land where they did before.
There is no wedge for D4 because there is no chordate-only D4 clade: the
smallest clade containing its four tips now spans 167 of the 194 tips.

Panel b is computed from the tree by `25_domain_clades.py` and needs no action.
