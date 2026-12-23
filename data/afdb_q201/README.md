# Paired FAS1 contacts

## Coordinates

The 126 TGFBIp accessions come from `data/tgfbi_linsi.fasta`. The cache
contains 119 AlphaFold DB v6 monomer PDB files and 119 predicted aligned
error (PAE) matrices. Files were gzip-compressed without changes to their
contents. `sources.csv` records SHA-256 hashes of the decompressed files
and retrieval status for missing records. Script 63 verifies both inputs.

The public file URLs follow these templates.

    https://alphafold.ebi.ac.uk/files/AF-{accession}-F1-model_v6.pdb
    https://alphafold.ebi.ac.uk/files/AF-{accession}-F1-predicted_aligned_error_v6.json

Source [AlphaFold DB](https://alphafold.ebi.ac.uk/download), Google DeepMind
and EMBL-EBI. Model inputs are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
See [Jumper et al.](https://doi.org/10.1038/s41586-021-03819-2) and
[Varadi et al.](https://doi.org/10.1093/nar/gkad1011).

## Site mapping

The shared FAS1 alignment maps Q201/N213/A359 and R464/E475/A620 in
human TGFBIp to F195/N207/T353 and R458/E469/T616 in periostin.
`crystals.csv` includes chains A and B of 5NV6, chain A of 7AS7 and 7ASG,
and chain A of 5YJG and 5YJH. Two chains in one crystal share experimental
conditions. The mutant structures are sensitivity checks.

`sequence_pairs.csv` projects the human columns onto the alignments.
The main MAFFT alignment has 125 R/E pairs at 464/475 and one double gap
in Pteropus vampyrus. FAMSA assigns R/R to this divergent region.
In the matched 62-species codon alignments the pair is R/E in 62 TGFBIp
and 61 periostin sequences. Cavia porcellus periostin has Q/L and is flagged
by the existing sequence screen. The 114-sequence periostin alignment has
112 R/E, one Q/L and one R/gap. Dashes include ambiguous codons.

`tree_steps.csv` gives minimum changes on the fixed gene tree with equal
transition costs and missing gaps. `ancestral_positions.csv` uses marginal
posteriors for the nodes in the archived Figure 1c reconstruction.

## Model selection

Seven accessions lacked a v6 file. Four model sequences differed from the
alignment. Two sequences had insertions within the FAS1-4 window and one
had missing FAS1-3 sites. These three contributed only to FAS1-1/2.
See `afdb_coverage.csv`, `afdb_measurements.csv` and `afdb_summary.csv`
under `results/tandems/`.

`both_ATNGV.csv` restricts the comparison to 95 sequences with ATNGV in
both FAS1-2 and FAS1-4 and all four aligned upstream sites occupied.
Of these, 85 have exact-sequence models passing both confidence screens.
Each tandem requires pLDDT ≥90 at all seven sites and PAE ≤5 Å in both
directions from the upstream site to its internal partner and each window
residue. `paired_distances.csv` reports counts at three distance cutoffs.
The same 85 models appear in both panels of the tandem figure.

## Distances

The CO columns use the nearest candidate donor atom to the backbone O of
the first window residue. The donor set includes Gln NE2, His ND1 and NE2,
Lys NZ, Tyr OH and Arg NE, NH1 and NH2. The internal columns use the same
atoms against the aligned Asn OD1 or Glu OE1/OE2. The backbone columns use
the upstream backbone N against the same side-chain oxygens. Distances are
in Å. Each digit of a contact pattern indicates whether the nearest pair
of heavy atoms is closer than 5 Å, in window order.

In all 15 paired models lacking the short contact to the first Ala in
FAS1-2, the upstream residue still lies within 5 Å of the second residue.
Five of these 15 have Gln at the position aligned to 201. His tautomer,
hydrogen orientation, mobility and energetics are unresolved. Models can
share structural templates and sequence information. Species share ancestry.
The counts are descriptive.
