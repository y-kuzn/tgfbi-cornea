# TGFBI corneal dystrophy

**Yevheniia Kuznietsova & Konstantin Pervushin**  
School of Biological Sciences, Nanyang Technological University, Singapore

[Preprint on bioRxiv](https://www.biorxiv.org/content/10.64898/2026.12.20.775549v1) · [Zenodo archive · v1.4.7](https://doi.org/10.5281/zenodo.25181899) · [Reproduction guide](../README.md#reproduce-the-analysis)

The same five amino acids, **ATNGV**, occur at equivalent positions in three of the four FAS1 domains of TGFBIp. In our curated dataset, all eight dystrophy-associated substitutions within these aligned windows fall in just one domain, FAS1-4.

![Figure 1. Aligned FAS1 domains, variant counts in the four windows and inferred ancestral sequences.](../figures/fig3_motif.png)

We also asked whether the burial of a residue in the wild-type protein is associated with the type of deposit reported for variants at that position.

## Figures and data

| Figure | Plotting code | Selected data |
|:---|:---|:---|
| [1 · Motif copies and ancestral states](../figures/fig3_motif.pdf) | [fig3_motif.py](../figures/fig3_motif.py) | [Variant counts](../results/motif_window_variants.csv) |
| [2 · Interdomain shielding](../figures/fig5_structure.pdf) | [fig5_structure.py](../figures/fig5_structure.py) | [Accessibility profile](../results/fas14_rsa_profile.csv) |
| [3 · Residue burial and deposit class](../figures/fig4_burial.pdf) | [fig4_burial.py](../figures/fig4_burial.py) | [Variant data](../results/figure_variants.csv) |

[Supplementary figures](../figures/README.md) · [Analysis scripts](../scripts/) · [Results](../results/) · [Input provenance](../README.txt)

## Reproducing the analysis

The [original guide](../README.md#reproduce-the-analysis) covers the Python environment, offline workflow and verification of the archived tables. The [test inventory](../results/test_inventory.csv) distinguishes the primary comparison from sensitivity and exploratory analyses.

## Citation and licensing

For the findings, cite [*Three copies of one pentapeptide, one disease domain: position distinguishes the copies and burial the deposits in TGFBI corneal dystrophy*](https://www.biorxiv.org/content/10.64898/2026.12.20.775549v1). For the reproduction package, cite [Zenodo v1.4.7](https://doi.org/10.5281/zenodo.25181899) using [CITATION.cff](../CITATION.cff).

The [licence terms](../LICENSE.txt) cover code under MIT and results and documentation under CC BY 4.0. [Third-party inputs](../THIRD_PARTY.txt) retain their original licences.
