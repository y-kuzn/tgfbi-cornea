# Three copies of one pentapeptide, one disease domain: position distinguishes the copies and burial the deposits in TGFBI corneal dystrophy
Version 1.4.7 labels the main burial–deposit comparison as primary.
Only analysis labels and documentation have changed.

Version 1.4.6 added an exact position-level permutation test (script 67).
The original asymptotic result remains in the test inventory. Both tests
use the same ranks but different null distributions.
Script 29 omits all variants at each position in turn.

Version 1.4.5 added the reported Mann-Whitney statistics and the coefficients
of the additive log-omega model. All original result tables are unchanged.

Version 1.4.4 added two alternative assignments of G623R. Script 04 writes
`results/g623r_sensitivity.csv` with the original estimate and both alternatives.
The primary dataset and the six rules in `deposit_sensitivity.csv` are unchanged.
The two additional Fisher tests are reported with nominal two-sided p values.

Version 1.4.3 added the signed amide shift differences and the weighted nitrogen
contribution to squared CSP. All earlier CSPs and thresholds are unchanged.
The DOI for version 1.4.7 is https://doi.org/10.5281/zenodo.25181899.
An earlier release is archived at
https://doi.org/10.5281/zenodo.24444572. The Zenodo concept DOI is
https://doi.org/10.5281/zenodo.24071956. See CITATION.cff for citation metadata.

Reproduction package for Kuznietsova & Pervushin, *position distinguishes the copies
and burial the deposits in TGFBI corneal dystrophy*.

TGFBIp carries four fasciclin-1 domains, and the pentapeptide ATNGV sits at the
structurally equivalent position in three of them. All eight curated dystrophy-associated substitutions in the aligned windows
map to the fourth domain. Among 44 variants with a curated deposit phenotype,
the relative solvent accessibility at the substituted site in the wild-type structure
was below 0.10 for 25 of 34 amyloid-associated and 1 of 10 granular-associated variants
(odds ratio 23.0, Fisher p = 5.3 x 10^-4, median accessibility 0.041 against 0.442).
FAS1-3 accounts for the additional decrease in accessibility of residues 615–624
in the fixed-coordinate comparison with excised FAS1-4.


## Reproduce the analysis

Run from the unpacked directory with Python 3.13 (tested with 3.13.5). The first command installs the dependencies.

    python -m pip install -r requirements.txt
    python scripts/run_all.py --jobs 4 --figures

Omit `--figures` to run only the analyses. Omit `--jobs 4` to use one worker.
The analyses and plots run offline from the included data. The script creates
`results/` if needed. No pre-existing result tables are required.

Progress and warnings go to stderr. The final line reports run totals.
To inspect an individual analysis after the full run, use, for example:

    cd scripts
    python 04_deposit_vs_burial.py
    cd ..

To compare the tables with this release, run `python scripts/verify_release.py`.
To check all files immediately after unpacking, add `--archive`.
Table checks normalise line endings. Numerical or row-order differences
across environments can change hashes. Figure metadata may vary on export.
The offline workflow starts from archived phylogenetic fits, server outputs,
predictor scores and model files. The two PyMOL renders and the iTOL tree
are supplied inputs. See [figure mapping](figures/README.md) and [input provenance](README.txt).

For the three main TIFFs, run `python plos_print/export.py` with Arial installed.
See [print environment](plos_print/README.txt) for the font and rendering versions.

## Statistical results

The primary test compares deposit class and burial (RSA < 0.10) across the 44 variants.
Script 99 lists the primary test, sensitivity analyses and exploratory tests in
`results/test_inventory.csv`.

After the main run, use `python scripts/export_regressions.py S2_Data.csv` to
export one row per term of each distinct logistic model from scripts 16
and 39-43. The exporter uses temporary copies of the inputs. It leaves
the analysis tables unchanged. Script 66 writes `results/S3_Data.csv` (the
four-domain log-omega model) and `results/mann_whitney.csv`. The variant
and domain comparisons use the first group for U. See README.txt for details.

## Q201 and R464

| Script | Output |
|---|---|
| 60 | Arg464 contacts, CSP ranks and sensitivity to thresholds |
| 61 | Fixed-coordinate change in accessible area after side-chain atom omission |
| 62 | Side-chain to backbone atom pairs, overlapping windows and control summaries |
| 63 | Crystal contacts, sequence counts, ancestral states and model comparisons in `results/tandems/` |
| 64 | Paired AUC bootstrap in `results/auc_bootstrap.csv` |
| 65 | Cross-checks and the six chain-by-copy rows in `results/motif_contact_summary.csv` |

Start with [paired distances](results/tandems/paired_distances.csv) and
[the tandem figure](figures/tandem_comparison.pdf). Both panels use the
same 85 models with ATNGV in FAS1-2 and FAS1-4. Of 75 models with Gln at the
site aligned to 201, 70 have a side-chain N within 3.5 Å of the first Ala
carbonyl O in FAS1-2. The other 10 models carry H, K or Y and none meets
the cutoff. All 85 meet it at the Arg464-equivalent site in FAS1-3/4.
The comparisons are exploratory. See [mapping, confidence filters and atom
definitions](data/afdb_q201/README.md).

Script 62 counts candidate side-chain/backbone atom pairs within 3.5 Å at a sequence separation of at
least three residues. Proline backbone N is excluded. The alternative unit
counts each pair of residues once. Percentiles count windows with values
less than or equal to the observed count. Interdomain tallies use the
contiguous spans in script 62. These counts describe proximity only.

The source AUC summary had no random seed or executable procedure. It is
preserved in [data/reference](data/reference/README.md). Script 64 uses
20,000 stratified paired draws with a fixed seed of 42. It is an exploratory
sensitivity analysis, outside the manuscript test inventory.

## Local energetic frustration

`data/frustraevo` holds the two input packages submitted to the FrustraEvo server, an alignment
in FASTA and a flat archive of one PDB per alignment row. `A_tandem` is the sixteen FAS1 domains
of human TGFBIp, human periostin, Drosophila Fasciclin-1 and Midline fasciclin. `B_family` is the
129 domains of the family alignment whose UniProt accession has an AlphaFold model. A third
archive carries the same sixteen rows with the four TGFBIp domains taken from chain A of 5NV6
instead of a model.

`frustraevo_outputs` holds the four archived server outputs, with their job
identifiers in `job_ids.json`:

| archive | input | server job |
|---|---|---|
| `run1_ourMSA_models.zip` | A_tandem, our alignment, AlphaFold models | `FrustraEvo_20261122105217963132` |
| `run2_serverMSA_models.zip` | A_tandem, alignment rebuilt by the server | `FrustraEvo_202611221105288061` |
| `run3_ourMSA_crystal.zip` | A_tandem, TGFBIp domains from 5NV6 | `FrustraEvo_2026112211751510847` |
| `run4_family.zip` | B_family, 129 domains | `FrustraEvo_20261122111030668141` |

The reference protein was Chordata_Q15582_D4 in all four runs, so the `Num_Ref` column of the
output tables already carries Q15582 numbering and no position mapping is needed.

`scripts/55_frustraevo_analysis.py` reads those archives and reproduces every frustration number
in the paper. It needs no network. `scripts/build_frustraevo_inputs.py` regenerates the input
packages from the alignment and AlphaFold, which does need a network, so `run_all.py` leaves it
alone.

## NMR chemical-shift reanalysis

[scripts/56_nmr_csp.py](scripts/56_nmr_csp.py) reads the assignments under
[data/nmr](data/nmr/README.md) and the 5NV6 coordinates. It computes the contact
mask, the four CSP comparisons and the centered sensitivity analyses over the
112 matched positions within residues 515–633. It writes
results/TGFBI_Supplementary_Data_CSP.csv and results/nmr_csp_summary.csv
(Supplementary Table S7). The Figure S3 script reads the residue-level CSV and
draws the tandem panels with centered CSPs and the control panels with raw CSPs.

The final column of the residue-level CSV, `tandem_vs_18466_raw_15n_pct`, gives
the percentage of squared CSP contributed by the weighted ¹⁵N term in the raw
tandem comparison with BMRB 18466. `results/nmr_csp_components.csv` gives the
signed differences, CSP and percentage for both isolated WT references before
and after centering. Differences are tandem minus isolated. Centering subtracts
the median difference for each nucleus across the 112 matched positions within
each reference comparison. The percentage is 100 × (ΔN/5)² / [ΔH² + (ΔN/5)²].
It is undefined at zero CSP and depends on the weighting convention. Structural
chain identifiers apply only to the contact map.

## Structural comparisons

The runner resolves dependencies between analyses.
For each complete sequence window, RSA is the sum of residue SASAs divided
by the sum of their Tien theoretical maxima. Decreases are calculated before
rounding. The five-residue values in Supplementary Table S3 are reproduced by
scripts 19, 44 and 58. The ten-residue comparisons in scripts 34 and 58 use
the same normalization. Earlier versions used arithmetic means in scripts
19 and 34. The updated ten-residue means are in results/table2_window_rsa.csv.

Script 57 screens deposited Asn orientations. The candidate table gives
distances up to 5 Å and acceptor angles, including candidates that fail a
filter. The three-contact criterion requires one or more OD1···N pairs and
two or more ND2···O pairs within 3.5 Å and at angles of at least 90° at
OD1 or O. Sequence separation must be at least three. Proline backbone N
is excluded. Atoms are heavy atoms. Contacts compatible with this geometry
do not establish hydrogen positions, energies or occupancies. Script 59
records all FAS1-4 columns, counts and gap-excluded Shannon entropies.
The linear fit and residual ranks in entropy_residuals.csv are descriptive.
Script 59 scales residuals by their standard deviation with 131 − 2 degrees of freedom.

Script 60 maps the R464 alignment column and the five motif columns to
successive domains in TGFBIp and periostin. Distances use the nearest pair
of heavy atoms in the same chain. The primary cutoff is <5 Å. For 5NV6 A,
Script 60 reports the five aligned motif positions in arg_motif_distances.csv
and the two flanks in arg_flank_distances.csv. TGFBIp residues 619–625
(MATNGVV) align with periostin residues 615–621 (MTTNGVI).
The flanks are excluded from the five-residue motif counts.

arg464_csp.csv includes all matched amides, partners with and without the
499–501 linker, shifts and descending CSP ranks. Margins equal
CSP − (median + 3 × 1.4826 × MAD). The sensitivity table uses 2.5, 3 and 3.5 as multipliers.
The 12 rows combine two references, two centering options and three multipliers.
The two references share the tandem assignments. Centering and changing
thresholds are sensitivity analyses. The Arg-specific comparison is exploratory.
The periostin structures supply a structural comparison only.

Script 61 uses fixed coordinates of 5NV6 A and B. It omits CG, CD, NE, CZ,
NH1 and NH2 of Arg464 from the 375–635 pair, retaining CB. For each window
the restored fraction is (SASA after omission − SASA of pair) divided by
(SASA of isolated 502–635 − SASA of pair). Zero denominators are left blank.
The calculation uses a 1.4 Å probe, 100 points per atom and a 960-point
sensitivity run. Overlapping occlusion by other atoms persists. These
geometric differences provide no estimate of structural relaxation,
mutation energetics or the fraction of time a contact is occupied.

## Documentation

[README.txt](README.txt) has a one-line description of every script, what each one
writes, where every input came from and what was computed elsewhere.
[LICENSE.txt](LICENSE.txt) covers the code and the results.
[THIRD_PARTY.txt](THIRD_PARTY.txt) lists the inputs under `data/`, which keep their own
licences.

## Citation

Cite the paper for the findings. Use the version-specific Zenodo DOI for the exact
archive used.
