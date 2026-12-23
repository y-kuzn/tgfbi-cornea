TGFBI reproduction bundle
=========================

Input data, analysis code and output tables behind the computational results of the
paper. The analyses and plotting run offline after dependency installation.

    data/                 alignments, structures, domain boundaries, variant tables
    scripts/              the analysis
    results/              the tables the scripts produce
    figures/              the figure code and the inputs each panel reads
    hpc_outputs/          IQ-TREE and HyPhy output, unmasked alignment
    hpc_outputs_masked/   the same after alignment masking
    hpc_outputs_matched/  the 62-species run shared by TGFBI and periostin
    hpc_outputs_insect/   the two Drosophila tandems used as architecture controls
    hpc_outputs_genetree/ the gene-tree topology test
    hpc_outputs_postn114/ the 114-species periostin run
    frustraevo_outputs/   the four archives returned by the FrustraEvo server

Figure code is shipped here, in figures/, and is part of this release rather than a
separate deposit. figures/README.md says which script draws which published panel.
Licensing is in LICENSE.txt; the third-party inputs under data/ and inside
frustraevo_outputs/ keep their own licences and are listed with their sources in
THIRD_PARTY.txt.


Environment
-----------

    conda env create -f environment.yml && conda activate tgfbi-repro
    # or:  pip install -r requirements.txt

Tested with Python 3.13.5 and the versions in requirements.txt.


Running
-------

    python scripts/run_all.py --jobs 4 --figures
    python scripts/verify_release.py

The runner executes the numbered scripts in dependency order and stops on error.
The runner reports progress and warnings on stderr and run totals on stdout.
For numerical output from an individual analysis, run it from scripts/ after
its dependencies have finished. For example:

    cd scripts
    python 04_deposit_vs_burial.py
    cd ..

Use --jobs 1 for sequential execution. Script 99 compiles the manuscript test
inventory last. The NMR, tandem and bootstrap controls are separate analyses.
Script 63 uses cached AFDB files. The optional fetch_afdb.py takes a new output
directory outside this package.

Two scripts take --refetch, which re-queries a live service and reports any drift
without overwriting the shipped copy: 10_titin_repeats.py for the titin sequence and
33_postn_qc_check.py for the periostin orthologue lengths. Neither is needed to
reproduce anything. fetch_outgroup.py does need a network, and an NCBI contact address
in NCBI_EMAIL; its output is shipped, so it does not need to be run.



Logistic regression output
--------------------------

    python scripts/export_regressions.py S2_Data.csv

Run after the analyses. The optional export repeats the six scripts in a
temporary directory and uses script 41's fit function for each CamSol measure.
The RSA-only model is listed once. Each row contains a single coefficient.
Amyloid = 1, granular = 0. The unit of analysis is a variant.

beta, se, ci95_low, ci95_high: log-odds coefficient, model-based standard
error and 95% Wald interval. p_wald is two-sided and nominal. It tests a
single coefficient. Table 1 uses likelihood-ratio tests of nested models.
Model-level fields give counts, log likelihoods and McFadden's pseudo-R2.

RSA and conservation are fractions. FAS1_4 = 1 for positions 502-632.
CamSol changes and the Kyte-Doolittle hydrophobicity change are mutant
minus wild type. mCSM_ddG is in kcal/mol. AlphaMissense is the raw score.
The seven-residue CamSol window is the measure in Table 1. Whole-protein,
single-position and hydrophobicity models are additional comparisons.

For compatibility, these original summary files retain their layouts:
  16  In chemistry_vs_burial.csv, logit rows contain beta, SE and Wald p.
  39  In burial_vs_conservation.csv, logL rows contain logL and pseudo-R2.
      Spearman rows give rho and p. LR rows give LR, df and p.
  40  In peptide_and_domain_control.csv, a blank line separates subset
      counts from the model summary. LR rows give the statistic and p.
  42, 43  In stability_control.csv and predictor_control.csv the last field
      of logL rows holds pseudo-R2. For LR rows it holds the test p value.

Scripts
-------

01_conservation.py
    Per-position conservation of TGFBIp from the 126-ortholog MAFFT alignment.
    -> aligner_comparison.csv, conservation.csv

02_ancestral.py
    Ancestral sequences of TGFBIp domains at six depths, with an artefact screen.
    -> ancestral_domains.csv, ancestral_fas14_ladder.fasta

03_burial.py
    Solvent accessibility of FAS1-4 residues, isolated domain vs assembled protein.
    -> burial.csv

04_deposit_vs_burial.py
    Association between residue accessibility and corneal deposit type.
    -> deposit_by_position.csv, deposit_sensitivity.csv, deposit_vs_burial.csv
    The primary classification follows the phenotype column of Kheir et al.,
    Table 1. EMBD (L559V) is read as EBMD. CD map-like (G623R) remains
    unassigned. Two sensitivity analyses assign G623R to each group in turn.
    -> g623r_sensitivity.csv

05_masking_check.py
    Alignment masking as a robustness check on the per-domain selection results.
    -> masking_check.csv

06_quality_screen.py
    The alignment-quality screen: which species-windows were masked, and why.
    -> alignment_qc.csv

08_paralog.py
    Sequence identity between TGFBIp and periostin by domain and segment.
    -> stdout only

09_interface.py
    FAS1-4 accessibility with and without neighbouring domains.
    -> fas13_rsa_by_assembly.csv, fas14_rsa_by_assembly.csv

10_titin_repeats.py
    Repeat divergence in TGFBI on a scale set by titin.
    -> titin_vs_tgfbi_repeats.csv

11_domain_pairs.py
    Pairwise identity between the four FAS1 domains of one protein.
    -> fas1_pair_identity.csv, intra_domain_identity.csv

12_ancestral_ladder.py
    The motif through time: what the reconstructed ancestors carried.
    -> fas14_ancestral_ladder.csv

13_figure_inputs.py
    Generate shared input tables for the figures.
    -> fas14_rsa_profile.csv, figure_variants.csv

14_motif_windows.py
    Variation at the motif and at its structurally equivalent positions.
    -> gnomad_motif_windows.csv, motif_window_variants.csv

15_paralog_omega.py
    Per-domain omega for TGFBI and periostin on the species they share.
    -> paralog_omega_matched.csv

16_chemistry_vs_burial.py
    A chemical descriptor of the substitution, tested against burial.
    -> chemistry_correlation.csv, chemistry_vs_burial.csv

17_chain_comparison.py
    The two copies of the protein in 5NV6, compared.
    -> chain_comparison.csv

19_domain_anchoring.py
    Domain burial, cysteine counts and ATNGV accessibility.
    -> cysteines_by_domain.csv, domain_anchoring.csv, motif_burial_by_copy.csv

20_paralogue_contrast.py
    Sequence identity and cysteine counts in TGFBIp and periostin.
    The CSV label "fibril core 571-588" denotes the MS fragment within the
    modelled 9OEK segment (569-609). See script 24.
    -> cysteines_matched_species.csv, paralogue_contrast.csv,
       paralogue_contrast_nulls.csv

22_structure_robustness.py
    The structural measurements repeated on every deposited full-length structure.
    -> anchoring_across_structures.csv, deposit_across_structures.csv

23_tail_disorder.py
    The unmodelled C-terminal tail: packed module or disordered extension.
    -> tail_disorder.csv

24_fibril_cores.py
    Ordered cores and construct boundaries of the deposited TGFBIp fibril structures.
    -> fibril_cores.csv

25_domain_clades.py
    Relatedness of the four FAS1 domains of the two chordate paralogues.
    -> domain_clades.csv

26_paralog_identity.py
    Amino-acid identity to human, per domain, for both paralogues.
    -> paralog_identity_matched.csv

27_omega_intervals.py
    Per-domain omega with profile intervals, and a test of the paralogue difference.
    -> paralog_omega_ci.csv

28_constraint_vs_structure.py
    Selective constraint inside FAS1-4, by structural class.
    -> constraint_vs_structure.csv

29_hotspot_robustness.py
    Repeat the variant analysis after omitting each position or region.
    -> hotspot_robustness.csv

30_lovd_contrast.py
    Why the LOVD entries are not a held-out test set.
    -> lovd_contrast.csv

31_tandem_profiles.py
    Profile of selective constraint along the FAS1 array in four proteins.
    -> four_protein_shape_tests.csv, tandem_omega_ci.csv, tandem_profiles.csv

32_omega_decomposition.py
    Each per-domain constraint profile split into nonsynonymous and synonymous parts.
    -> four_protein_omega.csv, omega_decomposition.csv, saturation_check.csv

33_postn_qc_check.py
    Check the periostin alignment-QC figures quoted in the Methods.
    -> postn_qc_check.csv

34_paralogue_structure.py
    Motif accessibility and domain contacts in the two paralogues.
    -> motif_occlusion_paralogue.csv, paralogue_structure.csv

35_descent_vs_position.py
    Constraint against a domain's ancestry and against its place in the array.
    -> descent_vs_position.csv

36_fel_matched.py
    Per-site selection across the matched partitions of both paralogues.
    -> fel_constrained_fraction.csv, fel_matched_sites.csv

37_outgroup_motif.py
    The ATNGV motif across outgroup tandems, by literal string match.
    -> outgroup_domain_scan.csv, outgroup_motif_scan.csv

38_genetree_tests.py
    Gene-tree bipartitions and topology tests.
    -> genetree_au_test.csv, genetree_bipartitions.csv

39_burial_vs_conservation.py
    Association of residue burial with deposit class after accounting for conservation.
    -> burial_vs_conservation.csv

40_peptide_and_domain_control.py
    Burial and deposit class by domain and peptide location.
    -> peptide_and_domain_control.csv, peptide_and_domain_tests.csv

41_solubility_control.py
    Predicted solubility, residue burial and deposit class.
    -> solubility_control.csv, solubility_control_tests.csv

42_stability_control.py
    Predicted folding stability against deposit class, and the main test on mCSM's own
    RSA.
    -> stability_control.csv, stability_control_tests.csv

43_predictor_control.py
    AlphaMissense on the dystrophy variants.
    -> predictor_control.csv, predictor_control_tests.csv

44_motif_copies.py
    Backbone geometry and accessibility of the three ATNGV copies.
    -> motif_copies.csv

45_paralogue_opportunity.py
    Observed and possible missense substitutions in the paralogues.
    -> paralogue_opportunity.csv

46_fel_occupancy.py
    FEL estimates at two alignment occupancy thresholds.
    -> fel_occupancy.csv, fel_occupancy_summary.csv

47_domain_interfaces.py
    Buried surface area between every pair of FAS1 domains in TGFBIp.
    -> domain_interfaces.csv

48_slot_contrasts.py
    Within-protein domain contrasts in constraint, all six pairs, both proteins.
    -> slot_contrasts.csv

49_outgroup_motif_positional.py
    Outgroup sequences at positions aligned to human ATNGV.
    -> outgroup_motif_positional.csv

50_motif_copy_conservation.py
    Conservation of the three motif copies, compared within species.
    -> motif_copy_conservation.csv, motif_glycine_column.csv

51_species_sets_and_qc.py
    The three species sets, and the quality screen applied to both genes alike.
    -> matched_qc_symmetric.csv, species_sets.csv

52_isolated_domain_structures.py
    The motif window in every available isolated-domain structure.
    -> isolated_domain_structures.csv

53_isolated_domain_control.py
    Variant-level accessibility after domain excision and the primary sensitivity test.
    -> isolated_domain_control.csv, isolated_domain_control_tests.csv,
       isolated_domain_control_summary.csv

54_periostin_tail.py
    Periostin terminal region and domain-level prediction confidence.
    -> periostin_tail.csv

55_frustraevo_analysis.py
    FrustraEvo results from the archived runs.
    -> frustraevo_per_position.csv, frustraevo_motif_column.csv, frustraevo_tests.csv

56_nmr_csp.py
    Backbone amide CSPs for the tandem, two wild-type references and R555W.
    -> TGFBI_Supplementary_Data_CSP.csv, nmr_csp_summary.csv, nmr_csp_components.csv

57_asparagine_stitch.py
    Asn to backbone geometry including candidates within 5 Å.
    -> asparagine_stitch_bonds.csv, asparagine_stitch_summary.csv, asparagine_contact_screen.csv

58_motif_window_accessibility.py
    Area-weighted window RSA and cross-checks against scripts 19, 34 and 44.
    -> motif_window_accessibility.csv, table2_window_rsa.csv

59_stitch_conservation_vs_burial.py
    Residue counts, Shannon entropy and RSA for all 131 FAS1-4 positions.
    -> stitch_conservation_vs_burial.csv, entropy_residuals.csv

60_arg_contact_csp.py
    Interdomain contacts, aligned neighboring domains and amide CSP sensitivity.
    -> arg_motif_distances.csv, arg_flank_distances.csv, arg464_csp.csv,
       arg464_csp_thresholds.csv,
       arg_contact_conservation.csv, atngv_interdomain_contacts.csv, aligned_domain_pair_distances.csv

61_arg464_surface.py
    Fixed-coordinate SASA after omitting distal Arg464 side-chain atoms.
    -> arg464_surface.csv

62_sidechain_to_backbone_control.py
    Count atom and residue pairs per five-residue window.
    -> sidechain_backbone_pairs.csv, sidechain_backbone_windows.csv,
       sidechain_backbone_control.csv

63_compare_tandems.py
    Compare Q201 and R464 in both proteins, crystal structures and models.
    -> tandems/{sequence_pairs,crystals,ancestral_positions,tree_steps}.csv
    -> tandems/{afdb_coverage,afdb_measurements,afdb_summary}.csv
    -> tandems/{both_ATNGV,paired_distances}.csv

64_auc_bootstrap.py
    Resample both scores on the same variants within deposit class.
    -> auc_bootstrap.csv

65_motif_contacts.py
    Check both tandems and join contacts to area-weighted window RSA.
    -> motif_contact_summary.csv

66_report_statistics.py
    -> S3_Data.csv, mann_whitney.csv
    S3 Data uses the eight matched FAS1 estimates in paralog_omega_ci.csv.
    The intercept refers to POSTN FAS1-1. Other terms are changes in log
    omega relative to POSTN or FAS1-1, conditional on the additive model.
    Script 27 uses the same contrasts and inverse-variance weights.
    The estimated variances are treated as fixed. The covariance matrix is
    the inverse of X'WX. The two-sided coefficient tests and 95% intervals
    use the normal approximation. The column neg_log10_p_wald preserves
    values too small for some CSV readers. Q, df_Q and p_Q describe the
    single test of residual heterogeneity. The same test appears on each row.
    The Wald statistics in S2 and S3 describe model terms. They do not
    add comparisons to the study's original test inventory.
    The rank tests are two-sided with average ranks for ties, tie-adjusted
    variance and continuity correction. U_1 is for group_1.

67_position_permutation.py
    -> position_permutation.csv
    Use one RSA per position with a concordant phenotype. Assign average
    ranks to ties. Enumerate every allocation of the observed group sizes
    to the positions, counting tied positions separately. The two-sided
    p value is the fraction with |U - n1*n2/2| at least as large as observed.
    U refers to the amyloid group. No RSA cutoff is used.
    The inventory retains the asymptotic Mann-Whitney result for comparison.
    These p values describe the same contrast, not independent evidence.

99_test_inventory.py
    Hypothesis tests and their roles.
    -> test_inventory.csv

Not run directly: map_columns.py maps alignment columns to human positions, and
summarise_fel.py collapses HyPhy FEL output by domain and writes fel_alpha_profile.csv.


Inputs
------

tgfbi_orthologs.fasta           126 TGFBI orthologue proteins, Ensembl Compara
tgfbi_linsi.fasta               the same, MAFFT L-INS-i, 1,094 columns
tgfbi_famsa.fasta               the same, FAMSA, 985 columns - the aligner control
tgfbi_codon.fasta               76 orthologue CDS, codon-aware, 901 codons
tgfbi_codon_masked.fasta        the same with 30 low-quality 25-codon windows gapped
tgfbi_prot.fasta                human TGFBI protein, UniProt Q15582
tgfbi_cds_*.json                CDS of the canonical transcript ENST00000442011, GRCh38
fas1_domains.fasta              22 reference FAS1 domains: all four of human TGFBI and
                                periostin, four of Drosophila fasciclin-1, and single-
                                protein sets from Deinococcus, yeast, Arabidopsis, sea
                                urchin and Mycobacterium
fas1_domains_expanded.fasta     194 FAS1 domains across kingdoms, InterPro IPR000782
fas1_domains_aln.fasta          their alignment, 355 columns
fas1_expanded_meta.csv          taxonomy and accessions for those 194 domains
fas1_reference_proteins.csv     lengths and domain spans of the reference proteins
codon_partitions.json           domain boundaries in codon-alignment coordinates
titin_ig_domains.json           162 Ig I-set boundaries on Q8WZ42, InterPro IPR013098
*.cif, *.pdb                    PDB 2VXP, 2LTB, 5NV6, 7AS7, 7ASC, 7ASG, 8HGA, 8HIA,
                                9OEK, 5YJG, 5YJH, plus the AlphaFold models of Q15582
                                (with its predicted aligned error) and Q15063
kheir_table1.csv                variant, phenotype, zygosity and source report, re-
                                extracted from table 1 of Kheir et al., Hum Mutat 2019
lovd_not_in_kheir.csv           the 111 LOVD missense entries absent from that table
gnomad_gene_constraint.csv      gnomAD v4 whole-gene constraint for TGFBI and POSTN
gnomad_windows_raw.json         gnomAD v4 regional variant responses for the four motif
                                windows
postn_motif_window_gnomad.json  the same for the periostin motif window
alphamissense_Q15582.tsv        the AlphaMissense release filtered to Q15582
camsol_intrinsic_tgfbi.tsv      CamSol output as the server returned it
mcsm_stability_5nv6.tsv         mCSM output as the server returned it
postn_orthologue_lengths.csv    periostin orthologue lengths, Ensembl
outgroup_proteins.fasta         147 deuterostome proteins for the outgroup survey
outgroup_summary.csv            their species, lengths and accessions
afdb_q201/                     AFDB v6 coordinates, PAE and SHA-256 manifest
reference/                     source bootstrap summary and provenance
nmr/                           tandem HN/N assignments from Kang et al. and three
                                complete BMRB STAR files. See data/nmr/README.md.


What was run elsewhere
----------------------

The trees, ancestral states and HyPhy fits in hpc_outputs/ were produced on Linux with
IQ-TREE v3.1.4, HyPhy v2.5.103 and MAFFT v7.526, driven by run_phylo.sh and
rerun_masked.sh. The per-domain MG94xREV fits with profile intervals in
hpc_outputs_matched/fitmg94/ come from run_fitmg94.sh, which runs the HyPhy team's
FitMG94 analysis (FitMG94.bf, from veg/hyphy-analyses) once per partition. The Python
scripts read these outputs and do not rerun them.

hpc_outputs_insect/ holds the two architecture-matched controls: Drosophila fasciclin-1
across 41 species and midline fasciclin across 42, each with its codon alignment,
partitions, tree and one MG94xREV fit per domain.

06_quality_screen.py is the screen that chose the masked windows. It rebuilds
data/tgfbi_codon_masked.fasta from the unmasked alignment and checks the result against
the file the fits actually used.

Masking applies to one analysis only. The 76-species TGFBI run was fitted twice, once on
the unmasked codon alignment and once with the 30 flagged windows gapped; the comparison
in results/masking_check.csv is what bounds the effect on omega. The 62-species run that
TGFBI and periostin share, in hpc_outputs_matched/, uses the unmasked alignment of both
genes, so no masked-against-unmasked contrast exists for it. The n_windows_masked column
of results/matched_qc_symmetric.csv reports how many windows the matched screen would flag
in that alignment; it is a quality figure, not a record of windows that were removed.

The ancestral reconstruction behind the Figure 1c ladder is hpc_outputs/tgfbi_asr.state.gz,
with its report hpc_outputs/tgfbi_asr.iqtree, and that report disagrees with the console
log. Read the model off the report, not the log. The report does not merely label itself
JTT+I+R4; its parameter block is that model fitted - rate heterogeneity Invar+FreeRate
with four categories, an invariable-site proportion of 0.0967 and free rates 0.1813,
0.7768, 1.8516 and 3.8964. An LG+G4 fit would print one gamma shape and no invariable
fraction, so the deposited file cannot have come from the LG+G4 command. Its tree
log-likelihood, -31,476.203, sits beside -31,476.189 for the ML tree in tgfbi_ml.iqtree.

run_phylo.log.gz contains exactly one reconstruction command, and it is the LG+G4 one:
no shipped file corresponds to it. The log is in the same position for the trees - its
FAS1 likelihood is -39,634.678 against -39,639.744 in fas1_ml.iqtree. The log records an
execution of the pipeline whose outputs were not the ones deposited here; it is kept for
the environment and the command sequence, and it is not the provenance of any file in
hpc_outputs/.

Window RSA is calculated by window_rsa.py from summed SASA and summed theoretical
maxima. For the aligned five-residue windows, scripts 44 and 58 use contiguous spans
and script 19 uses UniProt spans. Script 58 checks agreement to three decimals
across both chains. For the ten-residue comparison in Table 2, the mean decrease
is calculated across chains or entries before rounding. See README.md.

The FrustraEvo results were computed on the group's web server, not here.
frustraevo_outputs/ holds the four archives it returned, and 55_frustraevo_analysis.py
reads them; nothing in this package re-runs the server.


Archived inputs
---------------

The analyses rebuild the contents of results/ from the included inputs. IQ-TREE
and HyPhy fits, FrustraEvo archives, predictor scores, model files, database
responses and pre-rendered structure panels are upstream inputs.

The original unmasked fel_all.json is unavailable. Script 28 uses the derived
per-codon profile archived as hpc_outputs/fel_alpha_profile.csv. The per-domain
summaries are in hpc_outputs/ and hpc_outputs_masked/. The masked FEL output
must not be substituted for the unmasked profile.

The bootstrap source summary is in data/reference/. The new seeded calculation
and the input summary have separate file names and provenance.
