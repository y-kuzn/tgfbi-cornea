# AUC sensitivity analysis

`auc_bootstrap_original.csv` preserves the supplied summary from
`tgfbi_additions.zip` with normalised line endings. The original sampling
code and seed were unavailable. It is a reference file only.

Script 64 resamples 34 amyloid and 10 granular variants with replacement
within each class. Both scores use the same draws. The amyloid class is
positive, and higher AlphaMissense and lower RSA rank towards it.
Ties contribute one half. The difference is AUC(−RSA) minus AUC(AlphaMissense).
The 95% limits are the 2.5th and 97.5th percentiles across 20,000 draws.
The output reports the fractions below, at and above zero separately.
The two likelihood-ratio results are taken from script 43.

The original summary reported an interval of −0.138 to 0.190. With the
fixed seed 42 the interval is −0.138 to 0.188. Both point estimates round to
0.028. The original two-sided bootstrap p value has no documented tie rule.
