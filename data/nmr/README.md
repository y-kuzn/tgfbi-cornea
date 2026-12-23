# Backbone amide assignments

| Input | Source |
|---|---|
| kang2020_table1_amide.csv | Residue identities, numbering and HN/N chemical shifts transcribed from Table 1 of Kang et al., J. Korean Magn. Reson. Soc. 24 (2020), 1–8. DOI 10.6564/JKMRS.2020.24.1.001. [Article record](https://scholar.korea.ac.kr/item/6d35593c-cf8f-4dd0-ae50-dfd4d731e8c3). |
| bmr18466_3.str | Isolated wild-type FAS1-4, Underhaug, Nielsen and Runager. [BMRB 18466](https://doi.org/10.13018/BMR18466). |
| bmr18467_3.str | Isolated R555W FAS1-4, Underhaug, Nielsen and Runager. [BMRB 18467](https://doi.org/10.13018/BMR18467). |
| bmr11311_3.str | Independent isolated wild-type FAS1-4, Yoneyama et al. [BMRB 11311](https://doi.org/10.13018/BMR11311). |

The tandem CSV contains the factual HN and N values only. Empty fields represent
unavailable assignments in the source. The STAR files retain the deposited assignments.
Original publication formatting and text are available through the article record.

The script matches all four datasets over TGFBIp residues 515–633, retaining positions
with assignments for both nuclei in all four datasets. The deposited numbering of BMRB
11311 maps to Q15582 by adding 494 to the construct position. The code checks each
matched residue against the supplied Q15582 sequence and expects Trp at position 555
in the R555W entry. The measurements were collected under different solution conditions.

## Reported acquisition conditions

| Source | Construct | Buffer | NaCl | pH | Temperature | Field (MHz) |
| --- | --- | --- | --- | --- | --- | --- |
| Kang et al. (2020), p. 3 | WT FAS1-3/FAS1-4 | 20 mM Tris-HCl | 100 mM | 7.3 | 25 °C | 800, 900 |
| BMRB 18466 | WT FAS1-4 | 50 mM sodium phosphate | 100 mM | 7.4 | 300 K | 700, 800 |
| BMRB 11311 | WT FAS1-4 | 20 mM d-Tris-HCl | 100 mM | 7.0 | 296 K | 800 |
| BMRB 18467 | R555W FAS1-4 | 50 mM sodium phosphate | 100 mM | 7.4 | 300 K | 700, 800 |

BMRB 18466 and 18467 also list 50 mM arginine and 50 mM glutamate.
BMRB 11311 reports 120 mM ionic strength. The NaCl column gives the
salt concentration only. Fields are the instruments listed for each
study or entry. The BMRB-STAR files contain the complete sample records.
Comparisons across constructs also involve changes of solution conditions.
