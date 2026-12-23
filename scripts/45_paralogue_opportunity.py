#!/usr/bin/env python3
"""Count possible and observed missense changes."""
import csv
import json

WINDOW = "../data/postn_motif_window_gnomad.json"
TGFBI_WINDOWS = "../results/motif_window_variants.csv"
CONSTRAINT = {
    "TGFBI": {
        "obs_mis": 839,
        "exp_mis": 877.0,
        "oe_mis": 0.957,
        "mis_z": 0.55,
        "oe_lof": 0.678,
        "loeuf": 0.858,
        "clinvar_total": 220,
        "clinvar_pathogenic": 21,
    },
    "POSTN": {
        "obs_mis": 949,
        "exp_mis": 1007.0,
        "oe_mis": 0.943,
        "mis_z": 0.78,
        "oe_lof": 0.680,
        "loeuf": 0.828,
        "clinvar_total": 117,
        "clinvar_pathogenic": 0,
    },
}

TBL = {}
for i, a in enumerate("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"):
    TBL["TCAG"[i >> 4] + "TCAG"[(i >> 2) & 3] + "TCAG"[i & 3]] = a

w = json.load(open(WINDOW))
assert w["window_sequence"] == "".join(
    TBL[c] for c in w["codons"]
), "the shipped codons do not translate to the stated window sequence"
assert w["stop"] - w["start"] + 1 == 15, "the motif window is not fifteen contiguous bases"

possible = 0
for cod in w["codons"]:
    wt = TBL[cod]
    possible += len(
        {
            TBL[cod[:i] + b + cod[i + 1 :]]
            for i in range(3)
            for b in "ACGT"
            if b != cod[i] and TBL[cod[:i] + b + cod[i + 1 :]] not in (wt, "*")
        }
    )
mis = [v for v in w["variants"] if v["kind"] == "missense"]
carried = [v for v in mis if v["allele_count"] > 0]
gly = [v for v in mis if v["protein_change"][0] == "G"]
carried_subs = {v["protein_change"] for v in carried}

rows = []
for r in csv.DictReader(open(TGFBI_WINDOWS)):
    rows.append(
        {
            "protein": "TGFBI",
            "window": r["codons"],
            "motif": r["motif"],
            "possible_missense": int(r["missense_sites_possible"]),
            "gnomad_missense": int(r["gnomad_missense"]),
            "dystrophy_variants": int(r["dystrophy"]),
        }
    )
rows.append(
    {
        "protein": "periostin",
        "window": f"{w['window_protein'][0]}-{w['window_protein'][1]}",
        "motif": w["window_sequence"],
        "possible_missense": possible,
        "gnomad_missense": len(carried_subs),
        "dystrophy_variants": 0,
    }
)
for r in rows:
    r["missense_per_possible"] = round(r["gnomad_missense"] / r["possible_missense"], 3)

with open("../results/paralogue_opportunity.csv", "w", newline="") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
    wr.writeheader()
    wr.writerows(rows)

print("gene level, gnomAD r4 constraint and ClinVar:\n")
print(
    f"{'gene':7s} {'obs mis':>8s} {'exp mis':>8s} {'o/e':>6s} {'LOEUF':>6s}"
    f" {'ClinVar':>8s} {'pathogenic':>11s}"
)
for g, c in CONSTRAINT.items():
    print(
        f"{g:7s} {c['obs_mis']:8d} {c['exp_mis']:8.0f} {c['oe_mis']:6.3f} {c['loeuf']:6.3f}"
        f" {c['clinvar_total']:8d} {c['clinvar_pathogenic']:11d}"
    )

print(f"\nwindow level, {w['dataset']} on chr{w['chrom']}:{w['start']}-{w['stop']}\n")
print(
    f"{'protein':10s} {'window':9s} {'motif':6s} {'possible':>9s} {'observed':>9s}"
    f" {'per possible':>13s} {'dystrophy':>10s}"
)
for r in rows:
    print(
        f"{r['protein']:10s} {r['window']:9s} {r['motif']:6s} {r['possible_missense']:9d}"
        f" {r['gnomad_missense']:9d} {r['missense_per_possible']:13.3f}"
        f" {r['dystrophy_variants']:10d}"
    )
print("\nperiostin window, every missense record:")
for v in mis:
    note = "  (no observed carrier)" if v["allele_count"] == 0 else ""
    print(f"   {v['protein_change']:7s} allele count {v['allele_count']:3d}{note}")

tg4 = next(r for r in rows if r["motif"] == "ATNGV" and r["dystrophy_variants"] > 0)
po = rows[-1]
assert (
    po["missense_per_possible"] >= tg4["missense_per_possible"]
), "Check paralogue opportunity results"
assert len(gly) >= 1, "no variant now falls on the constrained glycine"
assert (
    CONSTRAINT["POSTN"]["clinvar_pathogenic"] == 0
), "Expected zero pathogenic ClinVar entries for POSTN"
print(
    f"\nPeriostin motif:"
    f" {len(carried_subs)} distinct observed missense substitutions of {possible}"
    f" reachable by one base change"
    f" ({po['missense_per_possible']:.3f})."
    f"\nTGFBIp FAS1-4 fraction"
    f" ({tg4['missense_per_possible']:.3f})."
)
print(
    f"{len(carried_subs)} distinct observed substitutions among {len(mis)} missense records."
    f" Records at glycine: {len(gly)}."
)
print("wrote results/paralogue_opportunity.csv")
