#!/usr/bin/env python3
"""Count variation across aligned five-residue windows."""
import csv, json, os, re
from scipy.stats import chi2_contingency

os.chdir(os.path.dirname(os.path.abspath(__file__)))
from Bio.Seq import Seq

WINDOWS = {"FAS1-1": (224, 228), "FAS1-2": (359, 363), "FAS1-3": (486, 490), "FAS1-4": (620, 624)}
SKIP_ZYGOSITY = {"compound", "non-missense"}

ref = json.load(open("../data/tgfbi_cds_ENST00000442011.json"))
cds = ref["cds"]
gpos = [p for a, b in ref["cds_segments"] for p in range(a, b + 1)]
assert len(gpos) == len(cds) == ref["cds_length"], "CDS segments do not match the sequence"
g2i = {g: i for i, g in enumerate(gpos)}
protein = str(Seq(cds).translate())


def codon_of(aa):
    """Map a one-based residue number to three zero-based CDS offsets."""
    return [(aa - 1) * 3 + k for k in range(3)]


for name, (lo, hi) in WINDOWS.items():
    assert protein[lo - 1 : hi] in ("ATNGV", "GRYGT"), (name, protein[lo - 1 : hi])

raw = json.load(open("../data/gnomad_windows_raw.json"))
rows, checked, n_indel = [], 0, 0
for name, (lo, hi) in WINDOWS.items():
    offsets = {o: aa for aa in range(lo, hi + 1) for o in codon_of(aa)}
    changes = {}
    for v in raw[name]["variants"]:
        i = g2i.get(v["pos"])
        if i is None or i not in offsets:
            continue
        assert cds[i] == v["ref"][0], f"reference mismatch at {v['pos']}: {cds[i]} vs {v['ref']}"
        checked += 1
        if len(v["ref"]) != 1 or len(v["alt"]) != 1:
            n_indel += 1
            continue
        aa = offsets[i]
        start = (aa - 1) * 3
        codon = list(cds[start : start + 3])
        codon[i - start] = v["alt"]
        new = str(Seq("".join(codon)).translate())
        old = protein[aa - 1]
        if new == old or new == "*":
            continue  # Skip synonymous and stop-gain substitutions.
        ac = sum((v[k] or {}).get("ac", 0) or 0 for k in ("exome", "genome"))
        an = max((v[k] or {}).get("an", 0) or 0 for k in ("exome", "genome"))
        key = f"{old}{aa}{new}"
        prev = changes.get(key, (0, 0))
        changes[key] = (prev[0] + ac, max(prev[1], an))
    # Count amino acid changes once, even if several SNVs produce them.
    reachable = set()
    for aa in range(lo, hi + 1):
        start = (aa - 1) * 3
        for k in range(3):
            for b in "ACGT":
                if b == cds[start + k]:
                    continue
                codon = list(cds[start : start + 3])
                codon[k] = b
                t = str(Seq("".join(codon)).translate())
                if t != protein[aa - 1] and t != "*":
                    reachable.add((aa, t))
    # Exclude records with zero total allele count.
    observed = {k: v for k, v in changes.items() if v[0] > 0}
    for k in observed:
        assert (int(k[1:-1]), k[-1]) in reachable, f"{name}: {k} needs more than one base change"
    rows.append(
        {
            "copy": name,
            "codons": f"{lo}-{hi}",
            "motif": protein[lo - 1 : hi],
            "chr5_start": gpos[codon_of(lo)[0]],
            "chr5_stop": gpos[codon_of(hi)[2]],
            "gnomad_missense": len(observed),
            "missense_sites_possible": len(reachable),
            "total_ac": sum(a for a, _ in observed.values()),
            "max_af": round(max((a / n for a, n in observed.values() if n), default=0), 8),
            "n_singletons": sum(1 for a, _ in observed.values() if a == 1),
            "gnomad_variants": ";".join(sorted(observed)),
        }
    )

dys = {w: set() for w in WINDOWS}
for r in csv.DictReader(open("../data/kheir_table1.csv")):
    if r["zygosity"] in SKIP_ZYGOSITY or not re.fullmatch(r"[A-Z]\d+[A-Z]", r["variant"] or ""):
        continue
    pos = int(r["variant"][1:-1])
    for w, (lo, hi) in WINDOWS.items():
        if lo <= pos <= hi:
            dys[w].add(r["variant"])
for r in rows:
    r["dystrophy"] = len(dys[r["copy"]])
    r["dystrophy_variants"] = ";".join(sorted(dys[r["copy"]]))

print(
    f"{'copy':8s} {'codons':9s} {'seq':6s} {'gnomAD':>7s} {'of':>4s} {'single':>7s} "
    f"{'maxAF':>9s} {'dystrophy':>10s}"
)
for r in rows:
    print(
        f"{r['copy']:8s} {r['codons']:9s} {r['motif']:6s} {r['gnomad_missense']:>7d} "
        f"{r['missense_sites_possible']:>4d} {r['n_singletons']:>7d} "
        f"{r['max_af']:>9.2e} {r['dystrophy']:>10d}   {r['dystrophy_variants']}"
    )
print(
    f"\nall {checked} gnomAD reference alleles matched the CDS base; "
    f"{n_indel} indels were left out of the counts"
)

obs = [[r["gnomad_missense"], r["missense_sites_possible"] - r["gnomad_missense"]] for r in rows]
chi2, p, dof, _ = chi2_contingency(obs)
print(
    f"homogeneity of the four windows, carried amino-acid substitutions against "
    f"the substitutions reachable by one base change: chi-square {chi2:.2f}, "
    f"{dof} df, p = {p:.3f}"
)
print("dystrophy variants: " + "/".join(str(r["dystrophy"]) for r in rows))

for path, cols in (
    ("../results/gnomad_motif_windows.csv", list(rows[0])),
    ("../results/motif_window_variants.csv", list(rows[0])),
):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
print("wrote results/gnomad_motif_windows.csv and results/motif_window_variants.csv")
