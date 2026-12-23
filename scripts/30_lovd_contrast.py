#!/usr/bin/env python3
"""Compare curated and LOVD-only variant counts."""
import csv, os, re
from scipy.stats import chi2_contingency

os.chdir(os.path.dirname(os.path.abspath(__file__)))
DOMAINS = [
    ("EMI/CROPT", 43, 102),
    ("FAS1-1", 103, 236),
    ("FAS1-2", 240, 371),
    ("FAS1-3", 375, 498),
    ("FAS1-4", 502, 632),
]
HOTSPOTS = [(124, 124), (548, 561), (615, 631)]
SKIP_ZYGOSITY = {"compound", "non-missense"}


def domain_of(p):
    for name, lo, hi in DOMAINS:
        if lo <= p <= hi:
            return name
    return "outside"


def in_hotspot(p):
    return any(lo <= p <= hi for lo, hi in HOTSPOTS)


lovd_v = {
    r["variant"]: int(r["pos"]) for r in csv.DictReader(open("../data/lovd_not_in_kheir.csv"))
}
kheir_v = {
    r["variant"]: int(r["variant"][1:-1])
    for r in csv.DictReader(open("../data/kheir_table1.csv"))
    if r["zygosity"] not in SKIP_ZYGOSITY and re.fullmatch(r"[A-Z]\d+[A-Z]", r["variant"] or "")
}
lovd = list(lovd_v.values())
kheir = list(kheir_v.values())

rows = []
print(f"distinct protein changes: curated {len(kheir)}, LOVD-only {len(lovd)}")
print(f"{'domain':10s} {'curated':>8s} {'LOVD-only':>10s}")
for name, lo, hi in DOMAINS:
    k = sum(1 for p in kheir if lo <= p <= hi)
    l = sum(1 for p in lovd if lo <= p <= hi)
    rows.append({"domain": name, "curated": k, "lovd_only": l})
    print(f"{name:10s} {k:8d} {l:10d}")
k_out = sum(1 for p in kheir if domain_of(p) == "outside")
l_out = sum(1 for p in lovd if domain_of(p) == "outside")
rows.append({"domain": "outside the five", "curated": k_out, "lovd_only": l_out})
print(f"{'outside':10s} {k_out:8d} {l_out:10d}")

tab = [[r["curated"] for r in rows[:5]], [r["lovd_only"] for r in rows[:5]]]
chi2, p, dof, _ = chi2_contingency(tab)
print(
    f"\ndomain distribution differs between the two sets: "
    f"chi-square {chi2:.1f}, {dof} df, p = {p:.3g}"
)

kh = sum(1 for p_ in kheir if in_hotspot(p_))
lh = sum(1 for p_ in lovd if in_hotspot(p_))
print(
    f"in the three hotspots (124, 548-561, 615-631): "
    f"curated {kh}/{len(kheir)} = {kh / len(kheir):.0%}, "
    f"LOVD-only {lh}/{len(lovd)} = {lh / len(lovd):.0%}"
)
rows.append({"domain": "in a hotspot", "curated": kh, "lovd_only": lh})
rows.append({"domain": "total positions", "curated": len(kheir), "lovd_only": len(lovd)})

with open("../results/lovd_contrast.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["domain", "curated", "lovd_only"])
    w.writeheader()
    w.writerows(rows)
print("wrote results/lovd_contrast.csv")
