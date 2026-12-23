#!/usr/bin/env python3
"""Summarise the original FEL run at p < 0.10."""
import json, sys, csv

fel_path = sys.argv[1] if len(sys.argv) > 1 else "fel_all.json"
partition_path = sys.argv[2] if len(sys.argv) > 2 else "codon_partitions.json"

fel = json.load(open(fel_path))
partitions = json.load(open(partition_path))["partitions"]

headers = [h[0] for h in fel["MLE"]["headers"]]
sites = list(fel["MLE"]["content"].values())[0]
i_alpha, i_beta, i_p = (headers.index(x) for x in ("alpha", "beta", "p-value"))

core = partitions.get("core_611_633")
core_first, core_last = ((core[0] - 1) // 3, core[1] // 3) if core else (None, None)
with open("../results/fel_alpha_profile.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["codon", "alpha", "beta", "in_core"])
    for i, row in enumerate(sites, 1):
        in_core = bool(core) and core_first < i <= core_last
        w.writerow([i, round(row[i_alpha], 6), round(row[i_beta], 6), in_core])
print("wrote fel_alpha_profile.csv: %d codons" % len(sites))

summary = []
for name, (nt_start, nt_end) in partitions.items():
    first, last = (nt_start - 1) // 3, nt_end // 3  # Convert nucleotide coordinates to a codon slice.
    omegas, purifying = [], 0
    for row in sites[first:last]:
        alpha, beta, pvalue = row[i_alpha], row[i_beta], row[i_p]
        if alpha > 0:  # Skip undefined omega values.
            omegas.append(beta / alpha)
            # The matched-species analysis in script 36 uses p < 0.05.
            if beta < alpha and pvalue < 0.1:
                purifying += 1
    omegas.sort()
    summary.append(
        {
            "domain": name,
            "codons": last - first,
            "n_scored": len(omegas),
            "omega_median": round(omegas[len(omegas) // 2], 4) if omegas else None,
            "omega_mean": round(sum(omegas) / len(omegas), 4) if omegas else None,
            "purifying_sites": purifying,
            "purifying_frac": round(purifying / len(omegas), 3) if omegas else None,
        }
    )

with open("../results/fel_by_domain.csv", "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=list(summary[0]))
    writer.writeheader()
    writer.writerows(summary)

print(f"{len(sites)} FEL sites -> fel_by_domain.csv")
for r in summary:
    print(
        f"{r['domain']:<13} {r['codons']:>4} codons  median {str(r['omega_median']):>7}  "
        f"mean {str(r['omega_mean']):>7}  purifying {r['purifying_frac']}"
    )
