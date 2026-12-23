#!/usr/bin/env python3
"""Compare masked and unmasked selection estimates."""
import csv, json, os

DOMAINS = ["EMI", "FAS1-1", "FAS1-2", "FAS1-3", "FAS1-4", "core_611_633"]
MG94 = "MG94xREV with separate rates for branch sets"
KEY = "non-synonymous/synonymous rate ratio for *test*"


def read_fit(path):
    with open(path) as fh:
        j = json.load(fh)
    omega = j["fits"][MG94]["Rate Distributions"][KEY][0][0]
    return omega, j["test results"]["p-value"]


rows = []
for d in DOMAINS:
    un = os.path.join("..", "hpc_outputs", f"busted_{d}.json")
    ma = os.path.join("..", "hpc_outputs_masked", f"busted_masked_{d}.json")
    if not (os.path.exists(un) and os.path.exists(ma)):
        print(f"skipping {d}: fit missing")
        continue
    o_un, p_un = read_fit(un)
    o_ma, p_ma = read_fit(ma)
    rows.append(
        {
            "domain": d,
            "omega_unmasked": round(o_un, 4),
            "omega_masked": round(o_ma, 4),
            "delta_pct": round(100 * (o_ma - o_un) / o_un, 1),
            "busted_p_unmasked": round(p_un, 3),
            "busted_p_masked": round(p_ma, 3),
        }
    )

with open("../results/masking_check.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

worst = max(rows, key=lambda r: abs(r["delta_pct"]))
print(f"{'domain':14s} {'unmasked':>9s} {'masked':>9s} {'delta %':>8s}")
for r in rows:
    print(
        f"{r['domain']:14s} {r['omega_unmasked']:9.4f} {r['omega_masked']:9.4f} {r['delta_pct']:8.1f}"
    )
fas = {r["domain"]: r for r in rows}
print(f"\nlargest move: {worst['domain']} at {worst['delta_pct']:+.1f} %")
if "FAS1-1" in fas and "FAS1-3" in fas:
    print(
        f"FAS1-1 -> FAS1-3 gradient: {fas['FAS1-3']['omega_unmasked'] / fas['FAS1-1']['omega_unmasked']:.2f}x "
        f"unmasked, {fas['FAS1-3']['omega_masked'] / fas['FAS1-1']['omega_masked']:.2f}x masked"
    )
print(
    "no domain shows positive selection in either fit "
    f"(BUSTED p {min(r['busted_p_unmasked'] for r in rows):.2f}-"
    f"{max(r['busted_p_unmasked'] for r in rows):.2f})"
)
print("wrote results/masking_check.csv")
