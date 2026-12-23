#!/usr/bin/env python3
"""Repeat the deposit analysis after excluding hotspots."""
import csv, os
from collections import Counter
import numpy as np
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio

os.chdir(os.path.dirname(os.path.abspath(__file__)))
THR = 0.10
REGIONS = {
    "R124 (FAS1-1)": (124, 124),
    "548-561 (FAS1-4)": (548, 561),
    "615-632 (motif and integrin site)": (615, 632),
}

rows = [
    {"pos": int(r["pos"]), "rsa": float(r["rsa"]), "am": r["deposit"] == "amyloid"}
    for r in csv.DictReader(open("../results/deposit_vs_burial.csv"))
]


def fit(sub):
    a = [r for r in sub if r["am"]]
    b = [r for r in sub if not r["am"]]
    if len(a) < 3 or len(b) < 3:
        return None
    t = np.array(
        [
            [sum(r["rsa"] < THR for r in a), sum(r["rsa"] >= THR for r in a)],
            [sum(r["rsa"] < THR for r in b), sum(r["rsa"] >= THR for r in b)],
        ]
    )
    return odds_ratio(t, kind="conditional").statistic, fisher_exact(t)[1], len(a), len(b)


base = fit(rows)
print(
    f"all {len(rows)} variants at {len(set(r['pos'] for r in rows))} positions: "
    f"OR {base[0]:.1f}, p = {base[1]:.4g}"
)
counts = Counter(r["pos"] for r in rows)
print("\nthe crowded positions: " + ", ".join(f"{p} ({n})" for p, n in counts.most_common(6)))

out = [
    {
        "check": "all variants",
        "dropped": "",
        "n_am": base[2],
        "n_gr": base[3],
        "odds_ratio": round(base[0], 2),
        "p_fisher": float(f"{base[1]:.4g}"),
    }
]

print("\nleave-one-position-out")
worst = None
for p in sorted(counts):
    f = fit([r for r in rows if r["pos"] != p])
    if f is None:
        continue
    out.append(
        {
            "check": "drop position",
            "dropped": str(p),
            "n_am": f[2],
            "n_gr": f[3],
            "odds_ratio": round(f[0], 2),
            "p_fisher": float(f"{f[1]:.4g}"),
        }
    )
    if worst is None or f[1] > worst[1]:
        worst = (p, f[1], f[0])
ors = [o["odds_ratio"] for o in out if o["check"] == "drop position"]
ps = [o["p_fisher"] for o in out if o["check"] == "drop position"]
print(
    f"   {len(ors)} positions dropped one at a time: OR {min(ors):.1f}-{max(ors):.1f}, "
    f"p {min(ps):.4g}-{max(ps):.4g}"
)
print(
    f"   largest p: omitted {worst[0]}, OR {worst[2]:.1f}, "
    f"p = {worst[1]:.4g}"
)

print("\nleave-one-region-out")
for label, (lo, hi) in REGIONS.items():
    f = fit([r for r in rows if not (lo <= r["pos"] <= hi)])
    if f is None:
        print(f"   {label:36s} too few variants remain")
        continue
    out.append(
        {
            "check": "drop region",
            "dropped": label,
            "n_am": f[2],
            "n_gr": f[3],
            "odds_ratio": round(f[0], 2),
            "p_fisher": float(f"{f[1]:.4g}"),
        }
    )
    print(f"   {label:36s} n={f[2]}/{f[3]}  OR {f[0]:7.1f}  p = {f[1]:.4g}")

rng = np.random.default_rng(0)
pos_list = sorted(counts)
by_pos = {p: [r for r in rows if r["pos"] == p] for p in pos_list}
boot, n_inf, n_small = [], 0, 0
for _ in range(10000):
    pick = rng.choice(len(pos_list), size=len(pos_list), replace=True)
    sub = [r for i in pick for r in by_pos[pos_list[i]]]
    f = fit(sub)
    if f is None:
        n_small += 1  # Fewer than three variants in one class.
    elif not np.isfinite(f[0]):
        n_inf += 1  # Non-finite odds ratio.
    else:
        boot.append(f[0])
boot = np.array(boot)
lo, hi = np.percentile(boot, [2.5, 97.5])
print("\nbootstrap over positions, 10000 draws:")
print(
    f"   {len(boot)} finite, {n_inf} infinite (no buried granular variant drawn), "
    f"{n_small} with fewer than three variants of a class"
)
print(
    f"   finite draws: median OR {np.median(boot):.1f}, "
    f"95% percentile interval {lo:.1f}-{hi:.1f}"
)
allv = np.concatenate([boot, np.full(n_inf, np.inf)])
lo2 = np.percentile(allv[np.isfinite(allv)], 2.5) if n_inf else lo
print(
    f"   counting the infinite draws as extreme in the same direction, the share of "
    f"draws at or below OR = 1 is {(boot <= 1).sum() / (len(boot) + n_inf):.4f}"
)
out.append(
    {
        "check": "bootstrap over positions",
        "dropped": f"{len(boot)} draws",
        "n_am": "",
        "n_gr": "",
        "odds_ratio": round(float(np.median(boot)), 2),
        "p_fisher": "",
    }
)

with open("../results/hotspot_robustness.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)
print("wrote results/hotspot_robustness.csv")
