#!/usr/bin/env python3
"""Test the association between RSA and deposit class."""
import csv, re, numpy as np
from collections import Counter, defaultdict
from scipy.stats import mannwhitneyu, fisher_exact
from scipy.stats.contingency import odds_ratio

THREE = {
    "Ala": "A",
    "Arg": "R",
    "Asn": "N",
    "Asp": "D",
    "Cys": "C",
    "Gln": "Q",
    "Glu": "E",
    "Gly": "G",
    "His": "H",
    "Ile": "I",
    "Leu": "L",
    "Lys": "K",
    "Met": "M",
    "Phe": "F",
    "Pro": "P",
    "Ser": "S",
    "Thr": "T",
    "Trp": "W",
    "Tyr": "Y",
    "Val": "V",
}
ONE = set(THREE.values())

SKIP_ZYGOSITY = {"compound", "non-missense"}

# L559V is listed as EMBD in Table 1.
PHENOTYPE_TYPO = {"EMBD": "EBMD"}


def deposit(ph):
    s = PHENOTYPE_TYPO.get((ph or "").strip(), ph or "").upper()
    if "GCD2" in s or "LATTICE-LIKE" in s:
        return "mixed"
    if s.startswith("LCD") or "PCA" in s:
        return "amyloid"
    if any(k in s for k in ("GCD", "RBCD", "TBCD", "SVGD", "EBMD")):
        return "granular"
    return None


burial = {
    int(r["pos"]): float(r["rsa_5NV6"])
    for r in csv.DictReader(open("../results/burial.csv"))
    if r["rsa_5NV6"] != "nan"
}
cons = {
    int(r["pos"]): float(r["conservation"])
    for r in csv.DictReader(open("../results/conservation.csv"))
}

reports, unmapped, no_structure = defaultdict(list), defaultdict(set), set()
for r in csv.DictReader(open("../data/kheir_table1.csv")):
    if r["zygosity"] in SKIP_ZYGOSITY or not r["variant"]:
        continue
    key = r["variant"]
    pos = int(re.match(r"[A-Z](\d+)[A-Z]", key).group(1))
    d = deposit(r["phenotype"])
    if d is None:
        unmapped[(r["phenotype"] or "").strip()].add(key)
        continue
    if pos not in burial:
        no_structure.add(key)
        continue
    reports[(key, pos)].append(d)

clean, conflicting, mixed_only = [], [], []
for (key, pos), ds in sorted(reports.items(), key=lambda kv: kv[0][1]):
    # Mixed reports do not determine the primary class.
    classes = set(ds) - {"mixed"}
    row = {
        "variant": key,
        "pos": pos,
        "rsa": burial[pos],
        "cons": cons.get(pos),
        "n_reports": len(ds),
        "classes": "/".join(sorted(set(ds))),
    }
    if len(classes) == 2:
        counts = Counter(d for d in ds if d != "mixed")
        top = counts.most_common()
        majority = None if len(top) > 1 and top[0][1] == top[1][1] else top[0][0]
        conflicting.append(
            {
                **row,
                "deposit": ds[0],
                "n_amyloid": counts["amyloid"],
                "n_granular": counts["granular"],
                "majority": majority,
                "deposit_alt": "granular" if ds[0] == "amyloid" else "amyloid",
            }
        )
    elif not classes:
        mixed_only.append(row)
    else:
        clean.append({**row, "deposit": classes.pop()})


def stats(subset, thr=0.10):
    a = [r["rsa"] for r in subset if r["deposit"] == "amyloid"]
    b = [r["rsa"] for r in subset if r["deposit"] == "granular"]
    if len(a) < 3 or len(b) < 3:
        return None
    _, pm = mannwhitneyu(a, b, alternative="two-sided")
    t = [
        [sum(x < thr for x in a), sum(x >= thr for x in a)],
        [sum(x < thr for x in b), sum(x >= thr for x in b)],
    ]
    _, pf = fisher_exact(t)
    cm = odds_ratio(np.array(t), kind="conditional")
    ci = cm.confidence_interval(0.95)
    return dict(
        n_am=len(a),
        n_gr=len(b),
        med_am=np.median(a),
        med_gr=np.median(b),
        p_mw=pm,
        odds_ratio=cm.statistic,
        or_lo=ci.low,
        or_hi=ci.high,
        or_sample=(t[0][0] * t[1][1]) / (t[0][1] * t[1][0]) if t[0][1] * t[1][0] else float("inf"),
        p_fisher=pf,
        n_am_buried=t[0][0],
        n_gr_buried=t[1][0],
    )


def show(label, s):
    if s is None:
        print(f"{label}: too few variants")
        return
    print(
        f"{label.strip():18s}  n={s['n_am'] + s['n_gr']:2d}  OR={s['odds_ratio']:.2f}"
        f"  95% CI [{s['or_lo']:.2f}, {s['or_hi']:.2f}]  p={s['p_fisher']:.3g}"
        f"  median RSA={s['med_am']:.3f}/{s['med_gr']:.3f}  MW p={s['p_mw']:.3g}"
    )


print(f"  unambiguous            {len(clean)}")
print(f"  conflicting reports    {len(conflicting)}  {[r['variant'] for r in conflicting]}")
print(f"  GCD2 / mixed only      {len(mixed_only)}  {[r['variant'] for r in mixed_only]}")
if no_structure:
    print(f"  outside the model      {len(no_structure)}  {sorted(no_structure)}")
print("  unassigned")
for ph, vs in sorted(unmapped.items()):
    print(f"      {ph:28s} {sorted(vs)}")

print("\nAmyloid/granular  |  conditional OR (RSA < 0.10), Fisher p  |  Mann-Whitney p")
show("all variants            ", stats(clean))
show("within FAS1-4 only      ", stats([r for r in clean if 502 <= r["pos"] <= 632]))

bypos = defaultdict(set)
for r in clean:
    bypos[r["pos"]].add(r["deposit"])
unamb = [
    {"pos": p, "deposit": next(iter(d)), "rsa": burial[p]} for p, d in bypos.items() if len(d) == 1
]
discordant = sorted(p for p, d in bypos.items() if len(d) > 1)
show("by position             ", stats(unamb))
print(f"positions={len(bypos)}  included={len(unamb)}  discordant={len(discordant)}")
for p in discordant:
    vs = sorted((r["variant"], r["deposit"]) for r in clean if r["pos"] == p)
    print(
        f"    excluded {p}: "
        + ", ".join(f"{v} ({d})" for v, d in vs)
        + f", RSA={burial[p]:.6f}"
    )
with open("../results/deposit_by_position.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["pos", "deposit", "rsa", "n_variants"])
    w.writeheader()
    for p in sorted(bypos):
        w.writerow(
            {
                "pos": p,
                "deposit": next(iter(bypos[p])) if len(bypos[p]) == 1 else "discordant",
                "rsa": burial[p],
                "n_variants": sum(1 for r in clean if r["pos"] == p),
            }
        )

outside = [r for r in clean if not (502 <= r["pos"] <= 632)]
print(f"\noutside FAS1-4: {len(outside)} variants")
for cls in ("amyloid", "granular"):
    sub = sorted((r for r in outside if r["deposit"] == cls), key=lambda r: r["pos"])
    nb = sum(1 for r in sub if r["rsa"] < 0.10)
    print(
        f"    {cls:9s} {len(sub)}, buried {nb}: "
        + ", ".join(f"{r['variant']} {r['rsa']:.3f}" for r in sub)
    )

sens = []
for label, extra in (
    ("conflicting excluded", []),
    ("conflicting as first reported", [{**r, "deposit": r["deposit"]} for r in conflicting]),
    ("conflicting flipped", [{**r, "deposit": r["deposit_alt"]} for r in conflicting]),
    (
        "conflicting by majority report",
        [{**r, "deposit": r["majority"]} for r in conflicting if r["majority"]],
    ),
    ("GCD2 counted as amyloid", [{**r, "deposit": "amyloid"} for r in mixed_only]),
    ("GCD2 counted as granular", [{**r, "deposit": "granular"} for r in mixed_only]),
):
    s = stats(clean + extra)
    sens.append(
        {
            "rule": label,
            **{
                k: (v if k.startswith("p_") or not isinstance(v, float) else round(v, 4))
                for k, v in s.items()
            },
        }
    )
print("\nSensitivity  |  n amyloid/granular  |  conditional OR [95% CI]  |  Fisher p")
for s in sens:
    print(
        f"  {s['rule']:32s} n={s['n_am']}/{s['n_gr']}  OR={s['odds_ratio']:5.2f} "
        f"[{s['or_lo']:.2f}, {s['or_hi']:.2f}]  p={s['p_fisher']:.3g}"
    )

with open("../results/deposit_vs_burial.csv", "w", newline="") as fh:
    cols = ["variant", "pos", "deposit", "rsa", "cons", "n_reports", "classes"]
    w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    w.writerows(clean)
with open("../results/deposit_sensitivity.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(sens[0]))
    w.writeheader()
    w.writerows(sens)

# Reassign G623R only in the two sensitivity analyses.
if "G623R" not in unmapped["CD map-like"] or ("G623R", 623) in reports:
    raise ValueError("Check the G623R phenotype before reassignment.")

fields = ["n_am", "n_gr", "n_am_buried", "n_gr_buried", "odds_ratio", "or_lo", "or_hi", "p_fisher"]
with open("../results/g623r_sensitivity.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["G623R", "rsa_5NV6", *fields], extrasaction="ignore")
    w.writeheader()
    for group in ("unassigned", "amyloid", "granular"):
        extra = [] if group == "unassigned" else [{"deposit": group, "rsa": burial[623]}]
        w.writerow({"G623R": group, "rsa_5NV6": burial[623], **stats(clean + extra)})
