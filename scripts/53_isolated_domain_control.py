#!/usr/bin/env python3
"""Repeat the deposit analysis on excised domains."""
import csv, numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1 as T31
from scipy.stats import fisher_exact, mannwhitneyu
from scipy.stats.contingency import odds_ratio
import os

os.chdir(os.path.dirname(os.path.abspath(__file__)))

MAXASA = {
    "A": 129,
    "R": 274,
    "N": 195,
    "D": 193,
    "C": 167,
    "E": 223,
    "Q": 225,
    "G": 104,
    "H": 224,
    "I": 197,
    "L": 201,
    "K": 236,
    "M": 224,
    "F": 240,
    "P": 159,
    "S": 155,
    "T": 172,
    "W": 285,
    "Y": 263,
    "V": 174,
}
SPANS = [
    ("EMI", 43, 102),
    ("FAS1-1", 103, 239),
    ("FAS1-2", 240, 374),
    ("FAS1-3", 375, 501),
    ("FAS1-4", 502, 635),
]
BURIED = 0.10
parser, sr = MMCIFParser(QUIET=True), ShrakeRupley()


def clean_chain(path, chain):
    st = parser.get_structure("x", path)
    ch = list(st)[0][chain]
    for res in [r for r in ch if r.id[0] != " " or r.get_resname() not in T31]:
        ch.detach_child(res.id)
    return ch


def rsa_isolated():
    """Compute RSA separately for each excised domain."""
    out = {}
    for name, lo, hi in SPANS:
        ch = clean_chain("../data/5NV6.cif", "A")
        for res in [r for r in ch if not (lo <= r.id[1] <= hi)]:
            ch.detach_child(res.id)
        sr.compute(ch, level="R")
        for r in ch:
            out[r.id[1]] = (name, r.sasa / MAXASA[T31[r.get_resname()]])
    return out


iso = rsa_isolated()
var = list(csv.DictReader(open("../results/deposit_vs_burial.csv")))
rows, missing = [], []
for v in var:
    p = int(v["pos"])
    if p not in iso:
        missing.append(v["variant"])
        continue
    dom, r_iso = iso[p]
    rows.append(
        {
            "variant": v["variant"],
            "pos": p,
            "domain": dom,
            "deposit": v["deposit"],
            "rsa_assembled": float(v["rsa"]),
            "rsa_isolated_domain": r_iso,
            "buried_on_assembly": r_iso - float(v["rsa"]),
        }
    )
assert not missing, f"no isolated-domain value for {missing}"
assert len(rows) == 44, len(rows)


def test(key):
    a = [r[key] for r in rows if r["deposit"] == "amyloid"]
    b = [r[key] for r in rows if r["deposit"] == "granular"]
    t = [
        [sum(x < BURIED for x in a), sum(x >= BURIED for x in a)],
        [sum(x < BURIED for x in b), sum(x >= BURIED for x in b)],
    ]
    cm = odds_ratio(np.array(t), kind="conditional")
    ci = cm.confidence_interval(0.95)
    return dict(
        table=t,
        orv=cm.statistic,
        lo=ci.low,
        hi=ci.high,
        p_fisher=fisher_exact(t)[1],
        med_am=float(np.median(a)),
        med_gr=float(np.median(b)),
        p_mw=mannwhitneyu(a, b, alternative="two-sided")[1],
    )


res = {k: test(k) for k in ("rsa_assembled", "rsa_isolated_domain")}
with open("../results/isolated_domain_control.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
with open("../results/isolated_domain_control_summary.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(
        [
            "quantity",
            "n_am_buried",
            "n_am",
            "n_gr_buried",
            "n_gr",
            "odds_ratio",
            "ci_lo",
            "ci_hi",
            "p_fisher",
            "median_amyloid",
            "median_granular",
            "p_mannwhitney",
        ]
    )
    for k, s in res.items():
        t = s["table"]
        w.writerow(
            [
                k,
                t[0][0],
                t[0][0] + t[0][1],
                t[1][0],
                t[1][0] + t[1][1],
                round(s["orv"], 2),
                round(s["lo"], 3),
                round(s["hi"], 1),
                float(f"{s['p_fisher']:.4g}"),
                round(s["med_am"], 4),
                round(s["med_gr"], 4),
                float(f"{s['p_mw']:.4g}"),
            ]
        )

with open("../results/isolated_domain_control_tests.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["test", "p"])
    w.writerow(
        [
            "burial against deposit class, isolated-domain accessibility",
            f"{res['rsa_isolated_domain']['p_fisher']:.4g}",
        ]
    )

for k, s in res.items():
    t = s["table"]
    print(
        f"{k:22s} buried {t[0][0]}/{t[0][0]+t[0][1]} amyloid, {t[1][0]}/{t[1][0]+t[1][1]} granular"
        f"  OR {s['orv']:.2f} [{s['lo']:.2f}-{s['hi']:.4g}]  Fisher p {s['p_fisher']:.3g}"
        f"  medians {s['med_am']:.3f}/{s['med_gr']:.3f}  MW p {s['p_mw']:.3g}"
    )
d = [r["buried_on_assembly"] for r in rows]
print(
    f"accessibility lost on assembly at the 44 variant positions: "
    f"median {np.median(d):.3f}, max {max(d):.3f}, "
    f"{sum(1 for x in d if abs(x) < 1e-9)} of 44 lose nothing"
)
print("wrote results/isolated_domain_control.csv and _tests.csv")
