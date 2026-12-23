#!/usr/bin/env python3
"""Collect hypothesis tests by role and source."""
import csv, os
from scipy.stats import chi2_contingency

TESTS = []


def add(name, p, role, source):
    TESTS.append({"test": name, "p": p, "role": role, "source": source})


for r in csv.DictReader(open("../results/deposit_sensitivity.csv")):
    add(
        f"burial vs deposit, {r['rule']}",
        float(r["p_fisher"]),
        "primary" if r["rule"] == "conflicting excluded" else "sensitivity",
        "deposit_sensitivity.csv",
    )

for r in csv.DictReader(open("../results/g623r_sensitivity.csv")):
    if r["G623R"] != "unassigned":
        add(
            f"G623R as {r['G623R']}",
            float(r["p_fisher"]),
            "sensitivity",
            "g623r_sensitivity.csv",
        )

for r in csv.DictReader(open("../results/chemistry_vs_burial.csv")):
    d = r["descriptor"]
    # Exclude the intercept.
    if d == "logit intercept":
        continue
    add(d, float(r["p_mannwhitney"]), "exploratory", "chemistry_vs_burial.csv")

for r in csv.DictReader(open("../results/masking_check.csv")):
    add(
        f"BUSTED positive selection, {r['domain']} unmasked",
        float(r["busted_p_unmasked"]),
        "exploratory",
        "masking_check.csv",
    )
    add(
        f"BUSTED positive selection, {r['domain']} masked",
        float(r["busted_p_masked"]),
        "exploratory",
        "masking_check.csv",
    )

from scipy.stats import fisher_exact

import numpy as np


def shift_p(flag, target):
    obs = int((flag & target).sum())
    # Enumerate every circular shift.
    return float(np.mean([int((np.roll(flag, k) & target).sum()) >= obs for k in range(len(flag))]))


rows3 = sorted(
    (
        {"pos": int(r["pos"]), "delta": float(r["delta"])}
        for r in csv.DictReader(open("../results/fas13_rsa_by_assembly.csv"))
    ),
    key=lambda r: r["pos"],
)
for lo, hi, label in ((375, 501, "375-501 with linker"), (375, 498, "375-498 UniProt")):
    sub = [r for r in rows3 if lo <= r["pos"] <= hi]
    pos = np.array([r["pos"] for r in sub])
    add(
        f"FAS1-3 variants in the interface, {label}",
        shift_p(
            np.array([r["delta"] > 0.05 for r in sub]),
            np.isin(pos, [v for v in (496, 501) if lo <= v <= hi]),
        ),
        "exploratory",
        "09_interface.py",
    )

rows4 = sorted(
    (
        {"pos": int(r["pos"]), "delta": float(r["d_from_FAS13"])}
        for r in csv.DictReader(open("../results/fas14_rsa_by_assembly.csv"))
    ),
    key=lambda r: r["pos"],
)
pos4 = np.array([r["pos"] for r in rows4])
for lo, hi, label in ((571, 588, "MS fragment 571-588"), (569, 609, "9OEK range 569-609")):
    seg = (pos4 >= lo) & (pos4 <= hi)
    for thr_i in (0.05, 0.10):
        add(
            f"footprint overlaps the {label}, dRSA>{thr_i}",
            shift_p(np.array([r["delta"] > thr_i for r in rows4]), seg),
            "exploratory",
            "09_interface.py",
        )

for r in csv.DictReader(open("../results/deposit_sensitivity.csv")):
    if r["rule"] == "conflicting excluded":
        continue

sub = list(csv.DictReader(open("../results/deposit_vs_burial.csv")))
import numpy as np
from scipy.stats import mannwhitneyu


def subset_tests(rows, label):
    am = [float(r["rsa"]) for r in rows if r["deposit"] == "amyloid"]
    gr = [float(r["rsa"]) for r in rows if r["deposit"] == "granular"]
    if len(am) < 3 or len(gr) < 3:
        return
    add(
        f"burial vs deposit, {label}, Mann-Whitney",
        mannwhitneyu(am, gr).pvalue,
        "sensitivity",
        "04_deposit_vs_burial.py",
    )
    a = sum(1 for x in am if x < 0.10)
    b = len(am) - a
    c = sum(1 for x in gr if x < 0.10)
    d = len(gr) - c
    add(
        f"burial vs deposit, {label}, Fisher",
        fisher_exact([[a, b], [c, d]])[1],
        "sensitivity",
        "04_deposit_vs_burial.py",
    )


subset_tests([r for r in sub if 502 <= int(r["pos"]) <= 632], "within FAS1-4 only")
by_pos = [
    r
    for r in csv.DictReader(open("../results/deposit_by_position.csv"))
    if r["deposit"] in ("amyloid", "granular")
]
subset_tests(by_pos, "one entry per position")
with open("../results/position_permutation.csv") as f:
    position_rank = next(csv.DictReader(f))
add(
    "RSA by deposit class, one entry per position, exact rank permutation",
    float(position_rank["p_two_sided"]),
    "sensitivity",
    "position_permutation.csv",
)

for r in csv.DictReader(open("../results/chemistry_correlation.csv")):
    add(r["statistic"], float(r["p"]), "exploratory", "chemistry_correlation.csv")

rows3b = sorted(
    (
        {"pos": int(r["pos"]), "delta": float(r["delta"])}
        for r in csv.DictReader(open("../results/fas13_rsa_by_assembly.csv"))
    ),
    key=lambda r: r["pos"],
)
pos3b = np.array([r["pos"] for r in rows3b])
for thr_s in (0.02, 0.10, 0.20):
    add(
        f"FAS1-3 variants in the interface, 375-501, dRSA>{thr_s}",
        shift_p(np.array([r["delta"] > thr_s for r in rows3b]), np.isin(pos3b, (496, 501))),
        "sensitivity",
        "09_interface.py",
    )

for r in csv.DictReader(open("../results/deposit_across_structures.csv")):
    if r["pdb"] == "5NV6":
        continue
    for col, what in (("p_mannwhitney", "Mann-Whitney"), ("p_fisher", "Fisher")):
        if r.get(col):
            add(
                f"burial vs deposit on {r['pdb']}, {what}",
                float(r[col]),
                "sensitivity",
                "deposit_across_structures.csv",
            )

_dep = list(csv.DictReader(open("../results/deposit_vs_burial.csv")))
_am = [float(r["rsa"]) for r in _dep if r["deposit"] == "amyloid"]
_gr = [float(r["rsa"]) for r in _dep if r["deposit"] == "granular"]
# Count the primary cutoff only once.
for _t in (0.05, 0.075, 0.15, 0.20, 0.25, 0.30):
    _tab = [
        [sum(x < _t for x in _am), sum(x >= _t for x in _am)],
        [sum(x < _t for x in _gr), sum(x >= _t for x in _gr)],
    ]
    add(
        f"burial vs deposit at RSA threshold {_t}",
        fisher_exact(_tab)[1],
        "sensitivity",
        "04_deposit_vs_burial.py",
    )

import json as _json

_md = "../hpc_outputs_matched"
for _f in sorted(os.listdir(_md)):
    if not _f.startswith("busted_") or not _f.endswith(".json"):
        continue
    _j = _json.load(open(os.path.join(_md, _f), encoding="utf-8"))
    _p = (_j.get("test results") or {}).get("p-value")
    if _p is not None:
        add(f"BUSTED episodic selection, {_f[7:-5]}", float(_p), "exploratory", _f)

_w = list(csv.DictReader(open("../results/gnomad_motif_windows.csv")))
_obs = [
    [int(r["gnomad_missense"]), int(r["missense_sites_possible"]) - int(r["gnomad_missense"])]
    for r in _w
]
add(
    "gnomAD missense homogeneity across the four motif windows",
    float(chi2_contingency(_obs)[1]),
    "exploratory",
    "14_motif_windows.py",
)

TESTS.sort(key=lambda t: t["p"])

import numpy as np
from scipy.stats import chi2, kruskal, ttest_ind

Z = 1.959964


def _shape_Q(logom, w, genes, m):
    """Weighted residual sum of squares for the additive log-omega model."""
    k = len(genes)
    a, b = np.zeros(k), np.zeros(m)
    for _ in range(500):
        for j in range(m):
            b[j] = sum(w[g][j] * (logom[g][j] - a[i]) for i, g in enumerate(genes)) / sum(
                w[g][j] for g in genes
            )
        for i, g in enumerate(genes):
            a[i] = sum(w[g][j] * (logom[g][j] - b[j]) for j in range(m)) / sum(w[g][:m])
        a -= a.mean()
    Q = sum(
        w[g][j] * (logom[g][j] - a[i] - b[j]) ** 2 for i, g in enumerate(genes) for j in range(m)
    )
    return float(Q), (k - 1) * (m - 1)


def _load_profiles(path, gene_col, dom_col, order):
    lo, wt = {}, {}
    rows = list(csv.DictReader(open(path)))
    for g in sorted({r[gene_col] for r in rows}):
        sel = {r[dom_col]: r for r in rows if r[gene_col] == g}
        if not all(d in sel for d in order):
            continue
        y = np.array([np.log(float(sel[d]["omega"])) for d in order])
        se = np.array(
            [
                (np.log(float(sel[d]["ci_hi"])) - np.log(float(sel[d]["ci_lo"]))) / (2 * Z)
                for d in order
            ]
        )
        lo[g], wt[g] = y, 1.0 / se**2
    return lo, wt


FAS4 = ["FAS1-1", "FAS1-2", "FAS1-3", "FAS1-4"]
for order, label in ((FAS4, "four FAS1 domains"), (["EMI-CROPT"] + FAS4, "including EMI/CROPT")):
    lo, wt = _load_profiles("../results/paralog_omega_ci.csv", "gene", "domain", order)
    if len(lo) == 2:
        Q, df = _shape_Q(lo, wt, sorted(lo), len(order))
        add(
            f"shared omega profile, TGFBI vs periostin, {label}",
            float(chi2.sf(Q, df)),
            "exploratory",
            "paralog_omega_ci.csv",
        )

for r in csv.DictReader(open("../results/four_protein_shape_tests.csv")):
    # Avoid counting the same TGFBI–POSTN comparison twice.
    if r["comparison"] == "TGFBI vs POSTN":
        continue
    add(
        f"shared omega profile, {r['comparison']}",
        float(r["p"]),
        "exploratory",
        "four_protein_shape_tests.csv",
    )

tp = list(csv.DictReader(open("../results/tandem_profiles.csv")))
ch = [float(r["endpoint_log_ratio"]) for r in tp if r["clade"] == "Chordata"]
ar = [float(r["endpoint_log_ratio"]) for r in tp if r["clade"] == "Arthropoda"]
if len(ch) == 2 and len(ar) == 2:
    add(
        "endpoint contrast, chordate vs arthropod, genes as units (Welch)",
        float(ttest_ind(ch, ar, equal_var=False).pvalue),
        "exploratory",
        "tandem_profiles.csv",
    )

cs = list(csv.DictReader(open("../results/constraint_vs_structure.csv")))
groups = {}
for r in cs:
    groups.setdefault(r["cls"], []).append(float(r["beta"]))
if len(groups) == 3:
    add(
        "beta across core / interface / surface, Kruskal-Wallis",
        float(kruskal(*groups.values()).pvalue),
        "exploratory",
        "constraint_vs_structure.csv",
    )
    names = sorted(groups)
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            add(
                f"beta, {names[i]} vs {names[j]}, Mann-Whitney",
                float(mannwhitneyu(groups[names[i]], groups[names[j]]).pvalue),
                "exploratory",
                "constraint_vs_structure.csv",
            )

DOMAIN_ROWS = {"EMI/CROPT", "FAS1-1", "FAS1-2", "FAS1-3", "FAS1-4"}
lv = [r for r in csv.DictReader(open("../results/lovd_contrast.csv")) if r["domain"] in DOMAIN_ROWS]
assert len(lv) == 5, f"expected the five domain rows, got {len(lv)}"
tab = [[int(r["curated"]) for r in lv], [int(r["lovd_only"]) for r in lv]]
add(
    "domain distribution, curated vs LOVD-only, chi-square",
    float(chi2_contingency(tab)[1]),
    "exploratory",
    "lovd_contrast.csv",
)

for r in csv.DictReader(open("../results/hotspot_robustness.csv")):
    if r["check"] == "all variants" or not r.get("p_fisher"):
        continue
    what = r["dropped"] or ""
    add(
        f"burial vs deposit, {r['check']} {what}".strip(),
        float(r["p_fisher"]),
        "sensitivity",
        "hotspot_robustness.csv",
    )

for r in csv.DictReader(open("../results/descent_vs_position.csv")):
    add(
        f"{r['gene']} {r['pair']} log-omega contrast ({r['relation']})",
        float(r["p"]),
        "exploratory",
        "descent_vs_position.csv",
    )

for r in csv.DictReader(open("../results/fel_constrained_fraction.csv")):
    add(
        f"constrained-site count, {r['domain']}, TGFBI vs periostin",
        float(r["p"]),
        "exploratory",
        "fel_constrained_fraction.csv",
    )
    add(
        f"per-site beta-alpha, {r['domain']}, TGFBI vs periostin",
        float(r["p_mannwhitney_beta_minus_alpha"]),
        "exploratory",
        "fel_constrained_fraction.csv",
    )

for r in csv.DictReader(open("../results/genetree_au_test.csv")):
    if r["description"].startswith("constrained"):
        add(
            "hemichordates outside all chordate sequences, AU test",
            float(r["p_AU"]),
            "exploratory",
            "genetree_au_test.csv",
        )

for r in csv.DictReader(open("../results/burial_vs_conservation.csv")):
    if r["quantity"].startswith("LR, "):
        add(
            r["quantity"].replace("LR, ", "likelihood ratio, "),
            float(r["p_mannwhitney"]),
            "exploratory",
            "burial_vs_conservation.csv",
        )

for r in csv.DictReader(open("../results/peptide_and_domain_tests.csv")):
    add(r["test"], float(r["p"]), "sensitivity", "peptide_and_domain_tests.csv")

for r in csv.DictReader(open("../results/isolated_domain_control_tests.csv")):
    add(r["test"], float(r["p"]), "sensitivity", "isolated_domain_control_tests.csv")

for src, role in [
    ("solubility_control_tests.csv", "sensitivity"),
    ("stability_control_tests.csv", "sensitivity"),
    ("predictor_control_tests.csv", "exploratory"),
]:
    for r in csv.DictReader(open("../results/" + src)):
        add(r["test"], float(r["p"]), role, src)

for r in csv.DictReader(open("../results/fel_occupancy.csv")):
    if float(r["threshold"]) == 0.0:
        continue
    add(
        f"constrained-site count, {r['partition']}, occupancy >= {r['threshold']}",
        float(r["p_fisher"]),
        "sensitivity",
        "fel_occupancy.csv",
    )

for r in csv.DictReader(open("../results/motif_copy_conservation.csv")):
    add(
        f"motif window conservation, FAS1-4 vs {r['window']}, signed-rank",
        float(r["wilcoxon_p"]),
        "exploratory",
        "motif_copy_conservation.csv",
    )

# Keep tests only.
for r in csv.DictReader(open("../results/frustraevo_tests.csv")):
    if not r["test"].startswith(("Fisher p", "Mann-Whitney p")):
        continue
    add(r["test"], float(r["value"]), "exploratory", "frustraevo_tests.csv")

with open("../results/test_inventory.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["test", "p", "role", "source"])
    w.writeheader()
    for t in TESTS:
        w.writerow({**t, "p": f"{t['p']:.4g}"})

_fam = [
    ("position-level permutation", lambda t: t["source"] == "position_permutation.csv"),
    ("alternative G623R assignments", lambda t: t["source"] == "g623r_sensitivity.csv"),
    ("BUSTED selection scans", lambda t: t["source"].startswith("busted_")),
    (
        "leave-one-out and region-drop re-estimates",
        lambda t: t["source"] == "hotspot_robustness.csv",
    ),
    ("masking check", lambda t: t["source"] == "masking_check.csv"),
    (
        "burial threshold and subset re-estimates",
        lambda t: t["source"] == "04_deposit_vs_burial.py",
    ),
    ("footprint permutation nulls", lambda t: t["source"] == "09_interface.py"),
    ("deposit-phenotype resolution rules", lambda t: t["source"] == "deposit_sensitivity.csv"),
    (
        "per-domain omega profiles",
        lambda t: t["source"]
        in ("four_protein_shape_tests.csv", "paralog_omega_ci.csv", "tandem_profiles.csv"),
    ),
    (
        "chemistry of the mutated residue",
        lambda t: t["source"] in ("chemistry_vs_burial.csv", "chemistry_correlation.csv"),
    ),
    ("constraint against structural class", lambda t: t["source"] == "constraint_vs_structure.csv"),
    (
        "the same comparison on other structures",
        lambda t: t["source"] == "deposit_across_structures.csv",
    ),
    (
        "gnomAD windows and LOVD contingency",
        lambda t: t["source"] in ("14_motif_windows.py", "lovd_contrast.csv"),
    ),
    ("domain-pair contrasts within a profile", lambda t: t["source"] == "descent_vs_position.csv"),
    (
        "per-site selection, matched partitions",
        lambda t: t["source"] == "fel_constrained_fraction.csv",
    ),
    ("topology test", lambda t: t["source"] == "genetree_au_test.csv"),
    ("burial against conservation", lambda t: t["source"] == "burial_vs_conservation.csv"),
    (
        "confounder control",
        lambda t: t["source"]
        in ("peptide_and_domain_tests.csv", "isolated_domain_control_tests.csv"),
    ),
    ("occupancy-filtered per-site selection", lambda t: t["source"] == "fel_occupancy.csv"),
    ("motif-copy conservation", lambda t: t["source"] == "motif_copy_conservation.csv"),
    ("local frustration and backbone", lambda t: t["source"] == "frustraevo_tests.csv"),
    (
        "external predictor control",
        lambda t: t["source"].endswith(
            (
                "solubility_control_tests.csv",
                "stability_control_tests.csv",
                "predictor_control_tests.csv",
            )
        ),
    ),
]
print("Test family                                      n")
_seen, _n = set(), 0
for _label, _pred in _fam:
    _k = [t for t in TESTS if _pred(t) and id(t) not in _seen]
    _seen |= {id(t) for t in _k}
    _n += len(_k)
    print(f"  {_label:44s} {len(_k):3d}")
_rest = [t for t in TESTS if id(t) not in _seen]
assert not _rest, f"unassigned tests: {[t['source'] for t in _rest]}"
assert _n == len(TESTS)
print(f"  {'total':44s} {_n:3d}")
print(
    "roles: "
    + ", ".join(
        f"{r} {sum(t['role'] == r for t in TESTS)}"
        for r in ("primary", "sensitivity", "exploratory")
    )
)
_primary = [t for t in TESTS if t["role"] == "primary"]
_n_rules = sum(t["source"] == "deposit_sensitivity.csv" for t in TESTS)
print(f"Bonferroni threshold ({_n_rules} phenotype rules) = {0.05 / _n_rules:.4g}")
for t in _primary:
    print(f"{t['test']}  p={t['p']:.3g}")
print("results/test_inventory.csv")
