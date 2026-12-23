#!/usr/bin/env python3
"""Paired AUC bootstrap stratified by deposit class."""
import csv
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
SEED, N = 42, 20_000


def kernel(a, b):
    d = a[:, None] - b
    return (d > 0).astype(float) + 0.5 * (d == 0)


def main():
    with (ROOT / "data/alphamissense_Q15582.tsv").open(encoding="utf-8") as fh:
        scores = {
            r[1]: float(r[2])
            for r in csv.reader(fh, delimiter="\t")
            if len(r) == 4 and r[0] == "Q15582"
        }
    with (RESULTS / "figure_variants.csv").open() as fh:
        rows = list(csv.DictReader(fh))
    a, b = [
        np.array([[-float(r["rsa"]), scores[r["variant"]]] for r in rows if r["deposit"] == group])
        for group in ("amyloid", "granular")
    ]
    if (len(rows), len(a), len(b)) != (44, 34, 10):
        raise ValueError("Unexpected deposit groups")
    rng = np.random.default_rng(SEED)
    # Resample both scores with the same variant indices.
    ia = rng.integers(len(a), size=(N, len(a)))
    ib = rng.integers(len(b), size=(N, len(b)))
    draws, observed = [], []
    for i in (0, 1):
        k = kernel(a[:, i], b[:, i])
        u = mannwhitneyu(a[:, i], b[:, i]).statistic
        np.testing.assert_allclose(k.sum(), u)
        observed.append(k.mean())
        draws.append(k[ia[:, :, None], ib[:, None, :]].mean(axis=(1, 2)))
    delta = draws[0] - draws[1]
    lo, hi = np.quantile(delta, [0.025, 0.975])
    with (RESULTS / "predictor_control.csv").open() as fh:
        original = {r["quantity"]: r for r in csv.DictReader(fh)}
    for label, value in zip(("burial", "AlphaMissense"), observed):
        if float(original["AUC for deposit class, " + label]["value"]) != round(value, 3):
            raise ValueError("AUC mismatch with script 43")
    with (RESULTS / "auc_bootstrap.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["quantity", "value"])
        for name, value in [
            ("seed", SEED),
            ("resamples", N),
            ("AUC AlphaMissense", observed[1]),
            ("AUC burial", observed[0]),
            ("difference burial minus AlphaMissense", observed[0] - observed[1]),
            ("bootstrap mean difference", delta.mean()),
            ("95pct CI lower", lo),
            ("95pct CI upper", hi),
            ("fraction below zero", np.mean(delta < 0)),
            ("fraction equal to zero", np.mean(delta == 0)),
            ("fraction above zero", np.mean(delta > 0)),
        ]:
            w.writerow([name, round(float(value), 8) if not isinstance(value, int) else value])
        for key, label in [
            ("accessibility added to AlphaMissense", "accessibility"),
            ("AlphaMissense added to accessibility", "AlphaMissense"),
        ]:
            test = original["LR, " + key]
            w.writerow(["LR " + key, test["value"]])
            w.writerow(["p " + label + " added", test["p"]])


if __name__ == "__main__":
    main()
