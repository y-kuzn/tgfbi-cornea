#!/usr/bin/env python3
"""Enumerate deposit labels at positions with concordant phenotypes."""
import csv
from itertools import combinations
from math import comb, isfinite
from pathlib import Path
from statistics import median

from scipy.stats import rankdata

RESULTS = Path(__file__).resolve().parents[1] / "results"


def rank_test(amyloid, granular):
    n, m = len(amyloid), len(granular)
    values = amyloid + granular
    if not n or not m or not all(map(isfinite, values)):
        raise ValueError("Both groups need finite RSA values")

    # Double midranks so that tied sums and tail comparisons are exact.
    ranks = (2 * rankdata(values, method="average")).astype(int).tolist()
    u2 = sum(ranks[:n]) - n * (n + 1)
    distance = abs(u2 - n * m)
    center = m * (n + m + 1)
    extreme = sum(abs(sum(group) - center) >= distance for group in combinations(ranks, m))
    total = comb(n + m, m)
    return dict(n_amyloid=n, n_granular=m, median_amyloid=median(amyloid),
                median_granular=median(granular), U_amyloid=u2 / 2,
                extreme=extreme, assignments=total, p_two_sided=extreme / total)


def main():
    with (RESULTS / "deposit_by_position.csv").open() as f:
        rows = list(csv.DictReader(f))
    if len({r["pos"] for r in rows}) != len(rows):
        raise ValueError("Duplicate position")
    groups = {"amyloid": [], "granular": []}
    for row in rows:
        if row["deposit"] != "discordant":
            groups[row["deposit"]].append(float(row["rsa"]))
    result = rank_test(**groups)
    with (RESULTS / "position_permutation.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=result.keys())
        writer.writeheader()
        writer.writerow(result)
    print(f"U={result['U_amyloid']:g}  extreme={result['extreme']}/{result['assignments']}"
          f"  p={result['p_two_sided']:.6g}")


if __name__ == "__main__":
    main()
