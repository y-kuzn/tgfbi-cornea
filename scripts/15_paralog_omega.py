#!/usr/bin/env python3
"""Compare domain omega estimates in matched species."""
import csv, json

MG94 = "MG94xREV with separate rates for branch sets"
KEY = "non-synonymous/synonymous rate ratio for *test*"
DOMAINS = ["EMI-CROPT", "FAS1-1", "FAS1-2", "FAS1-3", "FAS1-4"]
HPC = "../hpc_outputs_matched"


def omega(gene, domain):
    with open(f"{HPC}/busted_{gene}_{domain}.json") as fh:
        j = json.load(fh)
    return j["fits"][MG94]["Rate Distributions"][KEY][0][0], j["input"]["number of sequences"]


rows, nseq = [], set()
for d in DOMAINS:
    o_t, n_t = omega("tgfbi", d)
    o_p, n_p = omega("postn", d)
    nseq |= {n_t, n_p}
    rows.append(
        {
            "domain": d.replace("EMI-CROPT", "EMI"),
            "TGFBI": round(o_t, 4),
            "POSTN": round(o_p, 4),
            "ratio": round(o_t / o_p, 3),
        }
    )

with open("../results/paralog_omega_matched.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

t = {r["domain"]: r["TGFBI"] for r in rows}
p = {r["domain"]: r["POSTN"] for r in rows}
fas = ["FAS1-1", "FAS1-2", "FAS1-3", "FAS1-4"]

print(f"species in every fit: {sorted(nseq)}")
print(f"{'domain':8s} {'TGFBI':>8s} {'POSTN':>8s} {'ratio':>7s}")
for r in rows:
    print(f"{r['domain']:8s} {r['TGFBI']:8.4f} {r['POSTN']:8.4f} {r['ratio']:7.2f}")


def summaries(v):
    y = [v[d] for d in fas]
    logs = [__import__("math").log(x) for x in y]
    xbar, ybar = 2.5, sum(logs) / 4
    slope_log = sum((i + 1 - xbar) * (l - ybar) for i, l in enumerate(logs)) / sum(
        (i + 1 - xbar) ** 2 for i in range(4)
    )
    ybar2 = sum(y) / 4
    slope_lin = sum((i + 1 - xbar) * (q - ybar2) for i, q in enumerate(y)) / sum(
        (i + 1 - xbar) ** 2 for i in range(4)
    )
    return {
        "last/first": y[3] / y[0],
        "max/min": max(y) / min(y),
        "slope of log omega": slope_log,
        "linear slope": slope_lin,
    }


st, sp = summaries(t), summaries(p)
print("Omega contrasts by summary statistic")
for k in st:
    print(f"   {k:20s} TGFBI {st[k]:7.4f}   POSTN {sp[k]:7.4f}   ratio {st[k] / sp[k]:5.2f}")
lo, hi = min(st[k] / sp[k] for k in st), max(st[k] / sp[k] for k in st)
print(f"\nTGFBI/POSTN ratio: {lo:.1f} to {hi:.1f} depending on the summary")
print("Point estimates from the BUSTED baseline fits.")
print("wrote results/paralog_omega_matched.csv")
