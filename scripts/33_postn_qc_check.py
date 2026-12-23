#!/usr/bin/env python3
"""Check periostin alignment coverage."""
import csv, json, math, os, sys, time, urllib.error, urllib.request

ALN = "../hpc_outputs_postn114/postn_codon.fasta"
LENGTHS = "../data/postn_orthologue_lengths.csv"
URL = (
    "https://rest.ensembl.org/homology/symbol/homo_sapiens/POSTN"
    "?type=orthologues;sequence=protein;content-type=application/json"
)
STATED_COLS_BEFORE, STATED_OCC_BEFORE = 2944, 0.285
STATED_COLS_AFTER, STATED_OCC_AFTER = 1074, 0.778
DROPPED_BEFORE = {"meleagris_gallopavo": "truncated", "urocitellus_parryii": "ambiguous bases"}

os.chdir(os.path.dirname(os.path.abspath(__file__)))


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def refetch(tries=4):
    """Fetch orthologue lengths from Ensembl with retries."""
    for attempt in range(1, tries + 1):
        try:
            j = json.load(
                urllib.request.urlopen(
                    urllib.request.Request(URL, headers={"Accept": "application/json"}), timeout=900
                )
            )
            break
        except Exception as exc:
            transient = isinstance(exc, (urllib.error.URLError, TimeoutError)) or (
                isinstance(exc, urllib.error.HTTPError) and exc.code >= 500
            )
            print(f"  attempt {attempt}/{tries} failed ({type(exc).__name__}: {exc})")
            if attempt == tries or not transient:
                return None
            time.sleep(5 * attempt)
    hom = j["data"][0]["homologies"]
    live = {
        h["target"]["species"]: len(h["target"]["align_seq"].replace("-", ""))
        for h in hom
        if h["type"] == "ortholog_one2one"
    }
    live["homo_sapiens"] = len(hom[0]["source"]["align_seq"].replace("-", ""))
    return live


aln = read_fasta(ALN)
cols = len(next(iter(aln.values()))) // 3
lens_after = [len(s.replace("-", "")) // 3 for s in aln.values()]
mean_after = sum(lens_after) / len(lens_after)
occ_after = mean_after / cols
ok_after = cols == STATED_COLS_AFTER and abs(occ_after - STATED_OCC_AFTER) < 5e-4
print(
    f"shipped alignment: {len(aln)} species, {cols} codon columns, "
    f"mean protein length {mean_after:.1f} aa, occupancy {occ_after:.3f}"
)
print(
    f"  stated {STATED_COLS_AFTER} columns and occupancy {STATED_OCC_AFTER}: "
    f"{'matches' if ok_after else 'DOES NOT MATCH'}"
)

lengths = {r["species"]: int(r["length"]) for r in csv.DictReader(open(LENGTHS))}
source = "shipped table (Ensembl release 116)"
if "--refetch" in sys.argv:
    print("\nre-querying Ensembl")
    live = refetch()
    if live is None:
        print("  endpoint unavailable; keeping the shipped table")
    else:
        drift = {k for k in set(live) | set(lengths) if live.get(k) != lengths.get(k)}
        print(
            f"  live set {len(live)} sequences, shipped {len(lengths)}; "
            f"{'identical' if not drift else f'{len(drift)} differ: ' + ', '.join(sorted(drift))}"
        )
        lengths, source = live, "live Ensembl query"

missing = sorted(set(lengths) - set(aln))
print(
    f"\none-to-one orthologues plus human: {len(lengths)} ({source}); "
    f"absent from the shipped alignment: {len(missing)}"
)
for sp, why in DROPPED_BEFORE.items():
    if sp not in missing:
        sys.exit(f"{sp}, recorded as dropped for {why}, is present in the alignment")
if min(lengths, key=lengths.get) not in DROPPED_BEFORE:
    sys.exit("the shortest sequence is not one of the recorded dropouts")

removed = [m for m in missing if m not in DROPPED_BEFORE]
for sp, why in DROPPED_BEFORE.items():
    print(f"  dropped before the alignment: {sp} ({why}, {lengths[sp]} aa)")
print(f"  removed after the first alignment: {len(removed)} assemblies")
print("    " + ", ".join(removed))

n_before = len(lengths) - len(DROPPED_BEFORE)
mean_before = sum(v for k, v in lengths.items() if k not in DROPPED_BEFORE) / n_before
lo = math.ceil(mean_before / (STATED_OCC_BEFORE + 0.0005))
hi = math.floor(mean_before / (STATED_OCC_BEFORE - 0.0005))
inside = lo <= STATED_COLS_BEFORE <= hi
edge = (
    " (at the upper edge)"
    if STATED_COLS_BEFORE == hi
    else (" (at the lower edge)" if STATED_COLS_BEFORE == lo else "")
)
print(
    f"\nset that entered the first alignment: {n_before} sequences, "
    f"mean protein length {mean_before:.2f} aa"
)
print(
    f"  stated occupancy {STATED_OCC_BEFORE} admits {lo}-{hi} columns "
    f"(the window is the rounding of the occupancy alone)"
)
print(
    f"  stated column count {STATED_COLS_BEFORE}: "
    f"{'inside the window' + edge if inside else 'OUTSIDE THE WINDOW'}"
)
print("Coverage check only. MAFFT was not rerun.")

rows = [
    dict(
        quantity="columns after removal",
        stated=STATED_COLS_AFTER,
        measured=cols,
        verdict="measured from the shipped alignment",
    ),
    dict(
        quantity="occupancy after removal",
        stated=STATED_OCC_AFTER,
        measured=round(occ_after, 3),
        verdict="measured from the shipped alignment",
    ),
    dict(
        quantity="species entering the first alignment",
        stated=n_before,
        measured=n_before,
        verdict=f"count from {source}",
    ),
    dict(
        quantity="assemblies removed after it",
        stated=11,
        measured=len(removed),
        verdict=f"count from {source}",
    ),
    dict(
        quantity="mean protein length of that set",
        stated="",
        measured=round(mean_before, 2),
        verdict=f"from {source}",
    ),
    dict(
        quantity="columns before removal",
        stated=STATED_COLS_BEFORE,
        measured=f"{lo}-{hi}",
        verdict=("inside the window" + edge) if inside else "OUTSIDE the window",
    ),
]
with open("../results/postn_qc_check.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("wrote results/postn_qc_check.csv")
