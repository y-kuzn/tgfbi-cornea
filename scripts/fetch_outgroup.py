#!/usr/bin/env python3
"""Retrieve outgroup protein sequences."""
import json, os, re, sys, time, urllib.parse, urllib.request

EMAIL = os.environ.get("NCBI_EMAIL", "").strip()
if not EMAIL:
    sys.exit("set NCBI_EMAIL to your own contact address before running this script")
TOOL = "fas1-tandem-survey"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
SPECIES = [
    "Branchiostoma floridae",
    "Branchiostoma belcheri",
    "Branchiostoma lanceolatum",
    "Ciona intestinalis",
    "Ciona savignyi",
    "Styela clava",
    "Oikopleura dioica",
    "Saccoglossus kowalevskii",
    "Ptychodera flava",
    "Strongylocentrotus purpuratus",
    "Lytechinus variegatus",
    "Acanthaster planci",
    "Asterias rubens",
    "Patiria miniata",
]
TERMS = '(fasciclin[All Fields] OR periostin[All Fields] OR "transforming growth factor-beta-induced"[All Fields] OR "beta-ig-h3"[All Fields])'


def get(endpoint, **params):
    params.setdefault("tool", TOOL)
    if EMAIL:
        params.setdefault("email", EMAIL)
    url = EUTILS + endpoint + "?" + urllib.parse.urlencode(params)
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=90) as fh:
                return fh.read().decode("utf-8", "replace")
        except Exception as exc:
            if attempt == 4:
                raise
            print(f"    retry {attempt + 1} after {type(exc).__name__}", flush=True)
            time.sleep(3 * (attempt + 1))


rows, prot_fa, cds_fa = [], [], []
for sp in SPECIES:
    term = f'{TERMS} AND "{sp}"[Organism]'
    print(f"\n=== {sp}", flush=True)
    try:
        res = json.loads(get("esearch.fcgi", db="protein", term=term, retmax=60, retmode="json"))
    except Exception as exc:
        print(f"    search failed: {type(exc).__name__}")
        continue
    ids = res["esearchresult"].get("idlist", [])
    print(f"    {len(ids)} candidate proteins")
    if not ids:
        continue
    time.sleep(0.4)
    gp = get("efetch.fcgi", db="protein", id=",".join(ids), rettype="gp", retmode="text")
    for rec in gp.split("//\n"):
        acc = re.search(r"^VERSION\s+(\S+)", rec, re.M)
        if not acc:
            continue
        acc = acc.group(1)
        defn = (
            " ".join(re.search(r"^DEFINITION\s+(.*?)(?=^\S)", rec, re.M | re.S).group(1).split())
            if re.search(r"^DEFINITION\s+(.*?)(?=^\S)", rec, re.M | re.S)
            else ""
        )
        aa = re.search(r"^ORIGIN(.*)", rec, re.M | re.S)
        seq = re.sub(r"[^A-Za-z]", "", aa.group(1)).upper() if aa else ""
        coded = re.search(r'/coded_by="([^"]+)"', rec.replace("\n", "").replace(" ", ""))
        rows.append(
            {
                "species": sp,
                "protein": acc,
                "length": len(seq),
                "coded_by": coded.group(1) if coded else "",
                "definition": defn[:120],
            }
        )
        if seq:
            prot_fa.append(f">{sp.replace(' ', '_')}|{acc}\n{seq}")
    time.sleep(0.4)

# Fetch coding sequences where available.
print("\n=== fetching coding sequences", flush=True)
for r in rows:
    cb = r["coded_by"]
    if not cb:
        continue
    m = re.match(r"(?:complement\()?([A-Za-z0-9_.]+):<?(\d+)\.\.>?(\d+)", cb)
    if not m:
        continue
    nuc, a, b = m.group(1), m.group(2), m.group(3)
    strand = 2 if cb.startswith("complement") else 1
    try:
        fa = get(
            "efetch.fcgi",
            db="nuccore",
            id=nuc,
            rettype="fasta",
            retmode="text",
            seq_start=a,
            seq_stop=b,
            strand=strand,
        )
        s = "".join(fa.splitlines()[1:])
        if s:
            cds_fa.append(f">{r['species'].replace(' ', '_')}|{r['protein']}\n{s}")
            r["cds_len"] = len(s)
    except Exception as exc:
        print(f"    {r['protein']}: {type(exc).__name__}")
    time.sleep(0.4)

open("outgroup_proteins.fasta", "w").write("\n".join(prot_fa) + "\n")
open("outgroup_cds.fasta", "w").write("\n".join(cds_fa) + "\n")
import csv

with open("outgroup_summary.csv", "w", newline="") as fh:
    cols = ["species", "protein", "length", "cds_len", "coded_by", "definition"]
    w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)

print(f"\n{len(prot_fa)} proteins and {len(cds_fa)} coding sequences written")
print("files: outgroup_proteins.fasta, outgroup_cds.fasta, outgroup_summary.csv")
print("The offline analysis uses the archived files in data/.")
