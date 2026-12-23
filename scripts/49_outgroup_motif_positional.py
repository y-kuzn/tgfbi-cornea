#!/usr/bin/env python3
"""Map outgroup motifs by alignment position."""
import csv
import re
from collections import Counter, defaultdict

from Bio import Align, SeqIO

PROTEINS = "../data/outgroup_proteins.fasta"
SEEDFILE = "../data/fas1_domains.fasta"
MIN_SCORE = 45  # Same cutoff as in script 37.
MOTIF = "ATNGV"
GLY_OFFSET = 3  # Zero-based index of glycine in ATNGV.

PHYLUM = {
    "Branchiostoma_belcheri": "Cephalochordata",
    "Branchiostoma_floridae": "Cephalochordata",
    "Branchiostoma_lanceolatum": "Cephalochordata",
    "Ciona_intestinalis": "Tunicata",
    "Styela_clava": "Tunicata",
    "Ptychodera_flava": "Hemichordata",
    "Saccoglossus_kowalevskii": "Hemichordata",
    "Acanthaster_planci": "Echinodermata",
    "Asterias_rubens": "Echinodermata",
    "Lytechinus_variegatus": "Echinodermata",
    "Patiria_miniata": "Echinodermata",
    "Strongylocentrotus_purpuratus": "Echinodermata",
}

loc = Align.PairwiseAligner(scoring="blastp", mode="local")
glo = Align.PairwiseAligner(scoring="blastp", mode="global")
SEEDS = {
    r.id: str(r.seq).replace("-", "")
    for r in SeqIO.parse(SEEDFILE, "fasta")
    if r.id.startswith(("TGFBI_human", "POSTN_human"))
}
assert len(SEEDS) == 8, f"expected eight seeds, got {len(SEEDS)}"
REF = SEEDS["TGFBI_human_D4"]
m = re.search(MOTIF, REF)
assert m, "the human FAS1-4 seed does not contain the motif"
REF_COLS = list(range(m.start(), m.end()))

SKIPPED = []


def find_domains(prot, min_score=MIN_SCORE, max_dom=8):
    """Mask the best local hit and repeat, as in script 37."""
    s, hits = list(prot.upper()), []
    for _ in range(max_dom):
        best, cur = None, "".join(s)
        for sd in SEEDS.values():
            try:
                a = loc.align(cur, sd)[0]
            except Exception:
                SKIPPED.append((prot[:12], sd[:12]))
                continue
            if best is None or a.score > best[0]:
                best = (a.score, a.aligned[0])
        if best is None or best[0] < min_score:
            break
        st, en = int(best[1][0][0]), int(best[1][-1][-1])
        hits.append((st, en))
        for i in range(st, en):
            s[i] = "X"
    return sorted(hits)


def project(dom):
    """Map the seed motif to the aligned domain, retaining gaps."""
    try:
        a = glo.align(dom, REF)[0]
    except Exception:
        return None
    top, bot = str(a[0]), str(a[1])
    out, refi = [], -1
    want = set(REF_COLS)
    got = {}
    for ch_d, ch_r in zip(top, bot):
        if ch_r != "-":
            refi += 1
            if refi in want:
                got[refi] = ch_d
    out = "".join(got.get(c, "-") for c in REF_COLS)
    return out


prots = {r.id: str(r.seq) for r in SeqIO.parse(PROTEINS, "fasta")}
rows, bysp = [], defaultdict(lambda: {"n": 0, "tandem": 0})
for pid, seq in prots.items():
    species = pid.split("|")[0]
    bysp[species]["n"] += 1
    if not (300 <= len(seq) <= 1400):
        continue
    h = find_domains(seq)
    if len(h) != 4:
        continue
    bysp[species]["tandem"] += 1
    for i, (st, en) in enumerate(h, start=1):
        win = project(seq[st:en])
        rows.append(
            {
                "id": pid,
                "species": species,
                "phylum": PHYLUM.get(species, "?"),
                "domain_order": i,
                "window": win,
                "exact_ATNGV": int(win == MOTIF),
                "NGV_core": int(win[2:] == "NGV"),
                "glycine_at_623": int(win[GLY_OFFSET] == "G"),
            }
        )

with open("../results/outgroup_motif_positional.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

ndom = defaultdict(Counter)
for pid, seq in prots.items():
    sp = pid.split("|")[0]
    if not (300 <= len(seq) <= 1400):
        ndom[PHYLUM.get(sp, "?")]["not scanned (length)"] += 1
    else:
        ndom[PHYLUM.get(sp, "?")][len(find_domains(seq))] += 1

print("proteins retrieved and four-domain tandems detected, by phylum\n")
for ph in ["Cephalochordata", "Tunicata", "Hemichordata", "Echinodermata"]:
    sp = [s for s in bysp if PHYLUM.get(s) == ph]
    n = sum(bysp[s]["n"] for s in sp)
    t = sum(bysp[s]["tandem"] for s in sp)
    print(f"   {ph:18s} {len(sp)} species, {n:3d} proteins, {t:2d} four-domain tandems")
    for s in sorted(sp):
        print(f"        {s:32s} {bysp[s]['n']:3d} proteins, " f"{bysp[s]['tandem']:2d} tandems")

print("\nhow many FAS1 domains the retrieved proteins carry, by phylum")
for ph in ["Cephalochordata", "Tunicata", "Hemichordata", "Echinodermata"]:
    c = ndom[ph]
    keys = sorted((k for k in c if isinstance(k, int)))
    body = ", ".join(f"{k} domains: {c[k]}" for k in keys)
    if c.get("not scanned (length)"):
        body += f", not scanned: {c['not scanned (length)']}"
    print(f"   {ph:18s} {body}")

print("\nwhat each tandem carries at the columns equivalent to human 620-624\n")
print(f"{'tandem':44s} {'D1':7s} {'D2':7s} {'D3':7s} {'D4':7s}  exact/NGV/Gly")
for pid in dict.fromkeys(r["id"] for r in rows):
    rs = sorted((r for r in rows if r["id"] == pid), key=lambda r: r["domain_order"])
    wins = [r["window"] for r in rs]
    print(
        f"{pid[:44]:44s} "
        + " ".join(f"{w:7s}" for w in wins)
        + f"  {sum(r['exact_ATNGV'] for r in rs)}/"
        f"{sum(r['NGV_core'] for r in rs)}/"
        f"{sum(r['glycine_at_623'] for r in rs)}"
    )

print("\ncounts over all detected tandem domains")
print(f"   domains scored                       {len(rows)}")
for k, lab in [
    ("exact_ATNGV", "exact ATNGV"),
    ("NGV_core", "NGV at the core columns"),
    ("glycine_at_623", "glycine at the 623 column"),
]:
    print(f"   {lab:36s} {sum(r[k] for r in rows)}")

print("The scan covers annotated sequences. Domain order alone does not establish orthology.")
print("wrote results/outgroup_motif_positional.csv")

if SKIPPED:
    print(
        f"\n{len(SKIPPED)} seed alignments were skipped because the aligner refused "
        f"the sequence; affected proteins: {len({p for p, _ in SKIPPED})}"
    )
