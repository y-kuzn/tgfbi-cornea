#!/usr/bin/env python3
"""Compare aligned contacts in both FAS1 tandems."""
from pathlib import Path
import csv, gzip, json, hashlib
from collections import Counter
from statistics import median
from Bio import SeqIO, Phylo
from Bio.Seq import Seq
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Polypeptide import protein_letters_3to1 as AA

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data/afdb_q201"
OUT = ROOT / "results/tandems"
OUT.mkdir(parents=True, exist_ok=True)
DATA = ROOT / "data"


def read(p, codon=False):
    return {
        rec.id: (
            str(Seq(str(rec.seq).replace("-", "N")).translate()).replace("X", "-")
            if codon
            else str(rec.seq)
        )
        for rec in SeqIO.parse(p, "fasta")
    }


def cols(s):
    return [i for i, c in enumerate(s) if c != "-"]


def indices(aln):
    return cols(next(v for n, v in aln.items() if n.lower().startswith("homo_sapiens")))


def mapped(row, ind, p):
    j = ind[p - 1]
    return len(row[: j + 1].replace("-", "")) if row[j] != "-" else None


def save(name, rows):
    with (OUT / (name + ".csv")).open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


dom = read(DATA / "fas1_domains_aln.fasta")
d3 = cols(dom["Chordata_Q15582_D3"])
d4 = cols(dom["Chordata_Q15582_D4"])
a, b, h = d3[464 - 375], d3[475 - 375], d4[620 - 502]
sites = {"TGFBI": [(201, 213, 359), (464, 475, 620)], "POSTN": [(195, 207, 353), (458, 469, 616)]}
for gene, acc, starts in [
    ("TGFBI", "Q15582", [103, 240, 375, 502]),
    ("POSTN", "Q15063", [97, 234, 368, 496]),
]:
    for (x, y, z), i in zip(sites[gene], (1, 3)):
        upstream = dom[f"Chordata_{acc}_D{i}"]
        downstream = dom[f"Chordata_{acc}_D{i+1}"]
        assert (
            cols(upstream).index(a) + starts[i - 1],
            cols(upstream).index(b) + starts[i - 1],
            cols(downstream).index(h) + starts[i],
        ) == (x, y, z)


def dmin(u, v):
    return min((float(i - j), i.name, j.name) for i in u for j in v)


def side(r):
    return [
        a for a in r if a.name not in ("N", "O", "C", "CA", "OXT") and a.element not in ("H", "D")
    ]


def heavy(r):
    return [a for a in r if a.element not in ("H", "D")]


def pack(c, i, j, targets):
    r, s, t = c[i], c[j], c[targets[0]]
    polar = [a for a in side(r) if a.element in ("N", "O")]
    oxy = [a for a in side(s) if a.element == "O"]
    # Allow either His ring nitrogen.
    tip = [a for a in polar if a.name != "OE1"]
    d, at, _ = dmin(side(r), [t["O"]])
    distances = [dmin(heavy(r), heavy(c[k]))[0] for k in targets]
    row = dict(
        anchor=AA[r.resname],
        i=i,
        internal=AA[s.resname],
        j=j,
        k=targets[0],
        window="".join(AA[c[k].resname] for k in targets),
        atom_to_first_CO=at,
        side_to_first_CO_A=round(d, 5),
        backbone_N_to_internal_side_O_A=round(dmin([r["N"]], oxy)[0], 5),
        nearest_side_pair_A=round(dmin(side(r), side(s))[0], 5),
    )
    for key, other in [
        ("tip_to_first_CO", [t["O"]]),
        ("tip_to_second_CO", [c[targets[1]]["O"]]),
        ("tip_to_internal_side_O", oxy),
    ]:
        dist, u, v = dmin(tip, other) if tip else (None, "", "")
        row[key + "_A"] = round(dist, 5) if tip else ""
        row[key + "_atoms"] = u + "-" + v if tip else ""
    for k, d in enumerate(distances, 1):
        row["min_" + str(k) + "_A"] = round(d, 5)
    for cut in (4.5, 5.0, 5.5):
        row["contacts_lt_" + str(cut)] = "".join("1" if d < cut else "0" for d in distances)
    return row


structures = []
for code, gene in [
    ("5NV6", "TGFBI"),
    ("7AS7", "TGFBI"),
    ("7ASG", "TGFBI"),
    ("5YJG", "POSTN"),
    ("5YJH", "POSTN"),
]:
    is_pdb = code.startswith("5Y")
    parser = PDBParser(QUIET=True) if is_pdb else MMCIFParser(QUIET=True)
    model = parser.get_structure(code, DATA / (code + (".pdb" if is_pdb else ".cif")))[0]
    for cid in "AB" if code == "5NV6" else "A":
        for label, (i, j, k) in zip(("D1-D2", "D3-D4"), sites[gene]):
            structures.append(
                dict(
                    entry=code,
                    chain=cid,
                    gene=gene,
                    pair=label,
                    **pack(model[cid], i, j, list(range(k, k + 5))),
                )
            )
save("crystals", structures)
alignments = [
    ("TGFBI", "protein", DATA / "tgfbi_linsi.fasta"),
    ("TGFBI", "FAMSA", DATA / "tgfbi_famsa.fasta"),
    ("POSTN", "codon", ROOT / "hpc_outputs_postn114/postn_codon.fasta"),
    ("TGFBI", "matched", ROOT / "hpc_outputs_matched/tgfbi_codon_m.fasta"),
    ("POSTN", "matched", ROOT / "hpc_outputs_matched/postn_codon_m.fasta"),
]
seqs = []
states = {}
for gene, dataset, path in alignments:
    aln = read(path, dataset in ("codon", "matched"))
    ind = indices(aln)
    for n, row in aln.items():
        s = " " + "".join(row[x] for x in ind)
        if dataset == "protein":
            states[n] = s
        for label, (i, j, k) in zip(("D1-D2", "D3-D4"), sites[gene]):
            seqs.append(
                dict(
                    gene=gene,
                    dataset=dataset,
                    name=n,
                    pair=label,
                    i=i,
                    j=j,
                    k=k,
                    anchor=s[i],
                    internal=s[j],
                    window=s[k : k + 5],
                    context=s[i - 4 : j + 5],
                )
            )
save("sequence_pairs", seqs)

tree = Phylo.read(ROOT / "hpc_outputs/tgfbi_ml.treefile", "newick")
assert set(t.name for t in tree.get_terminals()) == set(states)


def length(p):
    """Count minimum changes on the fixed tree, treating gaps as unknown."""
    alphabet = set(v[p] for v in states.values()) - {"-"}
    costs = {}
    for node in tree.find_clades(order="postorder"):
        if node.is_terminal():
            costs[node] = {c: 0 if states[node.name][p] in (c, "-") else 10000 for c in alphabet}
        else:
            costs[node] = {
                c: sum(min(v + (aa != c) for aa, v in costs[kid].items()) for kid in node.clades)
                for c in alphabet
            }
    return min(costs[tree.root].values())


steps = []
for p in (
    list(range(103, 237)) + list(range(375, 499)) + list(range(359, 364)) + list(range(620, 625))
):
    count = Counter(row[p] for row in states.values())
    steps.append(
        dict(
            position=p,
            counts=" ".join(f"{k}:{v}" for k, v in sorted(count.items())),
            min_changes=length(p),
        )
    )
save("tree_steps", steps)
print(
    "Minimum steps",
    [
        (r["position"], r["min_changes"])
        for r in steps
        if r["position"] in (201, 213, 359, 464, 475, 620)
    ],
)

ladder = SeqIO.parse(ROOT / "results/ancestral_fas14_ladder.fasta", "fasta")
node_labels = {
    next(
        x.split("=")[1] for x in r.description.split() if x.startswith("iqtree_node=")
    ): r.id.split("_")[1]
    for r in ladder
    if r.id.startswith("anc_")
}
ix = indices(read(DATA / "tgfbi_linsi.fasta"))
watch = {ix[p - 1] + 1: p for p in (201, 213, *range(359, 364), 464, 475, *range(620, 625))}
asr = []
with gzip.open(ROOT / "hpc_outputs/tgfbi_asr.state.gz", "rt") as fh:
    for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"):
        if r["Node"] in node_labels and int(r["Site"]) in watch:
            asr.append(
                dict(
                    node=r["Node"],
                    label=node_labels[r["Node"]],
                    position=watch[int(r["Site"])],
                    aa=r["State"],
                    posterior=r["p_" + r["State"]],
                )
            )
assert len(asr) == len(watch) * len(node_labels)
save("ancestral_positions", asr)


def check_cache():
    with (CACHE / "sources.csv").open() as fh:
        records = list(csv.DictReader(fh))
    if [r["accession"] for r in records] != [n.split("_")[-1] for n in states]:
        raise ValueError("AFDB manifest does not match the alignment")
    for row in records:
        for col, tail in [
            ("model_v6_pdb_sha256_or_status", "model_v6.pdb.gz"),
            ("pae_v6_json_sha256_or_status", "predicted_aligned_error_v6.json.gz"),
        ]:
            path = CACHE / ("AF-" + row["accession"] + "-F1-" + tail)
            if len(row[col]) == 64:
                if (
                    not path.is_file()
                    or hashlib.sha256(gzip.decompress(path.read_bytes())).hexdigest() != row[col]
                ):
                    raise ValueError(f"Check AFDB input {path.name}")
            elif path.exists():
                raise ValueError(f"Unexpected model file {path.name}")


def run_models():
    check_cache()
    aln = read(DATA / "tgfbi_linsi.fasta")
    ind = indices(aln)
    models = []
    status = []
    for n, row in aln.items():
        acc = n.split("_")[-1]
        prefix = "AF-" + acc + "-F1-"
        path = CACHE / (prefix + "model_v6.pdb.gz")
        path_err = CACHE / (prefix + "predicted_aligned_error_v6.json.gz")
        log = dict(name=n, accession=acc, anchor1=states[n][201], status="", pairs=0)
        status.append(log)
        if not path.exists() or not path_err.exists():
            log["status"] = "no model or PAE in cache"
            continue
        with gzip.open(path, "rt") as fh:
            c = PDBParser(QUIET=True).get_structure(acc, fh)[0]["A"]
        seq = "".join(AA[r.resname] for r in c if r.id[0] == " ")
        if seq != row.replace("-", ""):
            log["status"] = "sequence mismatch"
            continue
        with gzip.open(path_err, "rt") as fh:
            pae = json.load(fh)[0]["predicted_aligned_error"]
        assert len(pae) == len(seq) and [r.id[1] for r in c if r.id[0] == " "] == list(
            range(1, len(seq) + 1)
        )
        for label, (x, y, z) in zip(("D1-D2", "D3-D4"), sites["TGFBI"]):
            points = [mapped(row, ind, p) for p in (x, y, *range(z, z + 5))]
            if None in points:
                continue
            i, j, *targets = points
            k = targets[0]
            if targets != list(range(k, k + 5)):
                log["status"] = "insertion within window"
                continue
            assert AA[c[j].resname] == ("N" if x == 201 else "E")
            metrics = dict(
                min_plddt=min(float(c[p]["CA"].bfactor) for p in points),
                pae_ik=pae[i - 1][k - 1],
                pae_ki=pae[k - 1][i - 1],
                max_pae_window=max(max(pae[i - 1][p - 1], pae[p - 1][i - 1]) for p in targets),
                max_pae_internal=max(pae[i - 1][j - 1], pae[j - 1][i - 1]),
            )
            models.append(
                dict(name=n, accession=acc, pair=label, **pack(c, i, j, targets), **metrics)
            )
            log["pairs"] += 1
        log["status"] = "complete" if log["pairs"] == 2 else (log["status"] or "alignment gap")
    save("afdb_coverage", status)
    if not models:
        return
    save("afdb_measurements", models)
    paired = []
    for n in states:
        s = states[n]
        if (
            s[359:364] != "ATNGV"
            or s[620:625] != "ATNGV"
            or "-" in (s[201], s[213], s[464], s[475])
        ):
            continue
        pairs = [r for r in models if r["name"] == n]
        line = dict(
            name=n,
            window1=s[224:229],
            aa201=s[201],
            aa213=s[213],
            aa464=s[464],
            aa475=s[475],
            paired_model=0,
            confidence_screen="",
            d12_CO="",
            d34_CO="",
            d12_internal="",
            d34_internal="",
            d12_backbone="",
            d34_backbone="",
            pattern12="",
            pattern34="",
        )
        if len(pairs) == 2:
            up, dn = sorted(pairs, key=lambda r: r["pair"])
            assert up["window"] == dn["window"] == "ATNGV"
            line.update(
                paired_model=1,
                confidence_screen=int(
                    all(
                        r["min_plddt"] >= 90
                        and max(r["max_pae_internal"], r["max_pae_window"]) <= 5
                        for r in pairs
                    )
                ),
                d12_CO=up["tip_to_first_CO_A"],
                d34_CO=dn["tip_to_first_CO_A"],
                d12_internal=up["tip_to_internal_side_O_A"],
                d34_internal=dn["tip_to_internal_side_O_A"],
                d12_backbone=up["backbone_N_to_internal_side_O_A"],
                d34_backbone=dn["backbone_N_to_internal_side_O_A"],
                pattern12=up["contacts_lt_5.0"],
                pattern34=dn["contacts_lt_5.0"],
            )
        paired.append(line)
    save("both_ATNGV", paired)
    screened = [r for r in paired if r["confidence_screen"] == 1]
    distances = []
    for cut in (3.0, 3.5, 4.0):
        for aa in "QHKY":
            group = [r for r in screened if r["aa201"] == aa]
            distances.append(
                dict(
                    cutoff_A=cut,
                    aa201=aa,
                    models=len(group),
                    first_Ala_D2=sum(r["d12_CO"] <= cut for r in group),
                    first_Ala_D4=sum(r["d34_CO"] <= cut for r in group),
                    side_chain_D1=sum(r["d12_internal"] <= cut for r in group),
                    side_chain_D3=sum(r["d34_internal"] <= cut for r in group),
                )
            )
    save("paired_distances", distances)
    print(
        "Two ATNGV windows, both pairs occupied:", len(paired), Counter(r["aa201"] for r in paired)
    )
    print(
        "Passing both model screens:",
        Counter(
            (r["aa201"], r["d12_CO"] <= 3.5, r["d34_CO"] <= 3.5)
            for r in paired
            if r["confidence_screen"] == 1
        ),
    )
    summaries = []
    for label, anchors in [("D1-D2", "QHKY"), ("D3-D4", "R")]:
        for aa in anchors:
            group = [r for r in models if r["pair"] == label and r["anchor"] == aa]
            for rule in ("exact_sequence", "pLDDT>=90 and PAE<=5"):
                subset = [
                    r
                    for r in group
                    if rule == "exact_sequence"
                    or (
                        r["min_plddt"] >= 90
                        and max(r["max_pae_internal"], r["max_pae_window"]) <= 5
                    )
                ]
                if not subset:
                    continue

                def values(key):
                    return [r[key] for r in subset]

                summary = dict(pair=label, anchor=aa, filter=rule, n=len(subset))
                for key in (
                    "tip_to_first_CO_A",
                    "backbone_N_to_internal_side_O_A",
                    "tip_to_internal_side_O_A",
                    "min_1_A",
                    "min_plddt",
                    "max_pae_window",
                ):
                    v = values(key)
                    summary[key + "_median"] = round(median(v), 3)
                    summary[key + "_min"] = min(v)
                    summary[key + "_max"] = max(v)
                    if key.endswith("_A"):
                        summary[key + "_le3.5"] = sum(d <= 3.5 for d in v)
                for cut in ("4.5", "5.0", "5.5"):
                    summary["n_11110_lt_" + cut] = values("contacts_lt_" + cut).count("11110")
                summaries.append(summary)
    save("afdb_summary", summaries)
    print(Counter(r["status"] for r in status))
    for r in summaries:
        print(
            r["pair"],
            r["anchor"],
            r["filter"],
            r["n"],
            r["tip_to_first_CO_A_median"],
            r["tip_to_first_CO_A_le3.5"],
            r["tip_to_internal_side_O_A_le3.5"],
            r["n_11110_lt_5.0"],
        )


if __name__ == "__main__":
    run_models()
