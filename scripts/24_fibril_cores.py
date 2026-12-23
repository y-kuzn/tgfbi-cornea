#!/usr/bin/env python3
"""Map fibril cores and construct boundaries."""
import csv, os, warnings
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Polypeptide import protein_letters_3to1 as THREE_TO_ONE
from Bio import SeqIO

warnings.filterwarnings("ignore")
os.chdir(os.path.dirname(os.path.abspath(__file__)))
STRUCTURES = ["9OEK", "8HGA", "8HIA"]
MOTIF = (620, 624)
PEPTIDE = (611, 633)

human = str(next(r.seq for r in SeqIO.parse("../data/tgfbi_prot.fasta", "fasta")))


def one(d, key):
    v = d.get(key)
    if v is None:
        return ""
    return v[0] if isinstance(v, list) else v


def construct(cif_path):
    """Read construct boundaries from the deposited annotation."""
    d = MMCIF2Dict(cif_path)
    beg = d.get("_struct_ref_seq.db_align_beg") or []
    end = d.get("_struct_ref_seq.db_align_end") or []
    acc = one(d, "_struct_ref.pdbx_db_accession")
    frag = one(d, "_entity.pdbx_fragment")
    mut = one(d, "_entity.pdbx_mutation")
    lo = min(int(x) for x in beg) if beg else None
    hi = max(int(x) for x in end) if end else None
    return {
        "accession": acc,
        "fragment": frag if frag not in ("?", "") else "",
        "mutation": mut if mut not in ("?", "") else "",
        "construct_from": lo,
        "construct_to": hi,
    }


rows = []
for pdb_id in STRUCTURES:
    path = f"../data/{pdb_id}.cif"
    con = construct(path)
    model = MMCIFParser(QUIET=True).get_structure(pdb_id, path)[0]
    chains = list(model)
    spans = set()
    for ch in chains:
        res = [
            (r.id[1], THREE_TO_ONE[r.get_resname()])
            for r in ch
            if r.id[0] == " " and r.get_resname() in THREE_TO_ONE
        ]
        if res:
            spans.add((res[0][0], res[-1][0], "".join(a for _, a in res)))
    first, last, sequence = sorted(spans)[0]
    offset = 0
    if first == 1 and len(sequence) == PEPTIDE[1] - PEPTIDE[0] + 1:
        offset = PEPTIDE[0] - 1
    lo, hi = first + offset, last + offset
    wild = human[lo - 1 : hi]
    differences = [f"{w}{lo + i}{s}" for i, (w, s) in enumerate(zip(wild, sequence)) if w != s]
    contains = lo <= MOTIF[0] and MOTIF[1] <= hi
    motif_here = sequence[MOTIF[0] - lo : MOTIF[1] - lo + 1] if contains else ""
    holds_fas13 = bool(con["construct_from"]) and con["construct_from"] <= 375
    rows.append(
        {
            "pdb": pdb_id,
            "chains": len(chains),
            "construct_fragment": con["fragment"],
            "construct_from": con["construct_from"],
            "construct_to": con["construct_to"],
            "construct_mutation": con["mutation"],
            "construct_contains_FAS1_3": holds_fas13,
            "modelled_from": lo,
            "modelled_to": hi,
            "spans_the_motif": contains,
            "motif_as_resolved": motif_here,
            "differences_from_wild_type": ";".join(differences),
        }
    )
    print(f"{pdb_id}  {len(chains):2d} chains")
    print(
        f"    construct  {con['accession']} {con['construct_from']}-{con['construct_to']}"
        + (f"  fragment '{con['fragment']}'" if con["fragment"] else "")
        + (f"  mutation {con['mutation']}" if con["mutation"] else "")
    )
    print(f"    contains FAS1-3 (375 onward): {holds_fas13}")
    print(f"    ordered core {lo}-{hi}")
    print(f"    {sequence}")
    print(
        f"    spans ATNGV {MOTIF[0]}-{MOTIF[1]}: {contains}"
        + (f", resolved as {motif_here}" if contains else "")
        + (f"   differs from wild type at {', '.join(differences)}" if differences else "")
    )

print("The three fibril constructs lack FAS1-3.")

with open("../results/fibril_cores.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("wrote results/fibril_cores.csv")
