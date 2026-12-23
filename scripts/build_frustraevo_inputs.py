#!/usr/bin/env python3
"""Prepare FrustraEvo inputs from AlphaFold DB."""
import io, json, os, urllib.request, zipfile
from Bio import SeqIO
from Bio.PDB import PDBParser, PDBIO, Select

HERE = os.path.dirname(os.path.abspath(__file__))
ALN = os.path.join(HERE, "..", "data", "fas1_domains_aln.fasta")
OUT = os.path.join(HERE, "..", "data", "frustraevo")
TANDEM = {"Q15582", "Q15063", "P10674", "Q86B94"}
THREE2ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}


class Span(Select):
    def __init__(self, a, b):
        self.a, self.b = a, b

    def accept_residue(self, r):
        return r.id[0] == " " and self.a <= r.id[1] <= self.b


def model(acc, cache):
    path = os.path.join(cache, "AF-%s.pdb" % acc)
    if not os.path.isfile(path):
        meta = json.load(
            urllib.request.urlopen(
                "https://alphafold.ebi.ac.uk/api/prediction/%s" % acc, timeout=60
            )
        )[0]
        urllib.request.urlretrieve(meta.get("pdbUrl") or meta.get("cifUrl"), path)
    st = PDBParser(QUIET=True).get_structure(acc, path)
    chain = list(list(st)[0])[0]
    res = [r for r in chain if r.id[0] == " " and r.get_resname() in THREE2ONE]
    return st, "".join(THREE2ONE[r.get_resname()] for r in res), [r.id[1] for r in res]


def main():
    os.makedirs(OUT, exist_ok=True)
    cache = os.path.join(OUT, "_af_cache")
    os.makedirs(cache, exist_ok=True)
    recs = {r.id: str(r.seq) for r in SeqIO.parse(ALN, "fasta")}
    by_acc = {}
    for rid in recs:
        parts = rid.split("_")
        if len(parts) > 2:
            by_acc.setdefault(parts[1], []).append(rid)

    io_ = PDBIO()
    written, skipped = {}, []
    for acc, rids in sorted(by_acc.items()):
        try:
            st, seq, nums = model(acc, cache)
        except Exception as exc:
            skipped += [(r, "%s: %s" % (type(exc).__name__, exc)) for r in rids]
            continue
        io_.set_structure(st)
        for rid in rids:
            dom = recs[rid].replace("-", "").upper()
            k = seq.find(dom)
            if k < 0:
                skipped.append((rid, "domain sequence absent from the model"))
                continue
            path = os.path.join(OUT, "_pdb", rid + ".pdb")
            os.makedirs(os.path.dirname(path), exist_ok=True)
            io_.save(path, Span(nums[k], nums[k + len(dom) - 1]))
            written[rid] = path

    for name, keep in (
        ("A_tandem", lambda r: r.split("_")[1] in TANDEM),
        ("B_family", lambda r: True),
    ):
        ids = sorted(r for r in written if keep(r))
        cols = [c for c in range(len(recs[ids[0]])) if any(recs[i][c] != "-" for i in ids)]
        with open(os.path.join(OUT, name + "_msa.fasta"), "w") as fh:
            for i in ids:
                fh.write(">%s\n%s\n" % (i, "".join(recs[i][c] for c in cols)))
        with zipfile.ZipFile(
            os.path.join(OUT, name + "_structures.zip"), "w", zipfile.ZIP_DEFLATED
        ) as z:
            for i in ids:
                z.write(written[i], i + ".pdb")
        print("%s: %d domains, %d alignment columns" % (name, len(ids), len(cols)))

    if skipped:
        print("\nskipped %d rows:" % len(skipped))
        for rid, why in skipped[:10]:
            print("   %-28s %s" % (rid, why))


if __name__ == "__main__":
    main()
