#!/usr/bin/env python3
"""Count side-chain contacts with backbone N and O atoms in 5NV6."""
import csv
from pathlib import Path
from statistics import median

from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.PDB.Polypeptide import protein_letters_3to1 as AA

ROOT = Path(__file__).resolve().parents[1]
CUTOFF, MIN_SEP, WIDTH = 3.5, 3, 5
SIDECHAIN_DONORS = {
    "ARG": ["NE", "NH1", "NH2"],
    "ASN": ["ND2"],
    "GLN": ["NE2"],
    "HIS": ["ND1", "NE2"],
    "LYS": ["NZ"],
    "SER": ["OG"],
    "THR": ["OG1"],
    "TYR": ["OH"],
    "TRP": ["NE1"],
}
SIDECHAIN_ACCEPTORS = {
    "ASN": ["OD1"],
    "ASP": ["OD1", "OD2"],
    "GLN": ["OE1"],
    "GLU": ["OE1", "OE2"],
    "HIS": ["ND1", "NE2"],
    "SER": ["OG"],
    "THR": ["OG1"],
    "TYR": ["OH"],
}
DOMAINS = {
    "EMI": (43, 102),
    "FAS1-1": (103, 239),
    "FAS1-2": (240, 374),
    "FAS1-3": (375, 501),
    "FAS1-4": (502, 635),
}
WINDOWS = {"FAS1-1": 224, "FAS1-2": 359, "FAS1-3": 486, "FAS1-4": 620}


def domain(i):
    return next((k for k, (lo, hi) in DOMAINS.items() if lo <= i <= hi), "")


def write(name, rows):
    with (ROOT / "results" / name).open("w", newline="", encoding="utf-8") as stream:
        w = csv.DictWriter(stream, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def contacts(chain, residues):
    for site, types in [("N", SIDECHAIN_ACCEPTORS), ("O", SIDECHAIN_DONORS)]:
        index = NeighborSearch(
            [r[k] for r in residues.values() for k in types.get(r.resname, []) if k in r]
        )
        for i, r in residues.items():
            if site == "N" and r.resname == "PRO":
                continue
            for atom in index.search(r[site].coord, CUTOFF):
                partner = atom.get_parent()
                j = partner.id[1]
                if abs(i - j) < MIN_SEP:
                    continue
                yield dict(
                    chain=chain,
                    target=i,
                    backbone=site,
                    partner=j,
                    side_chain=atom.name,
                    distance_A=round(float(r[site] - atom), 5),
                    interdomain=int(bool(domain(i) and domain(j) and domain(i) != domain(j))),
                )


def main():
    model = MMCIFParser(QUIET=True).get_structure("5NV6", ROOT / "data/5NV6.cif")[0]
    atom_pairs, windows, summary = [], [], []
    for cid in "AB":
        residues = {
            r.id[1]: r
            for r in model[cid]
            if r.id[0] == " " and r.resname in AA and "N" in r and "O" in r
        }
        pairs = sorted(
            contacts(cid, residues),
            key=lambda p: (p["target"], p["partner"], p["backbone"], p["side_chain"]),
        )
        atom_pairs.extend(pairs)
        local = []
        for start in sorted(residues):
            if not all(i in residues for i in range(start, start + WIDTH)):
                continue
            hits = [p for p in pairs if start <= p["target"] < start + WIDTH]
            row = dict(chain=cid, start=start, end=start + WIDTH - 1)
            for key, entries in [
                ("all", hits),
                ("interdomain", [p for p in hits if p["interdomain"]]),
            ]:
                row["atom_pairs_" + key] = len(entries)
                row["residue_pairs_" + key] = len({(p["target"], p["partner"]) for p in entries})
            local.append(row)
        windows.extend(local)
        for name, start in WINDOWS.items():
            match = next(w for w in local if w["start"] == start)
            for unit in ("atom_pairs", "residue_pairs"):
                for scope in ("all", "interdomain"):
                    col = unit + "_" + scope
                    v = [w[col] for w in local]
                    x = match[col]
                    pct = 100 * sum(k <= x for k in v) / len(v)
                    summary.append(
                        dict(
                            chain=cid,
                            domain=name,
                            window=f"{start}-{start+4}",
                            unit=unit,
                            scope=scope,
                            count=x,
                            n_windows=len(v),
                            n_equal=v.count(x),
                            n_zero=v.count(0),
                            median=median(v),
                            maximum=max(v),
                            percentile=round(pct, 1),
                        )
                    )
    write("sidechain_backbone_pairs.csv", atom_pairs)
    write("sidechain_backbone_windows.csv", windows)
    write("sidechain_backbone_control.csv", summary)


if __name__ == "__main__":
    main()
