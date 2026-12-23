#!/usr/bin/env python3
"""Screen Asn side chains for contacts with backbone atoms."""

import csv
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, PDBParser, NeighborSearch

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
DISTANCE = 3.5
ANGLE = 90.0
SEARCH_RADIUS = 5.0
TGFBI = [(103, 236), (240, 371), (375, 498), (502, 632)]
POSTN = [(97, 230), (234, 365), (368, 492), (496, 628)]
STRUCTURES = [
    ("TGFBIp", "5NV6", "AB", TGFBI, (226, 361, 622)),
    ("periostin", "5YJG", "A", POSTN, (220, 355, 482, 618)),
    ("periostin", "5YJH", "A", POSTN, (220, 355, 482, 618)),
]


def domain(position, spans):
    for index, (lo, hi) in enumerate(spans, 1):
        if lo <= position <= hi:
            return f"FAS1-{index}"
    return ""


def angle(a, b, c):
    left = a.coord.astype(float) - b.coord
    right = c.coord.astype(float) - b.coord
    cosine = np.dot(left, right) / (np.linalg.norm(left) * np.linalg.norm(right))
    return float(np.degrees(np.arccos(np.clip(cosine, -1, 1))))


def candidates(asn, index, atom, partner):
    pairs = []
    for target in index.search(asn[atom].coord, SEARCH_RADIUS):
        other = target.parent
        if target.name != partner or abs(other.id[1] - asn.id[1]) < 3:
            continue
        if partner == "N":
            if other.resname == "PRO":
                continue
            degrees = angle(asn["CG"], asn[atom], target)
        else:
            if "C" not in other:
                continue
            degrees = angle(other["C"], target, asn[atom])
        pairs.append((float(asn[atom] - target), degrees, other))
    return sorted(pairs, key=lambda item: item[0])


def write(name, rows):
    with (RESULTS / name).open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    bonds, summary, audit = [], [], []
    for protein, entry, chains, spans, sites in STRUCTURES:
        fmt = "cif" if entry == "5NV6" else "pdb"
        parser = MMCIFParser(QUIET=True) if fmt == "cif" else PDBParser(QUIET=True)
        model = parser.get_structure(entry, str(ROOT / "data" / f"{entry}.{fmt}"))[0]
        for chain_id in chains:
            chain = model[chain_id]
            for pos in sites:
                residue = chain[pos]
                if residue.resname != "ASN" or not {"CG", "OD1", "ND2"} <= set(residue.child_dict):
                    raise ValueError(f"Missing Asn atoms at {entry} {chain_id} {pos}")
            index = NeighborSearch(
                [a for r in chain if r.id[0] == " " for a in r if a.name in {"N", "O"}]
            )
            for asn in chain:
                pos = asn.id[1]
                dom = domain(pos, spans)
                if asn.id[0] != " " or not dom or asn.resname != "ASN":
                    continue
                base = dict(protein=protein, entry=entry, chain=chain_id, domain=dom, asn=pos)
                if not {"CG", "OD1", "ND2"} <= set(asn.child_dict):
                    print(f"{entry} {chain_id} Asn{pos}: incomplete side chain")
                    continue
                accepted = candidates(asn, index, "OD1", "N")
                donated = candidates(asn, index, "ND2", "O")
                passed = []
                for role, atoms, contacts in [
                    ("OD1 accepts", "OD1...N", accepted),
                    ("ND2 donates", "ND2...O", donated),
                ]:
                    for rank, (dist, degrees, partner) in enumerate(contacts, 1):
                        j = partner.id[1]
                        record = dict(
                            **base,
                            role=role,
                            partner=j,
                            partner_aa=partner.resname,
                            atoms=atoms,
                            distance=round(dist, 4),
                            angle=round(degrees, 2),
                            separation=j - pos,
                        )
                        audit.append(
                            dict(
                                **record,
                                distance_rank=rank,
                                distance_pass=int(dist <= DISTANCE),
                                angle_pass=int(degrees >= ANGLE),
                            )
                        )
                        if dist <= DISTANCE and degrees >= ANGLE:
                            passed.append(record)
                n_acc = sum(r["atoms"] == "OD1...N" for r in passed)
                n_don = len(passed) - n_acc
                # Require at least one OD1 contact and two ND2 contacts.
                if n_acc < 1 or n_don < 2:
                    continue
                bonds.extend(passed)
                seps = [r["separation"] for r in passed]
                summary.append(
                    dict(
                        **base,
                        n_accepted=n_acc,
                        n_donated=n_don,
                        min_separation=min(seps, key=abs),
                        max_separation=max(seps, key=abs),
                        interdomain=int(any(domain(r["partner"], spans) != dom for r in passed)),
                    )
                )
    expected = {("5NV6", ch, i) for ch in "AB" for i in (226, 361, 622)}
    expected.update({("5YJG", "A", i) for i in (220, 355, 618)})
    expected.update({("5YJH", "A", i) for i in (355, 618)})
    observed = {(r["entry"], r["chain"], r["asn"]) for r in summary}
    if observed != expected or any(r["interdomain"] for r in summary):
        raise ValueError(f"Review Asn geometry or domain assignments: {observed ^ expected}")
    RESULTS.mkdir(exist_ok=True)
    write("asparagine_stitch_bonds.csv", bonds)
    write("asparagine_stitch_summary.csv", summary)
    write("asparagine_contact_screen.csv", audit)
    print(
        f"{len(summary)} qualifying Asn sites across four chains. "
        f"All candidate pairs within {SEARCH_RADIUS} A are in asparagine_contact_screen.csv."
    )


if __name__ == "__main__":
    main()
