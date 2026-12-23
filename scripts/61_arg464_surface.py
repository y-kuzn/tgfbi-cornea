#!/usr/bin/env python3
"""Measure surface recovery after removing Arg464 atoms beyond Cβ."""

import csv
from pathlib import Path

from Bio.PDB import MMCIFParser, ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1 as AA

ROOT = Path(__file__).resolve().parents[1]
POSITIONS = range(615, 625)
OMIT = ("CG", "CD", "NE", "CZ", "NH1", "NH2")


def exposed_area(source, points, start=375, omit_distal=False):
    chain = source.copy()
    for residue in list(chain):
        if residue.id[0] != " " or residue.resname not in AA or not start <= residue.id[1] <= 635:
            chain.detach_child(residue.id)
    # Keep Cβ and all remaining coordinates fixed.
    if omit_distal:
        for name in OMIT:
            chain[464].detach_child(name)
    ShrakeRupley(n_points=points, probe_radius=1.4).compute(chain, level="R")
    return {i: chain[i].sasa for i in POSITIONS}


def main():
    model = MMCIFParser(QUIET=True).get_structure("5NV6", str(ROOT / "data/5NV6.cif"))[0]
    rows = []
    for cid in "AB":
        chain = model[cid]
        if (
            chain[464].resname != "ARG"
            or "".join(AA[chain[i].resname] for i in POSITIONS) != "EPDIMATNGV"
        ):
            raise ValueError(f"Unexpected sequence in 5NV6 chain {cid}")
        for points in (100, 960):
            pair = exposed_area(chain, points)
            omitted = exposed_area(chain, points, omit_distal=True)
            alone = exposed_area(chain, points, start=502)
            for i in POSITIONS:
                if not pair[i] <= omitted[i] <= alone[i]:
                    raise ValueError(f"Check accessible area at {cid} {i}")
            windows = [(str(i), [i]) for i in POSITIONS]
            windows.extend([("620-624", range(620, 625)), ("615-624", POSITIONS)])
            for label, window in windows:
                intact, masked, isolated = [
                    sum(areas[i] for i in window) for areas in (pair, omitted, alone)
                ]
                difference = isolated - intact
                gain = masked - intact
                fraction = round(gain / difference, 6) if difference else ""
                rows.append(
                    dict(
                        chain=cid,
                        points_per_atom=points,
                        positions=label,
                        sasa_pair_A2=round(intact, 6),
                        sasa_omitted_A2=round(masked, 6),
                        sasa_isolated_A2=round(isolated, 6),
                        pair_loss_A2=round(difference, 6),
                        restored_A2=round(gain, 6),
                        restored_fraction=fraction,
                    )
                )
                if len(window) > 1:
                    print(cid, points, label, fraction)
    path = ROOT / "results/arg464_surface.csv"
    path.parent.mkdir(exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
