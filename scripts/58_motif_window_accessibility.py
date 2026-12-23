#!/usr/bin/env python3
"""Check area-weighted RSA in Tables 2 and S3."""

import csv
from pathlib import Path

from Bio.PDB import MMCIFParser, PDBParser, ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1 as AA
from window_rsa import window_rsa

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
SPANS = [(103, 239), (240, 374), (375, 501), (502, 635)]
WINDOWS = [(224, "ATNGV"), (359, "ATNGV"), (486, "GRYGT"), (620, "ATNGV")]
SR = ShrakeRupley()


def areas(chain, span=None):
    ch = chain.copy()
    for r in list(ch):
        if r.id[0] != " " or r.resname not in AA or (span and not span[0] <= r.id[1] <= span[1]):
            ch.detach_child(r.id)
    SR.compute(ch, level="R")
    return {r.id[1]: (r.sasa, AA[r.resname]) for r in ch}


def measure(alone, full, start, sequence):
    positions = range(start, start + len(sequence))
    for data in (alone, full):
        if "".join(data[p][1] for p in positions) != sequence:
            raise ValueError(f"Unexpected sequence at {start}, expected {sequence}")
    isolated = window_rsa(alone, positions)
    assembled = window_rsa(full, positions)
    return isolated, assembled, isolated - assembled


def check_table(filename, observed, key_names, data_names):
    with (RESULTS / filename).open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    reported = {
        tuple(r[k] for k in key_names): tuple(float(r[n]) for n in data_names) for r in rows
    }
    if len(rows) != len(observed) or set(reported) != set(observed):
        raise ValueError(f"Incomplete or duplicate rows in {filename}")
    for key, values in observed.items():
        if tuple(round(v, 3) for v in values) != reported[key]:
            raise ValueError(f"Check {filename} at {key}: {values} vs {reported[key]}")


def main():
    rows, s3, table2 = [], {}, {}
    wt = MMCIFParser(QUIET=True).get_structure("5NV6", str(ROOT / "data/5NV6.cif"))[0]
    for cid in "AB":
        full = areas(wt[cid])
        for i, (span, (start, sequence)) in enumerate(zip(SPANS, WINDOWS), 1):
            alone = areas(wt[cid], span)
            iso, assembly, loss = measure(alone, full, start, sequence)
            s3[cid, f"{start}-{start+4}"] = (iso, assembly, loss)
            rows.append(
                dict(
                    chain=cid,
                    domain=f"FAS1-{i}",
                    window=f"{start}-{start+4}",
                    sequence=sequence,
                    n_resolved=len(sequence),
                    rsa_isolated=round(iso, 6),
                    rsa_assembled=round(assembly, 6),
                    decrease_on_assembly=round(loss, 6),
                )
            )
            if i == 4:
                table2["5NV6", cid] = measure(alone, full, 615, "EPDIMATNGV")
        first, second, fourth = [s3[cid, key] for key in ("224-228", "359-363", "620-624")]
        if not (fourth[1] < min(first[1], second[1]) and first[2] == 0 < fourth[2] < second[2]):
            raise ValueError(f"Check ATNGV accessibility and loss in chain {cid}")

    for entry in ("5YJG", "5YJH"):
        path = ROOT / "data" / f"{entry}.pdb"
        ch = PDBParser(QUIET=True).get_structure(entry, str(path))[0]["A"]
        table2[entry, "A"] = measure(areas(ch, (496, 631)), areas(ch), 611, "ESDIMTTNGV")

    check_table(
        "motif_copies.csv",
        s3,
        ["chain", "window"],
        ["rsa_isolated_domain", "rsa_in_protein", "lost_on_assembly"],
    )
    check_table(
        "motif_burial_by_copy.csv",
        s3,
        ["chain", "window"],
        ["rsa_in_domain", "rsa_in_protein", "buried_on_assembly"],
    )
    check_table(
        "motif_occlusion_paralogue.csv",
        table2,
        ["pdb", "chain"],
        ["rsa_in_isolated_D4", "rsa_in_protein", "lost_on_assembly"],
    )
    with (RESULTS / "motif_window_accessibility.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    with (RESULTS / "table2_window_rsa.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(
            ["protein", "structure_1", "structure_2", "decrease_1", "decrease_2", "mean_decrease"]
        )
        for name, i, j in [
            ("TGFBIp", ("5NV6", "A"), ("5NV6", "B")),
            ("periostin", ("5YJG", "A"), ("5YJH", "A")),
        ]:
            a, b = table2[i][2], table2[j][2]
            writer.writerow(
                [name, "_".join(i), "_".join(j), round(a, 6), round(b, 6), round((a + b) / 2, 6)]
            )
    print("Window RSA verified against scripts 19, 34 and 44.")


if __name__ == "__main__":
    main()
