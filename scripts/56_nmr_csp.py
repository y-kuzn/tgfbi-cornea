#!/usr/bin/env python3
"""Recalculate amide CSPs and Table S7."""

import csv
from math import hypot
from pathlib import Path
from shlex import split
from statistics import median

from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import MMCIFParser


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
NMR = DATA / "nmr"
RESULTS = ROOT / "results"
CSV_NAME = "TGFBI_Supplementary_Data_CSP.csv"
SUMMARY_NAME = "nmr_csp_summary.csv"
COMPONENTS_NAME = "nmr_csp_components.csv"


def assignment_loop(path):
    """Read the NMR-STAR chemical shift loop."""
    with path.open(encoding="utf-8") as stream:
        tags = []
        for line in stream:
            field = line.strip()
            if field.startswith("_Atom_chem_shift."):
                tags.append(field.split(".", 1)[1])
            elif tags and field:
                break
        if not tags:
            raise ValueError(f"No assigned chemical-shift loop in {path.name}")
        while field != "stop_":
            if field and not field.startswith("#"):
                fields = split(field)
                if len(fields) != len(tags):
                    raise ValueError(f"Unexpected shift row in {path.name}")
                yield dict(zip(tags, fields))
            field = next(stream).strip()


def bmrb_amides(accession):
    amino_acids = {}
    shifts = {}
    for row in assignment_loop(NMR / f"bmr{accession}_3.str"):
        atom = row["Atom_ID"]
        if atom not in {"H", "N"} or row["Val"] in {".", "?"}:
            continue
        position = (
            int(row["Comp_index_ID"]) + 494 if accession == 11311 else int(row["Auth_seq_ID"])
        )
        aa = protein_letters_3to1[row["Comp_ID"]]
        if position in amino_acids and amino_acids[position] != aa:
            raise ValueError(f"Conflicting residue identities in BMRB {accession} at {position}")
        amino_acids[position] = aa
        values = shifts.setdefault(position, {})
        if atom in values:
            raise ValueError(f"Duplicate {atom} assignment in BMRB {accession} at {position}")
        values[atom] = float(row["Val"])
    return {pos: (amino_acids[pos], v["H"], v["N"]) for pos, v in shifts.items() if len(v) == 2}


def tandem_amides(path):
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    return {
        int(r["tgfbip_residue"]): (r["amino_acid"], float(r["hn_ppm"]), float(r["n_ppm"]))
        for r in rows
        if r["hn_ppm"] and r["n_ppm"]
    }


def heavy_atoms(residue):
    return [atom for atom in residue.get_atoms() if atom.element not in {"H", "D"}]


def interface_contacts(positions):
    chain = MMCIFParser(QUIET=True).get_structure("5NV6", str(DATA / "5NV6.cif"))[0]["A"]
    partner = [
        atom
        for residue in chain
        if residue.id[0] == " " and 375 <= residue.id[1] <= 498
        for atom in heavy_atoms(residue)
    ]
    return [any(a - b < 5.0 for a in heavy_atoms(chain[pos]) for b in partner) for pos in positions]


def differences(positions, sample, reference):
    return [(sample[p][1] - reference[p][1], sample[p][2] - reference[p][2]) for p in positions]


def centered(deltas):
    # Centre each nucleus separately before combining shifts.
    dh0 = median(dh for dh, _ in deltas)
    dn0 = median(dn for _, dn in deltas)
    return [(dh - dh0, dn - dn0) for dh, dn in deltas]


def csp(deltas):
    return [hypot(dh, dn / 5) for dh, dn in deltas]


def nitrogen_pct(dn, magnitude):
    return f"{100 * (dn / 5 / magnitude) ** 2:.4f}" if magnitude else ""


def summarize(values, contacts):
    med = median(values)
    threshold = med + 3 * 1.4826 * median(abs(v - med) for v in values)
    high = [int(v > threshold) for v in values]
    contact_values = [v for v, contact in zip(values, contacts) if contact]
    other_values = [v for v, contact in zip(values, contacts) if not contact]
    contact_high = sum(bit for bit, contact in zip(high, contacts) if contact)
    return high, [
        len(values),
        len(contact_values),
        f"{med:.4f}",
        f"{threshold:.4f}",
        contact_high,
        sum(high) - contact_high,
        f"{median(contact_values):.4f}",
        f"{median(other_values):.4f}",
    ]


def write_csv(path, headers, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(headers)
        writer.writerows(rows)


def main():
    tandem = tandem_amides(NMR / "kang2020_table1_amide.csv")
    aarhus, riken, r555w = (bmrb_amides(n) for n in (18466, 11311, 18467))
    # Use the same positions in all four comparisons.
    shared = tandem.keys() & aarhus.keys() & riken.keys() & r555w.keys()
    positions = sorted(pos for pos in shared if 515 <= pos <= 633)
    sequence = "".join((DATA / "tgfbi_prot.fasta").read_text(encoding="utf-8").splitlines()[1:])
    for pos in positions:
        aa = sequence[pos - 1]
        mutant = "W" if pos == 555 else aa
        if (tandem[pos][0], aarhus[pos][0], riken[pos][0], r555w[pos][0]) != (aa, aa, aa, mutant):
            raise ValueError(f"Assignment identities do not match Q15582 at residue {pos}")
    contacts = interface_contacts(positions)

    comparisons, components = [], []
    primary = {}
    for label, sample, reference in (
        ("tandem_vs_18466", tandem, aarhus),
        ("tandem_vs_11311", tandem, riken),
        ("isolated_11311_vs_18466", riken, aarhus),
        ("isolated_r555w_vs_wt", r555w, aarhus),
    ):
        deltas = differences(positions, sample, reference)
        raw = csp(deltas)
        if label == "isolated_r555w_vs_wt":
            raw = [round(value, 4) for value in raw]
        modes = [("raw", raw)]
        if sample is tandem:
            adjusted = centered(deltas)
            modes.append(("centered", csp(adjusted)))
            ref = label.split("_")[-1]
            for (mode, values), shifts in zip(modes, (deltas, adjusted)):
                for pos, (dh, dn), magnitude in zip(positions, shifts, values):
                    pct = nitrogen_pct(dn, magnitude)
                    if reference is aarhus and mode == "raw":
                        primary[pos] = pct
                    components.append([
                        pos, sequence[pos - 1], ref, mode, round(dh, 6), round(dn, 6),
                        f"{magnitude:.8f}", pct,
                    ])
        comparisons.append((label, modes))

    headers = ["tgfbip_residue", "amino_acid", "fas1_3_contact"]
    headers += [
        f"{label}_{atom}_ppm"
        for label in ("tandem", "bmr18466", "bmr11311")
        for atom in ("hn", "n")
    ]
    rows = [
        [
            pos,
            sequence[pos - 1],
            int(contact),
            *(format(v, "g") for sample in (tandem, aarhus, riken) for v in sample[pos][1:]),
        ]
        for pos, contact in zip(positions, contacts)
    ]
    summary_rows = []
    for label, modes in comparisons:
        suffixes = [f"_{mode}" for mode, _ in modes] if len(modes) == 2 else [""]
        highs = []
        for (mode, values), suffix in zip(modes, suffixes):
            headers.append(f"{label}_csp{suffix}_ppm")
            high, summary = summarize(values, contacts)
            highs.append(high)
            summary_rows.append([label, mode, *summary])
            precision = 4 if label == "isolated_r555w_vs_wt" else 8
            for row, value in zip(rows, values):
                row.append(f"{value:.{precision}f}")
        for suffix, high in zip(suffixes, highs):
            headers.append(f"{label}_above_cutoff{suffix}")
            for row, bit in zip(rows, high):
                row.append(bit)
    headers.append("tandem_vs_18466_raw_15n_pct")
    for row in rows:
        row.append(primary[row[0]])
    RESULTS.mkdir(exist_ok=True)
    write_csv(RESULTS / CSV_NAME, headers, rows)
    write_csv(
        RESULTS / COMPONENTS_NAME,
        [
            "tgfbip_residue", "amino_acid", "reference_bmrb", "processing",
            "delta_hn_ppm", "delta_n_ppm", "csp_ppm", "15n_pct_of_csp_squared",
        ],
        components,
    )
    write_csv(
        RESULTS / SUMMARY_NAME,
        [
            "comparison",
            "processing",
            "n_residues",
            "n_contacts",
            "median_csp_ppm",
            "cutoff_ppm",
            "contacts_above_cutoff",
            "other_above_cutoff",
            "contact_median_csp_ppm",
            "other_median_csp_ppm",
        ],
        summary_rows,
    )
    print(
        f"{len(positions)} matched residues, {sum(contacts)} contacts, "
        f"{len(components)} tandem comparisons across residues."
    )


if __name__ == "__main__":
    main()
