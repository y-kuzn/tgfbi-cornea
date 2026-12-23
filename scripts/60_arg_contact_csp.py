#!/usr/bin/env python3
"""Map Arg464 contacts and amide shifts."""

import csv
from collections import Counter
from pathlib import Path
from statistics import median

from Bio import SeqIO
from Bio.PDB import MMCIFParser, PDBParser, NeighborSearch
from Bio.PDB.Polypeptide import protein_letters_3to1 as AA

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
TARGETS = [
    ("5NV6", "AB", "WT", 464, 620, "ATNGV"),
    ("7ASG", "A", "R555W", 464, 620, "ATNGV"),
    ("7AS7", "A", "R124H", 464, 620, "ATNGV"),
    ("5YJG", "A", "WT", 458, 616, "TTNGV"),
    ("5YJH", "A", "WT", 458, 616, "TTNGV"),
]
CUTOFF = 5.0


def heavy(residue):
    return [atom for atom in residue if atom.element not in {"H", "D"}]


def load(entry):
    path = DATA / (entry + (".pdb" if entry.startswith("5YJ") else ".cif"))
    parser = PDBParser(QUIET=True) if path.suffix == ".pdb" else MMCIFParser(QUIET=True)
    return parser.get_structure(entry, str(path))[0]


def measurements(arg, residue):
    distance, left, right = min(
        (float(a - b), a.name, b.name) for a in heavy(arg) for b in heavy(residue)
    )
    return dict(
        arg_atom=left,
        target_atom=right,
        min_heavy_A=round(distance, 5),
        min_to_backbone_N_A=round(min(float(a - residue["N"]) for a in heavy(arg)), 5),
        NH1_to_O_A=round(float(arg["NH1"] - residue["O"]), 5),
        NH2_to_O_A=round(float(arg["NH2"] - residue["O"]), 5),
        below_4A=int(distance < 4),
        below_4_5A=int(distance < 4.5),
        below_5A=int(distance < CUTOFF),
        below_5_5A=int(distance < 5.5),
    )


def write(name, rows):
    with (RESULTS / name).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def sequence_checks():
    records = SeqIO.to_dict(SeqIO.parse(DATA / "tgfbi_linsi.fasta", "fasta"))
    human = records["Homo_sapiens_Q15582"].seq
    columns = [i for i, letter in enumerate(human) if letter != "-"]
    rows = []
    for pos in (201, 336, 464, 620, 621, 622, 623, 624):
        col = columns[pos - 1]
        counts = Counter(seq.seq[col] for seq in records.values())
        gaps = counts.pop("-", 0)
        if pos == 464 and (counts != {"R": 125} or gaps != 1):
            raise ValueError(f"Review R464 column: {counts}, gaps={gaps}")
        rows.append(
            dict(
                position=pos,
                human=human[col],
                n_sequences=len(records),
                gaps=gaps,
                n_matching=counts[human[col]],
                counts=" ".join(f"{aa}:{n}" for aa, n in sorted(counts.items())),
            )
        )
    write("arg_contact_conservation.csv", rows)


def aligned_pairs():
    """Map Arg464 and the motif to each aligned domain pair."""
    domains = SeqIO.to_dict(SeqIO.parse(DATA / "fas1_domains_aln.fasta", "fasta"))

    def columns(domain):
        return [i for i, letter in enumerate(domain) if letter != "-"]

    arg_col = columns(domains["Chordata_Q15582_D3"].seq)[464 - 375]
    span = columns(domains["Chordata_Q15582_D4"].seq)[619 - 502 : 626 - 502]
    window = span[1:-1]
    rows = []
    for entry, chains, acc in (
        ("5NV6", "AB", "Q15582"),
        ("5YJG", "A", "Q15063"),
        ("5YJH", "A", "Q15063"),
    ):
        model = load(entry)
        for cid in chains:
            chain = model[cid]
            protein = [r for r in chain if r.id[0] == " " and r.resname in AA]
            sequence = "".join(AA[r.resname] for r in protein)
            mapping = {}
            for i in range(1, 5):
                row = str(domains[f"Chordata_{acc}_D{i}"].seq)
                ungapped = row.replace("-", "")
                if sequence.count(ungapped) != 1:
                    raise ValueError(f"Ambiguous mapping for {entry} {cid} domain {i}")
                start = sequence.index(ungapped)
                mapping[i] = dict(zip(columns(row), protein[start : start + len(ungapped)]))
            first = 615 if acc == "Q15063" else 619
            if [mapping[4][col].id[1] for col in span] != list(range(first, first + 7)):
                raise ValueError(f"Check FAS1-4 alignment in {entry} {cid}")
            for i in range(1, 4):
                anchor = mapping[i][arg_col]
                for k, col in enumerate(window, 1):
                    target = mapping[i + 1][col]
                    distance, atom, partner = min(
                        (float(a - b), a.name, b.name) for a in heavy(anchor) for b in heavy(target)
                    )
                    rows.append(
                        dict(
                            entry=entry,
                            chain=cid,
                            preceding_domain=i,
                            anchor=anchor.id[1],
                            anchor_aa=AA[anchor.resname],
                            target_domain=i + 1,
                            motif_position=k,
                            target=target.id[1],
                            target_aa=AA[target.resname],
                            anchor_atom=atom,
                            target_atom=partner,
                            min_heavy_A=round(distance, 5),
                            below_5A=int(distance < CUTOFF),
                        )
                    )
                if i == 3 or (entry == "5NV6" and i == 1):
                    expected = 458 if acc == "Q15063" else (464 if i == 3 else 201)
                    if anchor.id[1] != expected or [r["below_5A"] for r in rows[-5:]] != [
                        1,
                        1,
                        1,
                        1,
                        0,
                    ]:
                        raise ValueError(f"Review aligned pair in {entry} {cid} domain {i}")
    return rows


def geometry():
    rows, flanks = [], []
    for entry, chains, variant, arg_pos, start, motif in TARGETS:
        model = load(entry)
        for cid in chains:
            chain = model[cid]
            arg = chain[arg_pos]
            if arg.resname != "ARG" or not {"NH1", "NH2"} <= set(arg.child_dict):
                raise ValueError(f"Missing Arg atoms in {entry} {cid}")
            sequence = "M" + motif + ("I" if arg_pos == 458 else "V")
            for offset, letter in enumerate(sequence, start=-1):
                pos = start + offset
                residue = chain[pos]
                if AA[residue.resname] != letter:
                    raise ValueError(f"Unexpected sequence in {entry} {cid} at {pos}")
                row = dict(
                    entry=entry,
                    chain=cid,
                    variant=variant,
                    arg=arg_pos,
                    residue=pos,
                    aa=letter,
                )
                if 0 <= offset < len(motif):
                    row["motif_position"] = offset + 1
                    rows.append(row)
                else:
                    row["tgfbip_position"] = 620 + offset
                    flanks.append(row)
                row.update(measurements(arg, residue))
            if [r["below_5A"] for r in rows[-5:]] != [1, 1, 1, 1, 0]:
                raise ValueError(f"Review Arg contact pattern in {entry} {cid}")
    print(
        "Largest minimum distance, positions 1-4:",
        max(r["min_heavy_A"] for r in rows if r["motif_position"] < 5),
    )
    print(
        "Smallest minimum distance, position 5:",
        min(r["min_heavy_A"] for r in rows if r["motif_position"] == 5),
    )
    return rows, flanks


def contact_map(chain, start, end):
    index = NeighborSearch(
        [atom for r in chain if r.id[0] == " " and start <= r.id[1] <= end for atom in heavy(r)]
    )
    return {
        p: sorted(
            {r.id[1] for atom in heavy(chain[p]) for r in index.search(atom.coord, CUTOFF, "R")}
        )
        for p in range(502, 634)
        if p in chain
    }


def csp_comparison():
    with (RESULTS / "TGFBI_Supplementary_Data_CSP.csv").open(newline="") as stream:
        csp = list(csv.DictReader(stream))
    positions = [int(r["tgfbip_residue"]) for r in csp]
    if len(set(positions)) != 112 or len(positions) != 112:
        raise ValueError("Expected the 112 unique positions from script 56")
    chain = load("5NV6")["A"]
    core = contact_map(chain, 375, 498)
    extended = contact_map(chain, 375, 501)
    rows = []
    for pos, shifts in zip(positions, csp):
        if AA[chain[pos].resname] != shifts["amino_acid"] or bool(core[pos]) != bool(
            int(shifts["fas1_3_contact"])
        ):
            raise ValueError(f"Sequence or contact mismatch at {pos}")
        row = dict(
            position=pos,
            aa=shifts["amino_acid"],
            partners_375_498=" ".join(map(str, core[pos])),
            partners_375_501=" ".join(map(str, extended[pos])),
            **measurements(chain[464], chain[pos]),
        )
        for name, value in shifts.items():
            if "_csp" in name or "_above_cutoff" in name:
                row[name] = value
        for ref in ("18466", "11311"):
            for nucleus in ("hn", "n"):
                delta = float(shifts[f"tandem_{nucleus}_ppm"]) - float(
                    shifts[f"bmr{ref}_{nucleus}_ppm"]
                )
                row[f"delta_{nucleus}_{ref}_ppm"] = round(delta, 6)
        rows.append(row)
    sensitivity = []
    for ref in ("18466", "11311"):
        for mode in ("raw", "centered"):
            field = f"tandem_vs_{ref}_csp_{mode}_ppm"
            values = [float(r[field]) for r in rows]
            for row, value in zip(rows, values):
                row[f"rank_{ref}_{mode}"] = 1 + sum(other > value for other in values)
            med = median(values)
            mad = median(abs(v - med) for v in values)
            # Vary the cutoff separately for each CSP series.
            for k in (2.5, 3.0, 3.5):
                threshold = med + k * 1.4826 * mad
                hits = []
                for row, value in zip(rows, values):
                    pos = row["position"]
                    if k == 3:
                        flag = int(row[f"tandem_vs_{ref}_above_cutoff_{mode}"])
                        if flag != int(value > threshold):
                            raise ValueError(f"Check CSP rounding at {pos}")
                        row[f"margin_{ref}_{mode}_ppm"] = round(value - threshold, 8)
                    if value > threshold:
                        hits.append(pos)
                local = [p for p in hits if 620 <= p <= 624]
                if k == 3 and local != [620, 621, 622, 623]:
                    raise ValueError(f"Review the CSP profile for {ref} {mode}")
                sensitivity.append(
                    dict(
                        reference=ref,
                        mode=mode,
                        scaled_MAD_multiplier=k,
                        threshold_ppm=round(threshold, 8),
                        total_above=len(hits),
                        above_in_619_625=" ".join(str(p) for p in hits if 619 <= p <= 625),
                    )
                )
            motif = [r for r in rows if 620 <= r["position"] <= 624]
            order = sorted(motif, key=lambda r: float(r[field]), reverse=True)
            if [r["position"] for r in order] != [621, 620, 622, 623, 624]:
                raise ValueError("Review assignment coverage or CSP rank order within ATNGV")
    write("arg464_csp.csv", rows)
    write("arg464_csp_thresholds.csv", sensitivity)
    print(
        "Arg464 neighbours among the 112 positions:", [r["position"] for r in rows if r["below_5A"]]
    )


def repeat_contacts():
    rows = []
    for chain in load("5NV6"):
        if chain.id not in "AB":
            continue
        for domain, lo, hi, start in [(1, 103, 239, 224), (2, 240, 374, 359), (4, 502, 635, 620)]:
            index = NeighborSearch(
                [a for r in chain if r.id[0] == " " and not lo <= r.id[1] <= hi for a in heavy(r)]
            )
            for offset, letter in enumerate("ATNGV"):
                r = chain[start + offset]
                if AA[r.resname] != letter:
                    raise ValueError("Unexpected ATNGV window")
                partners = {
                    p.id[1] for atom in heavy(r) for p in index.search(atom.coord, CUTOFF, "R")
                }
                labels = [AA[chain[p].resname] + str(p) for p in sorted(partners)]
                rows.append(
                    dict(
                        chain=chain.id,
                        domain=domain,
                        residue=start + offset,
                        aa=letter,
                        other_domain_partners_lt5A=" ".join(labels),
                    )
                )
    return rows


if __name__ == "__main__":
    RESULTS.mkdir(exist_ok=True)
    sequence_checks()
    write("aligned_domain_pair_distances.csv", aligned_pairs())
    motif, flanks = geometry()
    write("arg_motif_distances.csv", motif)
    write("arg_flank_distances.csv", flanks)
    csp_comparison()
    write("atngv_interdomain_contacts.csv", repeat_contacts())
