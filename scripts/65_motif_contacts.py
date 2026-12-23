#!/usr/bin/env python3
"""Check motif contacts, accessibility and paired model counts."""
from pathlib import Path
import csv
from collections import Counter

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
TANDEMS = OUT / "tandems"


def read(name, folder=OUT):
    with (folder / (name + ".csv")).open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def check(test, label):
    if not test:
        raise ValueError(label)


def compare():
    sasa = read("motif_window_accessibility")
    asn = read("asparagine_stitch_bonds")
    crystals = read("crystals", TANDEMS)
    atoms = read("sidechain_backbone_pairs")
    aligned = read("aligned_domain_pair_distances")
    other = read("atngv_interdomain_contacts")
    rows = []
    for r in sasa:
        if r["sequence"] != "ATNGV":
            continue
        start = int(r["window"].split("-")[0])
        cid = r["chain"]
        partners = sorted(
            int(x["partner"])
            for x in asn
            if x["entry"] == "5NV6" and x["chain"] == cid and int(x["asn"]) == start + 2
        )
        check(len(partners) == 3, "Asn contacts")
        inter = [
            x
            for x in atoms
            if x["chain"] == cid
            and int(x["target"]) == start
            and x["backbone"] == "O"
            and x["interdomain"] == "1"
        ]
        match = [
            x
            for x in crystals
            if x["entry"] == "5NV6" and x["chain"] == cid and int(x["k"]) == start
        ]
        anchor = ""
        if start == 224:
            check(not match and not inter and float(r["decrease_on_assembly"]) == 0, "FAS1-1")
            segment = [x for x in other if x["domain"] == "1" and x["chain"] == cid]
            check(
                len(segment) == 5 and not any(x["other_domain_partners_lt5A"] for x in segment),
                "FAS1-1 neighbours",
            )
        else:
            check(
                len(match) == 1 and {x["partner"] for x in inter} == {match[0]["i"]}, "Ala contacts"
            )
            anchor = match[0]["anchor"] + match[0]["i"]
            dist = min(float(x["distance_A"]) for x in inter)
            check(abs(dist - float(match[0]["tip_to_first_CO_A"])) < 1e-4, "Carbonyl distances")
            profile = [
                x
                for x in aligned
                if x["entry"] == "5NV6" and x["chain"] == cid and x["anchor"] == match[0]["i"]
            ]
            check(
                len(profile) == 5
                and all(
                    abs(
                        float(x["min_heavy_A"])
                        - float(match[0]["min_" + x["motif_position"] + "_A"])
                    )
                    < 1e-4
                    for x in profile
                ),
                "Aligned contacts",
            )
        distances = " ".join(f"{x['side_chain']}={x['distance_A']}" for x in inter)
        rows.append(
            dict(
                **r,
                asn_position=start + 2,
                backbone_partners=" ".join(map(str, partners)),
                external_partner=anchor,
                external_to_Ala_O_A=distances,
            )
        )
    check(len(rows) == 6, "ATNGV copies")
    with (OUT / "motif_contact_summary.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def validate():
    pairs = read("both_ATNGV", TANDEMS)
    check(Counter(r["aa201"] for r in pairs) == dict(Q=84, H=6, K=4, Y=1), "Paired sequences")
    check(
        all((r["aa213"], r["aa464"], r["aa475"]) == ("N", "R", "E") for r in pairs),
        "Internal sites",
    )
    screened = [r for r in pairs if r["confidence_screen"] == "1"]
    check(Counter(r["aa201"] for r in screened) == dict(Q=75, H=5, K=4, Y=1), "Model counts")
    models = {(r["name"], r["pair"]): r for r in read("afdb_measurements", TANDEMS)}
    for cut in (3, 3.5, 4):
        for r in screened:
            m = models[r["name"], "D1-D2"]
            for key in ("min_1_A", "side_to_first_CO_A"):
                check((float(m[key]) <= cut) == (float(r["d12_CO"]) <= cut), "Ala359")
            check(
                max(float(r[k]) for k in ["d12_backbone", "d34_CO", "d34_backbone", "d34_internal"])
                <= cut,
                "Tandem contacts",
            )
            check(float(r["d12_internal"]) > cut and float(m["min_2_A"]) < 5, "FAS1-1/2")
        hits = Counter(r["aa201"] for r in screened if float(r["d12_CO"]) <= cut)
        check(hits == {"Q": 70}, "D2 carbonyl contacts")
    check(all(r["pattern34"] == "11110" for r in screened), "D3-D4 contact pattern")
    check(sum(r["pattern12"] == "11110" for r in screened) == 70, "D1-D2 contact pattern")
    crystals = read("crystals", TANDEMS)
    check(len(crystals) == 12, "Structure coverage")
    for r in crystals:
        if r["anchor"] == "R":
            check(
                max(
                    float(r[k])
                    for k in (
                        "tip_to_first_CO_A",
                        "tip_to_internal_side_O_A",
                        "backbone_N_to_internal_side_O_A",
                    )
                )
                < 3.5,
                "Arg contacts",
            )
        if r["anchor"] == "Q":
            check(
                float(r["tip_to_first_CO_A"]) < 3.5 and float(r["tip_to_internal_side_O_A"]) > 6,
                "Gln contacts",
            )
    control = read("sidechain_backbone_control")
    for cid, n, pct in (("A", 591, 83.1), ("B", 585, 80.3)):
        item = next(
            r
            for r in control
            if r["chain"] == cid
            and r["unit"] == "atom_pairs"
            and r["scope"] == "all"
            and r["window"] == "620-624"
        )
        check(
            (int(item["n_windows"]), int(item["count"]), float(item["percentile"])) == (n, 2, pct),
            "Side-chain control",
        )


if __name__ == "__main__":
    compare()
    validate()
