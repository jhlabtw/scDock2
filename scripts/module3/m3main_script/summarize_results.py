#!/usr/bin/env python3
"""Write the ranking table of one protein: drug name and Uni-Dock affinity.

Reads <unidock-output>/local_refined/<CID>_rank1_score.txt (one
`affinity(kcal/mol)[0]=...` line per drug) and writes a CSV with two columns,
`drug` and `unidock_affinity_kcal_mol`, sorted from the most negative affinity.

Drug names come from <drug-folder>/drug_info.csv (columns cas,cid,name). Without
that file, or for a CID that is not in it, the CID is used as the name.
"""

import argparse
import csv
import re
from pathlib import Path

SCORE_SUFFIX = "_rank1_score.txt"
AFFINITY = re.compile(r"affinity\(kcal/mol\)\[\d+\]\s*=\s*(-?\d+(?:\.\d+)?)")


def parse_args():

    parser = argparse.ArgumentParser(
        description="Write the ranking table of one protein"
    )

    parser.add_argument(
        "--unidock-output",
        type=Path,
        required=True,
        help="Uni-Dock output folder for one protein (e.g. unidock_results/<gene>)",
    )

    parser.add_argument(
        "--drug-folder",
        type=Path,
        required=True,
        help="Folder containing ligand SDF files (and optionally drug_info.csv)",
    )

    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="CSV file to write (e.g. docking_by_protein/<gene>.csv)",
    )

    return parser.parse_args()


def read_drug_names(drug_folder: Path):

    drug_info = drug_folder / "drug_info.csv"

    if not drug_info.is_file():
        return {}

    with drug_info.open(newline="", encoding="utf-8") as handle:
        return {
            row["cid"]: row["name"]
            for row in csv.DictReader(handle)
            if row.get("cid") and row.get("name")
        }


def main():

    args = parse_args()

    names = read_drug_names(args.drug_folder.expanduser().resolve())

    rows = []

    for score_file in sorted(
        (args.unidock_output / "local_refined").glob(f"*{SCORE_SUFFIX}")
    ):

        cid = score_file.name[: -len(SCORE_SUFFIX)]
        match = AFFINITY.search(score_file.read_text())

        if match is None:
            print(f"WARNING: no affinity found in {score_file}")
            continue

        rows.append({
            "drug": names.get(cid, cid),
            "unidock_affinity_kcal_mol": float(match.group(1)),
        })

    if not rows:
        print(f"WARNING: no scores found in {args.unidock_output}; no table written")
        return

    rows.sort(key=lambda row: row["unidock_affinity_kcal_mol"])

    args.output.parent.mkdir(parents=True, exist_ok=True)

    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["drug", "unidock_affinity_kcal_mol"],
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"{len(rows)} drugs -> {args.output}")


if __name__ == "__main__":
    main()
