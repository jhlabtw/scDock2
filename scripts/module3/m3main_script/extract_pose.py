#!/usr/bin/env python3

import json
import math
import csv
import sys
from pathlib import Path


TOP_PERCENT = 0.20


def split_sdf_records(sdf_text):
    """
    Split a multi-SDF string into individual molecule records.
    """
    records = []

    for block in sdf_text.split("$$$$"):
        block = block.strip()

        if block:
            records.append(block + "\n$$$$\n")

    return records


def get_ligand_id(sdf_record):
    """
    Use the first line of the original ligand SDF as ligand ID.
    """
    lines = sdf_record.splitlines()

    if not lines:
        return None

    ligand_id = lines[0].strip()

    return ligand_id if ligand_id else None


def valid_pose(pose):
    """
    Basic validation for DiffDock rank-1 SDF output.
    """
    if not isinstance(pose, str):
        return False

    pose = pose.strip()

    if not pose:
        return False

    # Basic mol block check
    if "M  END" not in pose:
        return False

    return True


def main():

    if len(sys.argv) != 2:
        print(
            "Usage:\n"
            "  python extract_diffdock_top20.py <diffdock_output_folder>"
        )
        sys.exit(1)

    input_dir = Path(sys.argv[1]).expanduser().resolve()

    if not input_dir.exists():
        print(f"[ERROR] Folder not found: {input_dir}")
        sys.exit(1)

    # ---------------------------------------------------------
    # Find DiffDock JSON files
    # ---------------------------------------------------------

    batch_dir = input_dir / "batch"

    if not batch_dir.is_dir():
        print(f"[ERROR] Batch folder not found: {batch_dir}")
        sys.exit(1)

    json_files = sorted(batch_dir.glob("batch_*.json"))

    if not json_files:
        print(f"[ERROR] No batch JSON files found in: {batch_dir}")
        sys.exit(1)

    print(f"Found {len(json_files)} JSON files")

    # ---------------------------------------------------------
    # Output
    # ---------------------------------------------------------

    output_dir = input_dir / "top20_rank1"
    sdf_dir = output_dir / "sdf"

    output_dir.mkdir(exist_ok=True)
    sdf_dir.mkdir(exist_ok=True)

    selected_csv = output_dir / "selected_ligands.csv"
    dropout_csv = output_dir / "dropout.csv"
    ligand_index = output_dir / "ligand_index.txt"

    # ---------------------------------------------------------
    # Parse DiffDock results
    # ---------------------------------------------------------

    valid_records = []
    dropouts = []

    for json_file in json_files:

        try:
            with json_file.open("r", encoding="utf-8") as f:
                data = json.load(f)

        except Exception as e:
            dropouts.append({
                "ligand_id": "",
                "source_batch": json_file.name,
                "reason": f"JSON read error: {e}"
            })
            continue

        ligand_text = data.get("ligand", "")
        ligand_positions = data.get("ligand_positions", [])
        confidences = data.get("position_confidence", [])
        statuses = data.get("status", [])

        original_ligands = split_sdf_records(ligand_text)

        n = max(
            len(original_ligands),
            len(ligand_positions),
            len(confidences),
            len(statuses),
        )

        for i in range(n):

            # ---------------------------------------------
            # Ligand ID
            # ---------------------------------------------

            if i < len(original_ligands):
                ligand_id = get_ligand_id(original_ligands[i])
            else:
                ligand_id = None

            if not ligand_id:
                ligand_id = f"{json_file.stem}_{i}"

            # ---------------------------------------------
            # Status
            # ---------------------------------------------

            status = statuses[i] if i < len(statuses) else None

            if str(status).lower() not in ("success", "0"):
                dropouts.append({
                    "ligand_id": ligand_id,
                    "source_batch": json_file.name,
                    "reason": f"DiffDock status: {status}"
                })
                continue

            # ---------------------------------------------
            # Rank-1 pose
            # ---------------------------------------------

            if i >= len(ligand_positions):

                dropouts.append({
                    "ligand_id": ligand_id,
                    "source_batch": json_file.name,
                    "reason": "Missing ligand_positions"
                })
                continue

            poses = ligand_positions[i]

            if not poses:

                dropouts.append({
                    "ligand_id": ligand_id,
                    "source_batch": json_file.name,
                    "reason": "No poses"
                })
                continue

            rank1_pose = poses[0]

            if not valid_pose(rank1_pose):

                dropouts.append({
                    "ligand_id": ligand_id,
                    "source_batch": json_file.name,
                    "reason": "Invalid rank-1 SDF"
                })
                continue

            # ---------------------------------------------
            # Rank-1 confidence
            # ---------------------------------------------

            if i >= len(confidences):

                dropouts.append({
                    "ligand_id": ligand_id,
                    "source_batch": json_file.name,
                    "reason": "Missing confidence"
                })
                continue

            ligand_conf = confidences[i]

            if isinstance(ligand_conf, list):

                if not ligand_conf:
                    dropouts.append({
                        "ligand_id": ligand_id,
                        "source_batch": json_file.name,
                        "reason": "Empty confidence"
                    })
                    continue

                confidence = ligand_conf[0]

            else:
                confidence = ligand_conf

            try:
                confidence = float(confidence)

            except (TypeError, ValueError):

                dropouts.append({
                    "ligand_id": ligand_id,
                    "source_batch": json_file.name,
                    "reason": "Invalid confidence"
                })
                continue

            if not math.isfinite(confidence):

                dropouts.append({
                    "ligand_id": ligand_id,
                    "source_batch": json_file.name,
                    "reason": "Non-finite confidence"
                })
                continue

            # DiffDock failure sentinel
            if confidence <= -999:

                dropouts.append({
                    "ligand_id": ligand_id,
                    "source_batch": json_file.name,
                    "reason": f"Invalid confidence: {confidence}"
                })
                continue

            valid_records.append({
                "ligand_id": ligand_id,
                "confidence": confidence,
                "source_batch": json_file.name,
                "rank1_pose": rank1_pose
            })

    # ---------------------------------------------------------
    # Sort by DiffDock confidence
    # ---------------------------------------------------------

    valid_records.sort(
        key=lambda x: x["confidence"],
        reverse=True
    )

    # ---------------------------------------------------------
    # Top 20%
    # ---------------------------------------------------------

    n_valid = len(valid_records)
    n_select = math.ceil(n_valid * TOP_PERCENT)

    selected = valid_records[:n_select]

    # ---------------------------------------------------------
    # Write SDF files
    # ---------------------------------------------------------

    for rank, record in enumerate(selected, start=1):

        ligand_id = record["ligand_id"]

        sdf_path = sdf_dir / f"{ligand_id}_rank1.sdf"

        pose = record["rank1_pose"].rstrip()

        if not pose.endswith("$$$$"):
            pose += "\n$$$$"

        sdf_path.write_text(
            pose + "\n",
            encoding="utf-8"
        )

        record["rank"] = rank
        record["sdf_path"] = str(sdf_path.resolve())

    # ---------------------------------------------------------
    # selected_ligands.csv
    # ---------------------------------------------------------

    with selected_csv.open(
        "w",
        newline="",
        encoding="utf-8"
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=[
                "rank",
                "ligand_id",
                "confidence",
                "source_batch",
                "sdf_path"
            ]
        )

        writer.writeheader()

        for record in selected:

            writer.writerow({
                "rank": record["rank"],
                "ligand_id": record["ligand_id"],
                "confidence": record["confidence"],
                "source_batch": record["source_batch"],
                "sdf_path": record["sdf_path"]
            })

    # ---------------------------------------------------------
    # ligand_index.txt
    # ---------------------------------------------------------

    with ligand_index.open(
        "w",
        encoding="utf-8"
    ) as f:

        for record in selected:
            f.write(record["sdf_path"] + "\n")

    # ---------------------------------------------------------
    # dropout.csv
    # ---------------------------------------------------------

    with dropout_csv.open(
        "w",
        newline="",
        encoding="utf-8"
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=[
                "ligand_id",
                "source_batch",
                "reason"
            ]
        )

        writer.writeheader()
        writer.writerows(dropouts)

    # ---------------------------------------------------------
    # Summary
    # ---------------------------------------------------------

    print()
    print("=" * 60)
    print("DiffDock Top 20% Extraction Summary")
    print("=" * 60)

    total_ligands = n_valid + len(dropouts)

    print(f"Total DiffDock ligands   : {total_ligands}")
    print(f"Invalid / failed         : {len(dropouts)}")
    print(f"Valid rank-1 poses       : {n_valid}")

    print("-" * 60)

    print(f"Selection                : Top {TOP_PERCENT * 100:.0f}% confidence")
    print(f"Selected for Uni-Dock    : {len(selected)}")

    if selected:
        print(
            f"Confidence cutoff        : "
            f">= {selected[-1]['confidence']:.6f}"
        )

    print("-" * 60)

    print(f"Rank-1 SDF folder        : {sdf_dir}")
    print(f"Ligand index             : {ligand_index}")
    print(f"Selected ligand summary  : {selected_csv}")
    print(f"Failed / invalid summary : {dropout_csv}")

    print("=" * 60)


if __name__ == "__main__":
    main()