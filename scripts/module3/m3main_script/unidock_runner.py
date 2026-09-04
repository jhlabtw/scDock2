#!/usr/bin/env python3

import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem


# ============================================================
# Arguments
# ============================================================

def parse_args():

    parser = argparse.ArgumentParser(
        description="Uni-Dock local refinement runner"
    )

    parser.add_argument(
        "--protein",
        type=Path,
        required=True,
        help="Receptor PDB file",
    )

    parser.add_argument(
        "--diffdock-output",
        type=Path,
        required=True,
        help="DiffDock output folder for one protein",
    )

    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Uni-Dock output folder for one protein (e.g. unidock_results/<gene>)",
    )

    parser.add_argument(
        "--paired-batch-size",
        type=int,
        default=5,
    )

    parser.add_argument(
        "--padding",
        type=float,
        default=4.0,
        help="Additional box size in Angstrom",
    )

    return parser.parse_args()


# ============================================================
# Command helper
# ============================================================

def run_command(command, step):

    print(f"[Uni-Dock] {step}")

    result = subprocess.run(command)

    if result.returncode != 0:
        sys.exit(
            f"ERROR: {step} failed"
        )

    print(f"[Uni-Dock] {step} completed")

# ============================================================
# Receptor preparation
# ============================================================

def prepare_receptor(
    protein_pdb: Path,
    protein_pdbqt: Path,
):

    protein_pdbqt.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    print("[Uni-Dock] Receptor preparation")

    command = [
        "unidocktools",
        "proteinprep",

        "-r",
        str(protein_pdb),

        "-o",
        str(protein_pdbqt),
    ]

    run_command(
        command,
        "Receptor preparation",
    )

# ============================================================
# Ligand preparation
# ============================================================

def ligand_prepare(
    ligand_index: Path,
    prepared_dir: Path,
):

    prepared_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    command = [
        "unidocktools",
        "ligandprep",

        "-i",
        str(ligand_index),

        "-sd",
        str(prepared_dir),

        "-sf",
        "sdf",

        "-ufn",
    ]

    run_command(
        command,
        "Ligand preparation",
    )


# ============================================================
# Calculate local boxes
# ============================================================

def calculate_boxes(
    prepared_dir: Path,
    padding: float,
):

    prepared_files = sorted(
        prepared_dir.glob("*.sdf")
    )

    if not prepared_files:
        sys.exit(
            f"ERROR: No prepared ligands found in "
            f"{prepared_dir}"
        )

    boxes = []

    for sdf_path in prepared_files:

        supplier = Chem.SDMolSupplier(
            str(sdf_path),
            removeHs=False,
        )

        if not supplier or supplier[0] is None:

            sys.exit(
                f"ERROR: Cannot read prepared ligand: "
                f"{sdf_path.name}"
            )

        mol = supplier[0]

        if mol.GetNumConformers() == 0:

            sys.exit(
                f"ERROR: No conformer found: "
                f"{sdf_path.name}"
            )

        conf = mol.GetConformer()

        coords = np.array([
            list(conf.GetAtomPosition(i))
            for i in range(mol.GetNumAtoms())
        ])

        xyz_min = coords.min(axis=0)
        xyz_max = coords.max(axis=0)

        # Same logic used in the original test:
        #
        # center = midpoint of ligand bounding box
        # size   = ligand dimensions + 4 Å padding

        center = (
            xyz_min + xyz_max
        ) / 2.0

        size = (
            xyz_max - xyz_min
        ) + padding

        boxes.append({
            "ligand": sdf_path.stem,
            "sdf_path": sdf_path.resolve(),

            "center_x": float(center[0]),
            "center_y": float(center[1]),
            "center_z": float(center[2]),

            "size_x": float(size[0]),
            "size_y": float(size[1]),
            "size_z": float(size[2]),
        })

    return boxes


# ============================================================
# Write per-ligand grid configs
# ============================================================

def create_grid_configs(
    boxes,
    grid_dir: Path,
):

    grid_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    for record in boxes:

        config = {
            "center_x": record["center_x"],
            "center_y": record["center_y"],
            "center_z": record["center_z"],

            "size_x": record["size_x"],
            "size_y": record["size_y"],
            "size_z": record["size_z"],
        }

        grid_file = (
            grid_dir
            / f"{record['ligand']}_grid.json"
        )

        with grid_file.open(
            "w",
            encoding="utf-8",
        ) as handle:

            json.dump(
                config,
                handle,
                indent=2,
            )

            handle.write("\n")

        record["grid_file"] = (
            grid_file.resolve()
        )


# ============================================================
# Paired batch JSON
# ============================================================

def create_paired_batch(
    boxes,
    protein: Path,
    output_file: Path,
):

    paired_data = {}

    for record in boxes:

        ligand_name = record["ligand"]

        paired_data[ligand_name] = {
            "protein": str(
                protein.resolve()
            ),

            "ligand": str(
                record["sdf_path"]
            ),

            "ligand_config": str(
                record["grid_file"]
            ),
        }

    with output_file.open(
        "w",
        encoding="utf-8",
    ) as handle:

        json.dump(
            paired_data,
            handle,
            indent=2,
        )

        handle.write("\n")


# ============================================================
# Uni-Dock
# ============================================================

def run_unidock(
    paired_batch: Path,
    output_dir: Path,
    paired_batch_size: int,
):

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    command = [
        "unidock",

        "--paired_batch_size",
        str(paired_batch_size),

        "--ligand_index",
        str(paired_batch),

        "--local_only",

        "--scoring",
        "vina",

        "--num_modes",
        "1",

        "--dir",
        str(output_dir),

        "--verbosity",
        "1",
    ]

    run_command(
        command,
        "Local refinement",
    )


# ============================================================
# Main
# ============================================================

def main():

    args = parse_args()

    protein_pdb = (
        args.protein
        .expanduser()
        .resolve()
    )

    diffdock_output = (
        args.diffdock_output
        .expanduser()
        .resolve()
    )

    unidock_dir = (
        args.output
        .expanduser()
        .resolve()
    )

    # --------------------------------------------------------
    # Input paths
    # --------------------------------------------------------

    top20_dir = (
        diffdock_output
        / "top20_rank1"
    )

    ligand_index = (
        top20_dir
        / "ligand_index.txt"
    )

    # --------------------------------------------------------
    # Uni-Dock output structure
    # --------------------------------------------------------

    receptor_dir = (
        unidock_dir
        / "receptor"
    )

    protein_pdbqt = (
        receptor_dir
        / f"{protein_pdb.stem}.pdbqt"
    )

    prepared_dir = (
        unidock_dir
        / "prepared"
    )

    grid_dir = (
        unidock_dir
        / "paired_grids"
    )

    paired_batch = (
        unidock_dir
        / "paired_batch.json"
    )

    refined_dir = (
        unidock_dir
        / "local_refined"
    )

    # ========================================================
    # Validate
    # ========================================================

    if not protein_pdb.is_file():

        sys.exit(
            f"ERROR: Protein not found: "
            f"{protein_pdb}"
        )

    if not diffdock_output.is_dir():

        sys.exit(
            f"ERROR: DiffDock output not found: "
            f"{diffdock_output}"
        )

    if not ligand_index.is_file():

        sys.exit(
            f"ERROR: Ligand index not found: "
            f"{ligand_index}"
        )

    unidock_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    # ========================================================
    # Step 1
    # Receptor preparation
    # ========================================================

    prepare_receptor(
        protein_pdb,
        protein_pdbqt,
    )

    # ========================================================
    # Step 2
    # Ligand preparation
    # ========================================================

    ligand_prepare(
        ligand_index,
        prepared_dir,
    )

    # ========================================================
    # Step 3
    # Local boxes
    # ========================================================

    print(
        "[Uni-Dock] Calculate local boxes"
    )

    boxes = calculate_boxes(
        prepared_dir,
        args.padding,
    )

    print(
        "[Uni-Dock] Calculate local boxes completed"
    )

    # ========================================================
    # Step 4
    # Grid configs
    # ========================================================

    print(
        "[Uni-Dock] Create paired grid configs"
    )

    create_grid_configs(
        boxes,
        grid_dir,
    )

    print(
        "[Uni-Dock] Create paired grid configs completed"
    )

    # ========================================================
    # Step 5
    # paired_batch.json
    # ========================================================

    print(
        "[Uni-Dock] Create paired batch"
    )

    create_paired_batch(
        boxes,
        protein_pdbqt,
        paired_batch,
    )

    print(
        "[Uni-Dock] Create paired batch completed"
    )

    # ========================================================
    # Step 6
    # Local refinement
    # ========================================================

    run_unidock(
        paired_batch,
        refined_dir,
        args.paired_batch_size,
    )

    print(
        "[Uni-Dock] Completed"
    )


if __name__ == "__main__":
    main()