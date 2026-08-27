#!/usr/bin/env python3

import argparse
import subprocess
import sys
from pathlib import Path


# ============================================================
# Tools
# ============================================================

SCRIPT_DIR = Path(__file__).resolve().parent

RECEPTOR_DOWNLOADER = SCRIPT_DIR / "receptor_download.py"
DIFFDOCK_RUNNER = SCRIPT_DIR / "diffdock_nim_runner.py"
EXTRACT_POSE = SCRIPT_DIR / "extract_pose.py"
UNIDOCK_RUNNER = SCRIPT_DIR / "unidock_runner.py"


# ============================================================
# Arguments
# ============================================================

def parse_args():

    parser = argparse.ArgumentParser(
        description="Run scDock2 Module 3 pipeline"
    )

    parser.add_argument(
        "--project",
        type=Path,
        required=True,
        help="Project folder containing protein/",
    )

    parser.add_argument(
        "--drug-folder",
        type=Path,
        required=True,
        help="Folder containing ligand SDF files",
    )

    return parser.parse_args()


# ============================================================
# Helper
# ============================================================

def run_step(command, error_message):

    result = subprocess.run(command)

    if result.returncode != 0:
        sys.exit(error_message)


# ============================================================
# Main
# ============================================================

def main():

    args = parse_args()

    project = args.project.expanduser().resolve()
    drug_folder = args.drug_folder.expanduser().resolve()

    protein_dir = project / "protein"
    diffdock_output = project / "diffdock_results"


    # ========================================================
    # Check input folders
    # ========================================================

    if not project.is_dir():
        sys.exit(
            f"ERROR: Project folder not found: {project}"
        )

    protein_list = project / "protein_list.txt"

    if not protein_list.is_file():
        sys.exit(
            f"ERROR: protein_list.txt not found: {protein_list}"
        )

    if not drug_folder.is_dir():
        sys.exit(
            f"ERROR: Drug folder not found: {drug_folder}"
        )

    if not any(drug_folder.glob("*.sdf")):
        sys.exit(
            f"ERROR: No SDF files found in: {drug_folder}"
        )


    # ========================================================
    # Check tools
    # ========================================================

    for tool in [
        RECEPTOR_DOWNLOADER,
        DIFFDOCK_RUNNER,
        EXTRACT_POSE,
        UNIDOCK_RUNNER,
    ]:

        if not tool.is_file():
            sys.exit(
                f"ERROR: Tool not found: {tool}"
            )


    # ========================================================
    # Step 1 - Receptor Download
    # ========================================================

    print()
    print("=" * 60)
    print("Step 1: Receptor download")
    print("=" * 60)

    run_step(
        [
            sys.executable,
            str(RECEPTOR_DOWNLOADER),
            str(project),
        ],
        "ERROR: Receptor download failed",
    )

    print("Step 1 completed")


    # ========================================================
    # Find proteins
    # ========================================================

    gene_dirs = sorted(
        path
        for path in protein_dir.iterdir()
        if path.is_dir()
    )

    if not gene_dirs:
        sys.exit(
            f"ERROR: No protein folders found in: {protein_dir}"
        )


    # ========================================================
    # Run Module 3
    # ========================================================

    for gene_dir in gene_dirs:

        gene = gene_dir.name

        print()
        print("=" * 60)
        print(f"[{gene}] Start")
        print("=" * 60)


        # ====================================================
        # Find PDB receptor
        # ====================================================

        pdb_files = list(gene_dir.glob("*.pdb"))

        if len(pdb_files) == 0:
            sys.exit(
                f"ERROR: No PDB found for {gene}"
            )

        if len(pdb_files) > 1:
            sys.exit(
                f"ERROR: Multiple PDB files found for {gene}"
            )

        protein_pdb = pdb_files[0]

        gene_output = (
            diffdock_output
            / gene
        )


        # ====================================================
        # Step 2 - DiffDock
        # ====================================================

        print(
            f"[{gene}] Step 2: DiffDock"
        )

        run_step(
            [
                sys.executable,
                str(DIFFDOCK_RUNNER),

                "--protein",
                str(protein_pdb),

                "--dataset",
                str(drug_folder),

                "--output",
                str(gene_output),
            ],

            f"ERROR: DiffDock failed at {gene}",
        )

        print(
            f"[{gene}] Step 2 completed"
        )


        # ====================================================
        # Step 3 - Extract Top 20%
        # ====================================================

        print(
            f"[{gene}] Step 3: Extract top 20% poses"
        )

        run_step(
            [
                sys.executable,
                str(EXTRACT_POSE),
                str(gene_output),
            ],

            f"ERROR: Pose extraction failed at {gene}",
        )

        print(
            f"[{gene}] Step 3 completed"
        )


        # ====================================================
        # Step 4 - Uni-Dock Local Refinement
        # ====================================================

        print(
            f"[{gene}] Step 4: Uni-Dock local refinement"
        )

        run_step(
            [
                sys.executable,
                str(UNIDOCK_RUNNER),

                "--protein",
                str(protein_pdb),

                "--diffdock-output",
                str(gene_output),
            ],

            f"ERROR: Uni-Dock failed at {gene}",
        )

        print(
            f"[{gene}] Step 4 completed"
        )


        # ====================================================
        # Protein complete
        # ====================================================

        print(
            f"[{gene}] Completed"
        )


    # ========================================================
    # Module complete
    # ========================================================

    print()
    print("=" * 60)
    print("Module 3 completed")
    print("=" * 60)


if __name__ == "__main__":
    main()