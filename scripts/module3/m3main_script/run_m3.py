#!/usr/bin/env python3

import argparse
import subprocess
import sys
import time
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

def format_duration(seconds):

    m, s = divmod(seconds, 60)
    h, m = divmod(m, 60)

    if h:
        return f"{int(h)}h {int(m)}m {s:.1f}s"

    if m:
        return f"{int(m)}m {s:.1f}s"

    return f"{s:.1f}s"


class GeneStepError(Exception):
    """Raised when a per-gene step fails; caught by the gene loop so one bad
    protein is skipped instead of aborting every other protein in the run."""


def run_step(command, error_message):

    start = time.perf_counter()

    result = subprocess.run(command)

    elapsed = time.perf_counter() - start

    if result.returncode != 0:
        raise GeneStepError(error_message)

    return elapsed


# ============================================================
# Main
# ============================================================

def main():

    args = parse_args()

    project = args.project.expanduser().resolve()
    drug_folder = args.drug_folder.expanduser().resolve()

    protein_dir = project / "protein"
    diffdock_output = project / "diffdock_results"
    unidock_output = project / "unidock_results"

    pipeline_start = time.perf_counter()
    timings = {}
    gene_timings = {}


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

    try:
        timings["receptor_download"] = run_step(
            [
                sys.executable,
                str(RECEPTOR_DOWNLOADER),
                str(project),
            ],
            "ERROR: Receptor download failed",
        )
    except GeneStepError as e:
        sys.exit(str(e))

    print(f"Step 1 completed in {format_duration(timings['receptor_download'])}")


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

    failed_genes = []

    for gene_dir in gene_dirs:

        gene = gene_dir.name
        gene_start = time.perf_counter()

        print()
        print("=" * 60)
        print(f"[{gene}] Start")
        print("=" * 60)

        try:

            # ================================================
            # Find PDB receptor
            # ================================================

            pdb_files = list(gene_dir.glob("*.pdb"))

            if len(pdb_files) == 0:
                raise GeneStepError(f"No PDB found for {gene}")

            if len(pdb_files) > 1:
                raise GeneStepError(f"Multiple PDB files found for {gene}")

            protein_pdb = pdb_files[0]

            gene_output = (
                diffdock_output
                / gene
            )

            gene_unidock_output = (
                unidock_output
                / gene
            )


            # ================================================
            # Step 2 - DiffDock
            # ================================================

            print(
                f"[{gene}] Step 2: DiffDock"
            )

            diffdock_elapsed = run_step(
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

                f"DiffDock failed at {gene}",
            )

            print(
                f"[{gene}] Step 2 completed in {format_duration(diffdock_elapsed)}"
            )


            # ================================================
            # Step 3 - Extract Top 20%
            # ================================================

            print(
                f"[{gene}] Step 3: Extract top 20% poses"
            )

            extract_pose_elapsed = run_step(
                [
                    sys.executable,
                    str(EXTRACT_POSE),
                    str(gene_output),
                ],

                f"Pose extraction failed at {gene}",
            )

            print(
                f"[{gene}] Step 3 completed in {format_duration(extract_pose_elapsed)}"
            )


            # ================================================
            # Step 4 - Uni-Dock Local Refinement
            # ================================================

            print(
                f"[{gene}] Step 4: Uni-Dock local refinement"
            )

            unidock_elapsed = run_step(
                [
                    sys.executable,
                    str(UNIDOCK_RUNNER),

                    "--protein",
                    str(protein_pdb),

                    "--diffdock-output",
                    str(gene_output),

                    "--output",
                    str(gene_unidock_output),
                ],

                f"Uni-Dock failed at {gene}",
            )

            print(
                f"[{gene}] Step 4 completed in {format_duration(unidock_elapsed)}"
            )


            # ================================================
            # Protein complete
            # ================================================

            gene_elapsed = time.perf_counter() - gene_start

            gene_timings[gene] = {
                "diffdock": diffdock_elapsed,
                "extract_pose": extract_pose_elapsed,
                "unidock": unidock_elapsed,
                "total": gene_elapsed,
            }

            print(
                f"[{gene}] Completed in {format_duration(gene_elapsed)}"
            )

        except GeneStepError as e:

            print(f"[{gene}] SKIPPED: {e}")

            failed_genes.append({
                "gene": gene,
                "reason": str(e),
            })

            continue


    # ========================================================
    # Module complete
    # ========================================================

    timings["total"] = time.perf_counter() - pipeline_start

    print()
    print("=" * 60)
    print("Module 3 timing summary")
    print("=" * 60)
    print(f"Receptor download : {format_duration(timings['receptor_download'])}")

    for gene, steps in gene_timings.items():
        print(f"[{gene}]")
        print(f"  DiffDock      : {format_duration(steps['diffdock'])}")
        print(f"  Extract pose  : {format_duration(steps['extract_pose'])}")
        print(f"  Uni-Dock      : {format_duration(steps['unidock'])}")
        print(f"  Gene total    : {format_duration(steps['total'])}")

    print(f"Total             : {format_duration(timings['total'])}")

    if failed_genes:
        print()
        print("=" * 60)
        print(f"Skipped proteins ({len(failed_genes)})")
        print("=" * 60)
        for entry in failed_genes:
            print(f"[{entry['gene']}] {entry['reason']}")

    report_path = project / "module3_timing.txt"

    with open(report_path, "w") as f:
        f.write(f"Receptor download: {timings['receptor_download']:.2f}s "
                 f"({format_duration(timings['receptor_download'])})\n")

        for gene, steps in gene_timings.items():
            f.write(f"[{gene}] DiffDock: {steps['diffdock']:.2f}s "
                     f"({format_duration(steps['diffdock'])})\n")
            f.write(f"[{gene}] Extract pose: {steps['extract_pose']:.2f}s "
                     f"({format_duration(steps['extract_pose'])})\n")
            f.write(f"[{gene}] Uni-Dock: {steps['unidock']:.2f}s "
                     f"({format_duration(steps['unidock'])})\n")
            f.write(f"[{gene}] Total: {steps['total']:.2f}s "
                     f"({format_duration(steps['total'])})\n")

        f.write(f"Total: {timings['total']:.2f}s ({format_duration(timings['total'])})\n")

        if failed_genes:
            f.write(f"\nSkipped proteins ({len(failed_genes)}):\n")
            for entry in failed_genes:
                f.write(f"[{entry['gene']}] {entry['reason']}\n")

    print()
    print("=" * 60)
    if failed_genes:
        print(f"Module 3 completed ({len(failed_genes)} protein(s) skipped)")
    else:
        print("Module 3 completed")
    print("=" * 60)
    print(f"Timing report saved to {report_path}")

    if not gene_timings:
        sys.exit("ERROR: every protein failed; nothing completed successfully.")


if __name__ == "__main__":
    main()
