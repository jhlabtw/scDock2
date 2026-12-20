#!/usr/bin/env python3

import argparse
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


# ============================================================
# Tools
# ============================================================

SCRIPT_DIR = Path(__file__).resolve().parent

sys.path.insert(0, str(SCRIPT_DIR.parents[1]))  # scripts/, for resource_monitor.py
from resource_monitor import ResourceMonitor  # noqa: E402

RECEPTOR_DOWNLOADER = SCRIPT_DIR / "receptor_download.py"
DIFFDOCK_RUNNER = SCRIPT_DIR / "diffdock_nim_runner.py"
EXTRACT_POSE = SCRIPT_DIR / "extract_pose.py"
UNIDOCK_RUNNER = SCRIPT_DIR / "unidock_runner.py"
SUMMARIZE_RESULTS = SCRIPT_DIR / "summarize_results.py"

# Shared Slurm nodes have no per-job network namespace, so NIM's default
# port 8000 can silently collide with another user's service on the same
# node; --base-url lets a job point at its own NIM instead.
DIFFDOCK_NIM_BASE_URL = os.environ.get("SCDOCK_DIFFDOCK_NIM_BASE_URL", "http://localhost:8000")

# Off by default: with a single GPU, NIM and Uni-Dock would contend for the
# same card (OOM risk), and overlapped genes make per-gene timings no longer
# add up to wall-clock. Only enable when NIM runs on a separate GPU.
PREFETCH_DIFFDOCK = os.environ.get("SCDOCK_M3_PREFETCH", "0") == "1"

MONITOR = None
STEP_WINDOWS = {}  # step label -> (start, end), for peak memory


def peak_text(label):
    if MONITOR is None or label not in STEP_WINDOWS:
        return ""
    return f" | {MONITOR.format_peak(*STEP_WINDOWS[label])}"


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


def run_step(command, error_message, label=None):

    start = MONITOR.mark() if MONITOR else time.perf_counter()

    result = subprocess.run(command)

    end = MONITOR.mark() if MONITOR else time.perf_counter()
    elapsed = end - start

    if label is not None:
        STEP_WINDOWS[label] = (start, end)

    if result.returncode != 0:
        raise GeneStepError(error_message)

    return elapsed


# ============================================================
# Main
# ============================================================

def main():

    global MONITOR

    args = parse_args()

    MONITOR = ResourceMonitor().start()
    print(f"Hardware: {MONITOR.hardware_summary()}")

    try:
        run_module3(args)
    finally:
        MONITOR.stop()


def run_module3(args):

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
            "receptor_download",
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
    # Run Module 3 -- with SCDOCK_M3_PREFETCH=1, the NEXT gene's
    # DiffDock (NIM's GPU) is prefetched while the CURRENT gene's
    # pose extraction (CPU) and Uni-Dock (this job's own GPU) run.
    # ========================================================

    print(f"DiffDock prefetch: {'ON' if PREFETCH_DIFFDOCK else 'OFF'}")

    failed_genes = []

    # Resolve PDBs up front so a bad gene (no/multiple PDB) never occupies
    # a prefetch slot and is reported before any real work starts on it.
    genes = []

    for gene_dir in gene_dirs:

        gene = gene_dir.name
        pdb_files = list(gene_dir.glob("*.pdb"))

        if len(pdb_files) == 0:
            print(f"[{gene}] SKIPPED: No PDB found for {gene}")
            failed_genes.append({"gene": gene, "reason": f"No PDB found for {gene}"})
            continue

        if len(pdb_files) > 1:
            print(f"[{gene}] SKIPPED: Multiple PDB files found for {gene}")
            failed_genes.append({"gene": gene, "reason": f"Multiple PDB files found for {gene}"})
            continue

        genes.append({
            "gene": gene,
            "protein_pdb": pdb_files[0],
            "gene_output": diffdock_output / gene,
            "gene_unidock_output": unidock_output / gene,
        })

    def submit_diffdock(executor, entry):

        return executor.submit(
            run_step,
            [
                sys.executable,
                str(DIFFDOCK_RUNNER),

                "--protein",
                str(entry["protein_pdb"]),

                "--dataset",
                str(drug_folder),

                "--output",
                str(entry["gene_output"]),

                "--base-url",
                DIFFDOCK_NIM_BASE_URL,
            ],

            f"DiffDock failed at {entry['gene']}",
            (entry["gene"], "diffdock"),
        )

    with ThreadPoolExecutor(max_workers=2) as executor:

        diffdock_futures = {}

        for i, entry in enumerate(genes):

            gene = entry["gene"]
            gene_start = time.perf_counter()

            print()
            print("=" * 60)
            print(f"[{gene}] Start")
            print("=" * 60)

            try:

                # ============================================
                # Step 2 - DiffDock (may already be in flight)
                # ============================================

                print(f"[{gene}] Step 2: DiffDock")

                if gene not in diffdock_futures:
                    diffdock_futures[gene] = submit_diffdock(executor, entry)

                diffdock_elapsed = diffdock_futures.pop(gene).result()

                print(f"[{gene}] Step 2 completed in {format_duration(diffdock_elapsed)}")

                if PREFETCH_DIFFDOCK and i + 1 < len(genes):
                    next_entry = genes[i + 1]
                    diffdock_futures[next_entry["gene"]] = submit_diffdock(executor, next_entry)


                # ============================================
                # Step 3 - Extract Top 20%
                # ============================================

                print(f"[{gene}] Step 3: Extract top 20% poses")

                extract_pose_elapsed = run_step(
                    [
                        sys.executable,
                        str(EXTRACT_POSE),
                        str(entry["gene_output"]),
                    ],

                    f"Pose extraction failed at {gene}",
                    (gene, "extract_pose"),
                )

                print(f"[{gene}] Step 3 completed in {format_duration(extract_pose_elapsed)}")


                # ============================================
                # Step 4 - Uni-Dock Local Refinement
                # ============================================

                print(f"[{gene}] Step 4: Uni-Dock local refinement")

                unidock_elapsed = run_step(
                    [
                        sys.executable,
                        str(UNIDOCK_RUNNER),

                        "--protein",
                        str(entry["protein_pdb"]),

                        "--diffdock-output",
                        str(entry["gene_output"]),

                        "--output",
                        str(entry["gene_unidock_output"]),
                    ],

                    f"Uni-Dock failed at {gene}",
                    (gene, "unidock"),
                )

                print(f"[{gene}] Step 4 completed in {format_duration(unidock_elapsed)}")


                # ============================================
                # Step 5 - Ranking table (a problem here only warns)
                # ============================================

                print(f"[{gene}] Step 5: Ranking table")

                try:
                    run_step(
                        [
                            sys.executable,
                            str(SUMMARIZE_RESULTS),

                            "--unidock-output",
                            str(entry["gene_unidock_output"]),

                            "--drug-folder",
                            str(drug_folder),

                            "--output",
                            str(project / "docking_by_protein" / f"{gene}.csv"),
                        ],

                        f"Ranking table failed at {gene}",
                    )
                except GeneStepError as e:
                    print(f"[{gene}] WARNING: {e}")


                # ============================================
                # Protein complete
                # ============================================

                gene_end = time.perf_counter()
                gene_elapsed = gene_end - gene_start
                STEP_WINDOWS[(gene, "total")] = (gene_start, gene_end)

                gene_timings[gene] = {
                    "diffdock": diffdock_elapsed,
                    "extract_pose": extract_pose_elapsed,
                    "unidock": unidock_elapsed,
                    "total": gene_elapsed,
                }

                print(f"[{gene}] Completed in {format_duration(gene_elapsed)}")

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

    pipeline_end = MONITOR.mark() if MONITOR else time.perf_counter()
    timings["total"] = pipeline_end - pipeline_start
    STEP_WINDOWS["total"] = (pipeline_start, pipeline_end)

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
        if MONITOR:
            f.write(f"Hardware: {MONITOR.hardware_summary()}\n")

        f.write(f"Receptor download: {timings['receptor_download']:.2f}s "
                 f"({format_duration(timings['receptor_download'])})"
                 f"{peak_text('receptor_download')}\n")

        for gene, steps in gene_timings.items():
            f.write(f"[{gene}] DiffDock: {steps['diffdock']:.2f}s "
                     f"({format_duration(steps['diffdock'])}){peak_text((gene, 'diffdock'))}\n")
            f.write(f"[{gene}] Extract pose: {steps['extract_pose']:.2f}s "
                     f"({format_duration(steps['extract_pose'])}){peak_text((gene, 'extract_pose'))}\n")
            f.write(f"[{gene}] Uni-Dock: {steps['unidock']:.2f}s "
                     f"({format_duration(steps['unidock'])}){peak_text((gene, 'unidock'))}\n")
            f.write(f"[{gene}] Total: {steps['total']:.2f}s "
                     f"({format_duration(steps['total'])}){peak_text((gene, 'total'))}\n")

        f.write(f"Total: {timings['total']:.2f}s ({format_duration(timings['total'])})"
                f"{peak_text('total')}\n")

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
