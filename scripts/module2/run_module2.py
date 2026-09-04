#!/usr/bin/env python
"""module2: GRN inference (flashSCENIC) + RNA velocity (RegVelo).

Chains four scripts, each run as its own **subprocess** — flashscenic /
regvelo / scvi pull in heavy, partially conflicting stacks, so they are
deliberately never imported into this process:

  1. `GRNinference.py`         — flashSCENIC GRN inference -> a prior GRN
     (regulon adjacency) parquet file.
  2. `processDataAddGRN.py`    — QC/normalize/cluster + attach the prior GRN
     to `adata.uns["skeleton"]`, flagging TF/velocity genes.
  3. `RegVelo_analysis.py`     — train a REGVELOVI model (GPU) and produce
     GRN-informed RNA velocity + latent time.
  4. `KeyTFidentification.py`  — rank the prior GRN's TFs by out_degree /
     degree / average expression -> `key_TF_table.csv`, module2's own
     candidate target-gene ranking (module3's actual gene list instead comes
     from module1's LIANA output, `docking_protein_list.txt` -- see
     run_module3.py and run_pipeline.py).

Output of each step is wired into the next step's input automatically, and
the wall-clock time of every step (plus the total) is reported at the end.
`run_full_pipeline()` is the importable entry point (also used by
`run_pipeline.py` to chain this in with the other modules); `main()` just
adds the CLI on top.

The four scripts above keep their own plain-flag CLIs untouched — `--config`
here only replaces *this* script's own flags (`tf_list_path`/`feathers_path`/
`motif_path`/`species`/`processing`/`include_ambiguous`/`class_key`/`top_n_tfs`), same as
run_module0.py/run_module1.py/run_module3.py, so run_pipeline.py can pass
one `--module2_config` instead of forwarding seven individual flags.

--adata is optional: omit it (e.g. running module2 standalone, or as the
first module in run_pipeline.py's --module selection, with no module1
output to hand it) and `adata` is read from --config instead.

--adata-hvg is also optional: module1 now produces two files (see
run_module1.py) -- --adata (raw counts, full gene set) goes to
GRNinference.py/KeyTFidentification.py as before, while --adata-hvg
(log1p-normalized, HVG-subset, scaled, with PCA/neighbors/UMAP already
computed) goes to processDataAddGRN.py instead, so it can reuse module1's
log1p/HVG/PCA rather than recomputing them. Omit --adata-hvg and
processDataAddGRN.py gets --adata too, falling back to its old behavior of
redoing QC/normalize/HVG/PCA from scratch.

Example (standalone):
    python run_module2.py \\
        --adata module1_processed.h5ad \\
        --adata-hvg module1_processed_hvg.h5ad \\
        --config configs/module2_config.yaml \\
        --output_dir results/module2
"""

import argparse
import os
import subprocess
import sys
import time

import yaml

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
GRN_INFERENCE_SCRIPT = os.path.join(SCRIPT_DIR, "GRNinference.py")
PROCESS_DATA_SCRIPT = os.path.join(SCRIPT_DIR, "processDataAddGRN.py")
REGVELO_ANALYSIS_SCRIPT = os.path.join(SCRIPT_DIR, "RegVelo_analysis.py")
KEY_TF_SCRIPT = os.path.join(SCRIPT_DIR, "KeyTFidentification.py")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Run GRNinference -> processDataAddGRN -> RegVelo_analysis "
        "-> KeyTFidentification as one pipeline."
    )
    parser.add_argument(
        "--adata",
        help="Path to input .h5ad file (module1's raw-count output). Optional: omit it to "
        "read `adata` from --config instead -- e.g. when module2 is run standalone or as "
        "the first module in run_pipeline.py's --module selection.",
    )
    parser.add_argument(
        "--adata-hvg",
        help="Path to module1's log1p-normalized, HVG-subset, PCA/neighbors/UMAP-computed "
        ".h5ad (module1's --output-hvg). Used for processDataAddGRN.py instead of --adata, "
        "so it can reuse module1's log1p/HVG/PCA. Optional: omit to read `adata_hvg` from "
        "--config, or fall back to --adata itself (processDataAddGRN.py then redoes "
        "QC/normalize/HVG/PCA from scratch, as before).",
    )
    parser.add_argument(
        "--config", required=True,
        help="Path to module2's config YAML (`tf_list_path`/`feathers_path`/`motif_path`/"
        "`species`/`processing`/`class_key`/`top_n_tfs`, see configs/module2_config.yaml). "
        "Also where `adata` goes when --adata is omitted.",
    )
    parser.add_argument("--output_dir", required=True,
                         help="Base output directory; each step writes into its own subfolder here")
    parser.add_argument("--python", default=sys.executable, help="Python executable to use for each step")
    return parser.parse_args()


def format_duration(seconds):
    m, s = divmod(seconds, 60)
    h, m = divmod(m, 60)
    if h:
        return f"{int(h)}h {int(m)}m {s:.1f}s"
    if m:
        return f"{int(m)}m {s:.1f}s"
    return f"{s:.1f}s"


def run_step(name, cmd):
    print(f"\n{'=' * 80}\n[{name}] Starting\n  Command: {' '.join(cmd)}\n{'=' * 80}")
    start = time.perf_counter()
    result = subprocess.run(cmd)
    elapsed = time.perf_counter() - start

    if result.returncode != 0:
        print(f"\n[{name}] FAILED after {format_duration(elapsed)} (exit code {result.returncode})")
        # Raise rather than `sys.exit()`: this function is also called from
        # `run_pipeline.py` as a library call, where killing the whole
        # interpreter out from under the caller would be a surprise —
        # `main()` below is the one place that turns this into a process exit.
        raise RuntimeError(f"[{name}] failed with exit code {result.returncode}")

    print(f"\n[{name}] Done in {format_duration(elapsed)}")
    return elapsed


def identify_candidate_targets(key_tf_table_path):
    """Load KeyTFidentification.py's output table as module3's candidate list.

    One dict per TF, same columns as `key_TF_table.csv` (`gene_name`,
    `out_degree`, `degrees`, `average_expression`). Not used by this
    module's own CLI (module3 reads the CSV itself), but handy for
    notebooks/tests that want the candidate list without shelling out.
    """
    import pandas as pd

    return pd.read_csv(key_tf_table_path).to_dict(orient="records")


def run_full_pipeline(
    adata,
    tf_list_path,
    feathers_path,
    motif_path,
    species,
    output_dir,
    adata_hvg=None,
    processing=True,
    include_ambiguous=True,
    class_key="leiden",
    top_n_tfs=None,
    python=sys.executable,
):
    """Run GRNinference -> processDataAddGRN -> RegVelo_analysis
    -> KeyTFidentification end to end.

    Importable entry point shared by this script's `main()` (CLI) and
    `run_pipeline.py` (whole-workflow orchestration).

    adata_hvg: module1's log1p/HVG/PCA-carrying output (its --output-hvg). Only
    processDataAddGRN.py reads it; GRNinference.py/KeyTFidentification.py always
    read `adata` (raw counts). Defaults to `adata` itself when omitted, which
    makes processDataAddGRN.py redo QC/normalize/HVG/PCA from scratch instead
    of reusing module1's.

    Returns
    -------
    dict with `grn_parquet`, `processed_adata`, `output_adata`, `key_tf_table`
    (output file paths) and `timings`/`total_elapsed` (wall-clock seconds per
    step).
    """
    os.makedirs(output_dir, exist_ok=True)
    adata_hvg = adata_hvg or adata

    grn_dir = os.path.join(output_dir, "01_grn_inference")
    velo_dir = os.path.join(output_dir, "02_process_add_grn")
    regvelo_dir = os.path.join(output_dir, "03_regvelo_analysis")
    key_tf_dir = os.path.join(output_dir, "04_key_tf_identification")

    timings = {}
    pipeline_start = time.perf_counter()

    # Step 1: GRN inference
    timings["GRNinference"] = run_step(
        "1/4 GRNinference",
        [
            python, GRN_INFERENCE_SCRIPT,
            "--adata", adata,
            "--tf_list_path", tf_list_path,
            "--feathers_path", *feathers_path,
            "--motif_path", motif_path,
            "--species", species,
            "--output_dir", grn_dir,
        ],
    )
    grn_parquet = os.path.join(grn_dir, "regulon_mat_processed_all_regulons.parquet")

    # Step 2: process data and attach prior GRN
    processing_flag = "--processing" if processing else "--no-processing"
    include_ambiguous_flag = "--include-ambiguous" if include_ambiguous else "--no-include-ambiguous"
    timings["processDataAddGRN"] = run_step(
        "2/4 processDataAddGRN",
        [
            python, PROCESS_DATA_SCRIPT,
            "--adata", adata_hvg,
            "--grn", grn_parquet,
            "--output_dir", velo_dir,
            "--species", species,
            processing_flag,
            include_ambiguous_flag,
        ],
    )
    processed_adata = os.path.join(velo_dir, "adata_processed_velo.h5ad")

    # Step 3: RegVelo analysis
    timings["RegVelo_analysis"] = run_step(
        "3/4 RegVelo_analysis",
        [
            python, REGVELO_ANALYSIS_SCRIPT,
            "--input", processed_adata,
            "--output_dir", regvelo_dir,
            "--class_key", class_key,
        ],
    )
    output_adata = os.path.join(regvelo_dir, "adata_regvelo_output.h5ad")

    # Step 4: key TF identification (ranks TFs from the same prior GRN used
    # in step 2; uses the original raw `adata`, not RegVelo's processed one,
    # since KeyTFidentification.py computes average expression itself from
    # raw counts).
    key_tf_cmd = [
        python, KEY_TF_SCRIPT,
        "--GRN", grn_parquet,
        "--adata", adata,
        "--output_dir", key_tf_dir,
    ]
    if top_n_tfs is not None:
        key_tf_cmd += ["--top_n", str(top_n_tfs)]
    timings["KeyTFidentification"] = run_step("4/4 KeyTFidentification", key_tf_cmd)
    key_tf_table = os.path.join(key_tf_dir, "key_TF_table.csv")

    total_elapsed = time.perf_counter() - pipeline_start

    return {
        "grn_parquet": grn_parquet,
        "processed_adata": processed_adata,
        "output_adata": output_adata,
        "key_tf_table": key_tf_table,
        "timings": timings,
        "total_elapsed": total_elapsed,
    }


def main():
    args = parse_args()

    with open(args.config) as f:
        config = yaml.safe_load(f) or {}

    species = config.get("species")
    if species not in ("human", "mouse"):
        print(f"\nconfig error: `species` must be 'human' or 'mouse', got {species!r}")
        sys.exit(1)

    adata = args.adata or config.get("adata")
    if not adata:
        print(
            "\nNo input .h5ad: pass --adata, or set `adata` in --config (e.g. when module2 "
            "is the first module run in run_pipeline.py's --module selection)."
        )
        sys.exit(1)
    adata_hvg = args.adata_hvg or config.get("adata_hvg")

    try:
        result = run_full_pipeline(
            adata=adata,
            tf_list_path=config["tf_list_path"],
            feathers_path=config["feathers_path"],
            motif_path=config["motif_path"],
            species=species,
            output_dir=args.output_dir,
            adata_hvg=adata_hvg,
            processing=config.get("processing", True),
            include_ambiguous=config.get("include_ambiguous", True),
            class_key=config.get("class_key", "leiden"),
            top_n_tfs=config.get("top_n_tfs"),
            python=args.python,
        )
    except RuntimeError as e:
        print(f"\n{e}")
        sys.exit(1)

    timings = result["timings"]
    total_elapsed = result["total_elapsed"]

    print(f"\n{'=' * 80}\nPipeline timing summary\n{'=' * 80}")
    for step_name, elapsed in timings.items():
        print(f"  {step_name:<20s}: {format_duration(elapsed)}")
    print(f"  {'Total':<20s}: {format_duration(total_elapsed)}")

    report_path = os.path.join(args.output_dir, "pipeline_timing.txt")
    with open(report_path, "w") as f:
        for step_name, elapsed in timings.items():
            f.write(f"{step_name}: {elapsed:.2f}s ({format_duration(elapsed)})\n")
        f.write(f"Total: {total_elapsed:.2f}s ({format_duration(total_elapsed)})\n")
    print(f"\nTiming report saved to {report_path}")

    print(f"\nmodule2 done. Candidate TF table: {result['key_tf_table']}")


if __name__ == "__main__":
    main()
