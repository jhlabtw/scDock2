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
  4. `KeyTFidentification.py`  — identify key TFs, by `key_tf_method`:
     - `regulon_activity` (default): score each TF's regulon in RegVelo's
       refined GRN (step 3's trained model) per cell with decoupler's ULM ->
       `key_TF_table_activity_global.csv` + `TF_list_global.txt`. Needs a GPU.
     - `perturbation`: knock out each TF in step 3's model and score the shift
       in CellRank fate probabilities toward the terminal states CellRank picks
       -> `key_TF_table_perturbation.csv` + `TF_list_perturbation.txt`. Needs a
       GPU; one to three minutes per TF.
     - `out_degree`: rank the prior GRN's TFs by out_degree / degree /
       average expression -> `key_TF_table.csv`.
     This is module2's own candidate list; module3's actual gene list instead
     comes from module1's LIANA output, `docking_protein_list.txt` -- see
     run_module3.py and run_pipeline.py.

Output of each step is wired into the next step's input automatically, and
the wall-clock time and peak memory of every step (plus the total) and the
hardware are reported at the end, in `pipeline_timing.txt`.
`run_full_pipeline()` is the importable entry point (also used by
`run_pipeline.py` to chain this in with the other modules); `main()` just
adds the CLI on top.

The four scripts above keep their own plain-flag CLIs untouched — `--config`
here only replaces *this* script's own flags (`tf_list_path`/`feathers_path`/
`motif_path`/`species`/`seed`/`processing`/`include_ambiguous`/`class_key`/
`key_tf_method`/`min_frac_active`/`min_frac_expressed`/`n_states`/`min_effect`/
`top_n_tfs`), same as
run_module0.py/run_module1.py/run_module3.py, so run_pipeline.py can pass
one `--module2_config` instead of forwarding each flag individually.

--adata is optional: omit it (e.g. running module2 standalone, or as the
first module in run_pipeline.py's --module selection, with no module1
output to hand it) and `adata` is read from --config instead.

--adata-hvg is also optional: module1 now produces two files (see
run_module1.py) -- --adata (raw counts, full gene set) goes to
GRNinference.py (and KeyTFidentification.py with key_tf_method: out_degree), while --adata-hvg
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
sys.path.insert(0, os.path.dirname(SCRIPT_DIR))  # scripts/, for resource_monitor.py
from resource_monitor import ResourceMonitor  # noqa: E402
GRN_INFERENCE_SCRIPT = os.path.join(SCRIPT_DIR, "GRNinference.py")
PROCESS_DATA_SCRIPT = os.path.join(SCRIPT_DIR, "processDataAddGRN.py")
REGVELO_ANALYSIS_SCRIPT = os.path.join(SCRIPT_DIR, "RegVelo_analysis.py")
KEY_TF_SCRIPT = os.path.join(SCRIPT_DIR, "KeyTFidentification.py")
KEY_TF_METHODS = ("regulon_activity", "perturbation", "out_degree")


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
        "`species`/`processing`/`class_key`/`key_tf_method`/..., see configs/module2_config.yaml). "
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


def run_step(name, cmd, monitor=None, peaks=None, key=None):
    print(f"\n{'=' * 80}\n[{name}] Starting\n  Command: {' '.join(cmd)}\n{'=' * 80}")
    start = monitor.mark() if monitor else time.perf_counter()
    result = subprocess.run(cmd)
    end = monitor.mark() if monitor else time.perf_counter()
    elapsed = end - start
    peak = ""
    if monitor and peaks is not None:
        peaks[key or name] = monitor.format_peak(start, end)
        peak = f" ({peaks[key or name]})"

    if result.returncode != 0:
        print(f"\n[{name}] FAILED after {format_duration(elapsed)}{peak} (exit code {result.returncode})")
        # Raise rather than `sys.exit()`: this function is also called from
        # `run_pipeline.py` as a library call, where killing the whole
        # interpreter out from under the caller would be a surprise —
        # `main()` below is the one place that turns this into a process exit.
        raise RuntimeError(f"[{name}] failed with exit code {result.returncode}")

    print(f"\n[{name}] Done in {format_duration(elapsed)}{peak}")
    return elapsed


def identify_candidate_targets(key_tf_table_path):
    """Load KeyTFidentification.py's output table as module3's candidate list.

    One dict per TF, same columns as the table (`key_TF_table_activity_global.csv`
    for regulon_activity, `key_TF_table_perturbation.csv` for perturbation,
    `key_TF_table.csv` for out_degree). Not used by this
    module's own CLI, but handy for notebooks/tests that want the candidate list
    without shelling out.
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
    key_tf_method="regulon_activity",
    min_frac_active=None,
    min_frac_expressed=None,
    n_states=None,
    min_effect=None,
    top_n_tfs=None,
    seed=0,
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

    key_tf_method: "regulon_activity" (default; min_frac_active /
    min_frac_expressed apply), "perturbation" (n_states / min_effect apply, and
    CellRank names the terminal states after class_key) or "out_degree"
    (top_n_tfs applies). None = KeyTFidentification.py's own defaults.

    seed: GRNinference.py's random seed. None = random, printed in the log.

    Returns
    -------
    dict with `grn_parquet`, `processed_adata`, `output_adata`, `key_tf_table`,
    `key_tf_list` (output file paths; `key_tf_list` is None for out_degree) and
    `timings`/`total_elapsed` (wall-clock seconds per step), `peaks` (peak
    memory per step) and `hardware`.
    """
    if key_tf_method not in KEY_TF_METHODS:
        raise ValueError(f"key_tf_method must be one of {KEY_TF_METHODS}, got {key_tf_method!r}")
    os.makedirs(output_dir, exist_ok=True)
    adata_hvg = adata_hvg or adata

    grn_dir = os.path.join(output_dir, "01_grn_inference")
    velo_dir = os.path.join(output_dir, "02_process_add_grn")
    regvelo_dir = os.path.join(output_dir, "03_regvelo_analysis")
    key_tf_dir = os.path.join(output_dir, "04_key_tf_identification")

    timings = {}
    peaks = {}
    monitor = ResourceMonitor().start()
    print(f"Hardware: {monitor.hardware_summary()}")
    pipeline_start = time.perf_counter()
    try:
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
                "--seed", "none" if seed is None else str(seed),
            ],
            monitor, peaks, "GRNinference",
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
            monitor, peaks, "processDataAddGRN",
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
            monitor, peaks, "RegVelo_analysis",
        )
        output_adata = os.path.join(regvelo_dir, "adata_regvelo_output.h5ad")
        # RegVelo_analysis.py's own MODEL_NAME
        regvelo_model = os.path.join(regvelo_dir, "regvelo_model")

        # Step 4: key TF identification
        key_tf_cmd = [python, KEY_TF_SCRIPT, "--method", key_tf_method, "--output_dir", key_tf_dir]
        if key_tf_method == "regulon_activity":
            # RegVelo's refined GRN, scored per cell on step 3's own adata/model
            key_tf_cmd += ["--input", output_adata, "--model", regvelo_model]
            if min_frac_active is not None:
                key_tf_cmd += ["--min_frac_active", str(min_frac_active)]
            if min_frac_expressed is not None:
                key_tf_cmd += ["--min_frac_expressed", str(min_frac_expressed)]
            key_tf_table = os.path.join(key_tf_dir, "key_TF_table_activity_global.csv")
            key_tf_list = os.path.join(key_tf_dir, "TF_list_global.txt")
        elif key_tf_method == "perturbation":
            # knock-outs on step 3's own adata/model; terminal states named after class_key
            key_tf_cmd += ["--input", output_adata, "--model", regvelo_model, "--label", class_key]
            if n_states is not None:
                key_tf_cmd += ["--n_states", str(n_states)]
            if min_effect is not None:
                key_tf_cmd += ["--min_effect", str(min_effect)]
            key_tf_table = os.path.join(key_tf_dir, "key_TF_table_perturbation.csv")
            key_tf_list = os.path.join(key_tf_dir, "TF_list_perturbation.txt")
        else:
            # the prior GRN from step 1; raw `adata` because average expression is
            # computed from raw counts
            key_tf_cmd += ["--GRN", grn_parquet, "--adata", adata]
            if top_n_tfs is not None:
                key_tf_cmd += ["--top_n", str(top_n_tfs)]
            key_tf_table = os.path.join(key_tf_dir, "key_TF_table.csv")
            key_tf_list = None
        timings["KeyTFidentification"] = run_step(
            f"4/4 KeyTFidentification ({key_tf_method})", key_tf_cmd,
            monitor, peaks, "KeyTFidentification",
        )
        total_elapsed = time.perf_counter() - pipeline_start
        peaks["Total"] = monitor.format_peak(pipeline_start, monitor.mark())
    finally:
        monitor.stop()

    return {
        "grn_parquet": grn_parquet,
        "processed_adata": processed_adata,
        "output_adata": output_adata,
        "key_tf_table": key_tf_table,
        "key_tf_list": key_tf_list,
        "timings": timings,
        "total_elapsed": total_elapsed,
        "peaks": peaks,
        "hardware": monitor.hardware_summary(),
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

    key_tf_method = config.get("key_tf_method", "regulon_activity")
    if key_tf_method not in KEY_TF_METHODS:
        print(f"\nconfig error: `key_tf_method` must be one of {KEY_TF_METHODS}, got {key_tf_method!r}")
        sys.exit(1)

    seed = config.get("seed", 0)
    if seed is not None and (isinstance(seed, bool) or not isinstance(seed, int) or seed < 0):
        print(f"\nconfig error: `seed` must be a non-negative integer or null, got {seed!r}")
        sys.exit(1)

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
            key_tf_method=key_tf_method,
            min_frac_active=config.get("min_frac_active"),
            min_frac_expressed=config.get("min_frac_expressed"),
            n_states=config.get("n_states"),
            min_effect=config.get("min_effect"),
            top_n_tfs=config.get("top_n_tfs"),
            seed=seed,
            python=args.python,
        )
    except RuntimeError as e:
        print(f"\n{e}")
        sys.exit(1)

    timings = result["timings"]
    total_elapsed = result["total_elapsed"]
    peaks = result["peaks"]

    print(f"\n{'=' * 80}\nPipeline timing summary\n{'=' * 80}")
    for step_name, elapsed in timings.items():
        print(f"  {step_name:<20s}: {format_duration(elapsed)}")
    print(f"  {'Total':<20s}: {format_duration(total_elapsed)}")

    report_path = os.path.join(args.output_dir, "pipeline_timing.txt")
    with open(report_path, "w") as f:
        f.write(f"Hardware: {result['hardware']}\n")
        for step_name, elapsed in timings.items():
            f.write(f"{step_name}: {elapsed:.2f}s ({format_duration(elapsed)}) | {peaks[step_name]}\n")
        f.write(f"Total: {total_elapsed:.2f}s ({format_duration(total_elapsed)}) | {peaks['Total']}\n")
    print(f"\nTiming report saved to {report_path}")

    print(f"\nmodule2 done. Candidate TF table: {result['key_tf_table']}")
    if result["key_tf_list"]:
        print(f"Key TF list: {result['key_tf_list']}")


if __name__ == "__main__":
    main()
