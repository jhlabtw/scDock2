#!/usr/bin/env python
"""Run the whole scDock2 workflow: module0 -> module1 -> module2 -> module3.

Chains `run_module0.py` -> `run_module1.py` -> `run_module2.py` ->
`run_module3.py`, each as its own **subprocess** (same reasoning as
`run_module2.py`'s own internal chaining: keeps each module's process free
of the others' — often heavy, sometimes conflicting — dependencies), wiring
each step's output file into the next step's input automatically.

Every module is also runnable standalone (see each script's own --help) —
this is only the "run everything in one command" convenience on top.

--module picks which of the four modules actually run, e.g.:
    --module 0 1 2 3   (same as omitting --module -- the default)
    --module 1,2
    --module 3
Space- and/or comma-separated, in any order -- they always run in
0 -> 1 -> 2 -> 3 order. A selected module whose immediate predecessor
(module N-1) is NOT also selected does not get its input auto-wired from
that predecessor's output (there may be no such output in this run at all)
-- point that module's own input at what you want instead, in its own
--config, exactly as when running it standalone:
    module1: Load_QC_input_files (+ Load_QC_input_type) in --module1_config
    module2: `adata` (+ optionally `adata_hvg`) in --module2_config
    module3: `input` in --module3_config
See each configs/moduleN_config.yaml for the exact key.

Output layout under --output_dir (only the files for the modules actually
run appear):
    module0_raw.h5ad
    module1_processed.h5ad          (raw counts, full gene set -- GRNinference.py/
                                      KeyTFidentification.py's input)
    module1_processed_hvg.h5ad      (log1p/HVG/PCA -- processDataAddGRN.py's input;
                                      see run_module1.py)
    module2/04_key_tf_identification/key_TF_table.csv   (+ module2's other subfolders)
    ranked_candidates.csv
    pipeline_timing.txt

Example (everything):
    python run_pipeline.py \\
        --module0_config configs/module0_config.yaml \\
        --module1_config configs/module1_config.yaml \\
        --module2_config configs/module2_config.yaml \\
        --ligand_library ligands/library.sdf \\
        --module3_config configs/module3_config.yaml \\
        --output_dir outputs/run1

module3's `map_genes_to_structures`/`load_ligand_library`/`dock_one` are still
`NotImplementedError` placeholders (no real docking engine wired up yet), so
running this end-to-end today means either passing a --ligand_library anyway
(the run will fail at module3, by design -- there is nothing to skip past
that isn't also a sign the engine got implemented) or leaving 3 out of
--module, which drops module3 from the chain entirely and stops after
module2's key_TF_table.csv -- --ligand_library/--module3_config are then not
needed and ranked_candidates.csv is not written:
    python run_pipeline.py \\
        --module0_config configs/module0_config.yaml \\
        --module1_config configs/module1_config.yaml \\
        --module2_config configs/module2_config.yaml \\
        --module 0,1,2 \\
        --output_dir outputs/run1

Example (resume from module2 on a previous run's module1 output, config-supplied):
    python run_pipeline.py \\
        --module 2,3 \\
        --module2_config configs/module2_config.yaml \\
        --module3_config configs/module3_config.yaml \\
        --ligand_library ligands/library.sdf \\
        --output_dir outputs/run1
(configs/module2_config.yaml's `adata` must point at outputs/run1/module1_processed.h5ad
(+ `adata_hvg` at outputs/run1/module1_processed_hvg.h5ad, optional) or wherever the
earlier run's output actually landed.)
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
RUN_MODULE0 = os.path.join(SCRIPT_DIR, "module0", "run_module0.py")
RUN_MODULE1 = os.path.join(SCRIPT_DIR, "module1", "run_module1.py")
RUN_MODULE2 = os.path.join(SCRIPT_DIR, "module2", "run_module2.py")
RUN_MODULE3 = os.path.join(SCRIPT_DIR, "module3", "run_module3.py")

# Must match run_module2.py's own `run_full_pipeline()` output layout.
KEY_TF_TABLE_RELPATH = os.path.join("04_key_tf_identification", "key_TF_table.csv")

ALL_MODULES = (0, 1, 2, 3)
MODULE_NAMES = {0: "module0", 1: "module1", 2: "module2", 3: "module3"}


def _parse_module_list(raw: list[str]) -> list[int]:
    """Turn --module's raw tokens (each possibly comma-separated) into a sorted, deduped
    list of module numbers, e.g. ["0,1", "2"] or ["0", "1,", "2"] -> [0, 1, 2]."""
    tokens = [t for item in raw for t in item.split(",") if t.strip()]
    try:
        modules = {int(t.strip()) for t in tokens}
    except ValueError:
        raise argparse.ArgumentTypeError(
            f"--module values must be integers from {list(ALL_MODULES)}, got {raw!r}"
        )
    if not modules or not modules.issubset(ALL_MODULES):
        raise argparse.ArgumentTypeError(
            f"--module values must be from {list(ALL_MODULES)}, got {sorted(modules)}"
        )
    return sorted(modules)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run module0 -> module1 -> module2 -> module3 as one pipeline.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--module", nargs="+", default=None,
        help="Which modules to run, space- and/or comma-separated (e.g. `--module 0 1 2 3` "
        "or `--module 1,2`). Default: all four, chained exactly as before. They always run "
        "in 0->1->2->3 order regardless of the order given here. A selected module not "
        "immediately preceded by module N-1 in this same selection does not get its input "
        "auto-wired -- set it in that module's own --moduleN_config instead (see this "
        "script's module docstring).",
    )
    parser.add_argument("--module0_config", help="Path to module0's config YAML. Required iff module0 is selected.")
    parser.add_argument(
        "--module1_config",
        help="Path to module1's config YAML (optional when module0 also runs in this "
        "invocation -- module1's own defaults are used if omitted. Required when module1 "
        "is the first selected module, to supply Load_QC_input_files/Load_QC_input_type).",
    )
    parser.add_argument("--module2_config", help="Path to module2's config YAML. Required iff module2 is selected.")
    # module3
    parser.add_argument(
        "--ligand_library",
        help="Path to the ligand library file (module3). Required iff module3 is selected.",
    )
    parser.add_argument(
        "--module3_config",
        help="Path to module3's config YAML (optional when module2 also runs in this "
        "invocation -- `top_k` defaults to 10 if omitted. Required when module3 is the "
        "first selected module, to supply `input`, module2's key_TF_table.csv).",
    )
    parser.add_argument("--output_dir", required=True, help="Base directory for all outputs (see module docstring).")
    parser.add_argument("--python", default=sys.executable, help="Python executable to use for each step.")
    parser.add_argument("-v", "--verbose", action="store_true", help="Pass -v/--verbose through to each step.")
    args = parser.parse_args()

    try:
        args.module = _parse_module_list(args.module) if args.module is not None else list(ALL_MODULES)
    except argparse.ArgumentTypeError as e:
        parser.error(str(e))
    modules = set(args.module)

    if 0 in modules and not args.module0_config:
        parser.error("--module0_config is required when module0 is selected (--module includes 0).")
    if 1 in modules and 0 not in modules and not args.module1_config:
        parser.error(
            "--module1_config is required when module1 is the first selected module -- "
            "its Load_QC_input_files (+ Load_QC_input_type) has to supply the input "
            "there's no module0 output to wire in this run (see configs/module1_config.yaml)."
        )
    if 2 in modules and not args.module2_config:
        parser.error("--module2_config is required when module2 is selected (--module includes 2).")
    if 3 in modules and not args.ligand_library:
        parser.error("--ligand_library is required when module3 is selected (--module includes 3).")
    if 3 in modules and 2 not in modules and not args.module3_config:
        parser.error(
            "--module3_config is required when module3 is the first selected module -- its "
            "`input` key has to supply module2's key_TF_table.csv, there's no module2 "
            "output to wire in this run (see configs/module3_config.yaml)."
        )
    return args


def format_duration(seconds: float) -> str:
    m, s = divmod(seconds, 60)
    h, m = divmod(m, 60)
    if h:
        return f"{int(h)}h {int(m)}m {s:.1f}s"
    if m:
        return f"{int(m)}m {s:.1f}s"
    return f"{s:.1f}s"


def run_step(name: str, cmd: list[str]) -> float:
    print(f"\n{'=' * 80}\n[{name}] Starting\n  Command: {' '.join(cmd)}\n{'=' * 80}")
    start = time.perf_counter()
    result = subprocess.run(cmd)
    elapsed = time.perf_counter() - start

    if result.returncode != 0:
        print(f"\n[{name}] FAILED after {format_duration(elapsed)} (exit code {result.returncode})")
        raise RuntimeError(f"[{name}] failed with exit code {result.returncode}")

    print(f"\n[{name}] Done in {format_duration(elapsed)}")
    return elapsed


def main() -> None:
    args = parse_args()
    modules = set(args.module)
    n_steps = len(modules)
    verbose_flag = ["-v"] if args.verbose else []

    output_dir = os.path.abspath(os.path.expanduser(args.output_dir))
    os.makedirs(output_dir, exist_ok=True)

    module0_out = os.path.join(output_dir, "module0_raw.h5ad")
    module1_out = os.path.join(output_dir, "module1_processed.h5ad")
    module1_out_hvg = os.path.join(output_dir, "module1_processed_hvg.h5ad")
    module2_dir = os.path.join(output_dir, "module2")
    key_tf_table = os.path.join(module2_dir, KEY_TF_TABLE_RELPATH)
    ranked_out = os.path.join(output_dir, "ranked_candidates.csv") if 3 in modules else None

    timings = {}
    pipeline_start = time.perf_counter()
    step_i = 0

    try:
        if 0 in modules:
            step_i += 1
            timings["module0"] = run_step(
                f"{step_i}/{n_steps} module0",
                [args.python, RUN_MODULE0, "--config", args.module0_config, "-o", module0_out, *verbose_flag],
            )

        if 1 in modules:
            step_i += 1
            module1_cmd = [args.python, RUN_MODULE1, "-o", module1_out,
                           "--output-hvg", module1_out_hvg, *verbose_flag]
            if 0 in modules:
                # module0 ran in this same invocation -- wire its output in, as before.
                module1_cmd += ["-i", module0_out]
            # else: module1 is the first selected module -- no -i, its own --config
            # supplies Load_QC_input_files/Load_QC_input_type instead (validated above).
            if args.module1_config:
                module1_cmd += ["--config", args.module1_config]
            timings["module1"] = run_step(f"{step_i}/{n_steps} module1", module1_cmd)

        if 2 in modules:
            step_i += 1
            module2_cmd = [
                args.python, RUN_MODULE2,
                "--config", args.module2_config,
                "--output_dir", module2_dir,
            ]
            if 1 in modules:
                module2_cmd += ["--adata", module1_out, "--adata-hvg", module1_out_hvg]
            # else: module2 is the first selected module -- no --adata/--adata-hvg, its
            # own --module2_config supplies `adata`/`adata_hvg` instead (see
            # configs/module2_config.yaml).
            timings["module2"] = run_step(f"{step_i}/{n_steps} module2", module2_cmd)

        if 3 in modules:
            step_i += 1
            module3_cmd = [args.python, RUN_MODULE3, "-l", args.ligand_library, "-o", ranked_out, *verbose_flag]
            if 2 in modules:
                module3_cmd += ["-i", key_tf_table]
            # else: module3 is the first selected module -- no -i, its own
            # --module3_config supplies `input` instead (see configs/module3_config.yaml).
            if args.module3_config:
                module3_cmd += ["--config", args.module3_config]
            timings["module3"] = run_step(f"{step_i}/{n_steps} module3", module3_cmd)
    except RuntimeError as e:
        print(f"\n{e}")
        sys.exit(1)

    total_elapsed = time.perf_counter() - pipeline_start

    print(f"\n{'=' * 80}\nscDock2 pipeline timing summary\n{'=' * 80}")
    for step_name, elapsed in timings.items():
        print(f"  {step_name:<10s}: {format_duration(elapsed)}")
    print(f"  {'Total':<10s}: {format_duration(total_elapsed)}")

    report_path = os.path.join(output_dir, "pipeline_timing.txt")
    with open(report_path, "w") as f:
        for step_name, elapsed in timings.items():
            f.write(f"{step_name}: {elapsed:.2f}s ({format_duration(elapsed)})\n")
        f.write(f"Total: {total_elapsed:.2f}s ({format_duration(total_elapsed)})\n")

    if ranked_out:
        print(f"\nDone. Final ranked candidates: {ranked_out}")
    elif 2 in modules:
        print(f"\nDone (module3 not run). Final candidate list: {key_tf_table}")
    elif 1 in modules:
        print(f"\nDone (module2/3 not run). Final processed AnnData: {module1_out}")
    else:
        print(f"\nDone (module1/2/3 not run). Final raw AnnData: {module0_out}")
    print(f"Timing report saved to {report_path}")


if __name__ == "__main__":
    main()
