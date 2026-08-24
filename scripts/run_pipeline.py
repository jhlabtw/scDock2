#!/usr/bin/env python
"""Run the whole scDock2 workflow: module0 -> module1 -> module2 -> module3.

Chains `run_module0.py` -> `run_module1.py` -> `run_module2.py` ->
`run_module3.py`, each as its own **subprocess** (same reasoning as
`run_module2.py`'s own internal chaining: keeps each module's process free
of the others' — often heavy, sometimes conflicting — dependencies), wiring
each step's output file into the next step's input automatically.

Every module is also runnable standalone (see each script's own --help) —
this is only the "run everything in one command" convenience on top.

Output layout under --output_dir:
    module0_raw.h5ad
    module1_processed.h5ad
    module2/04_key_tf_identification/key_TF_table.csv   (+ module2's other subfolders)
    ranked_candidates.csv   (skipped along with module3 -- see --skip_module3 below)
    pipeline_timing.txt

Example:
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
that isn't also a sign the engine got implemented) or passing --skip_module3,
which drops module3 from the chain entirely and stops after module2's
key_TF_table.csv -- --ligand_library/--module3_config are then not needed and
ranked_candidates.csv is not written:
    python run_pipeline.py \\
        --module0_config configs/module0_config.yaml \\
        --module1_config configs/module1_config.yaml \\
        --module2_config configs/module2_config.yaml \\
        --skip_module3 \\
        --output_dir outputs/run1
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


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run module0 -> module1 -> module2 -> module3 as one pipeline."
    )
    parser.add_argument("--module0_config", required=True, help="Path to module0's config YAML.")
    parser.add_argument(
        "--module1_config",
        help="Path to module1's config YAML (optional — each step's own defaults are used if omitted).",
    )
    parser.add_argument("--module2_config", required=True, help="Path to module2's config YAML.")
    # module3
    parser.add_argument(
        "--skip_module3", action="store_true",
        help="Drop module3 from the chain and stop after module2's key_TF_table.csv. "
        "module3 is still a NotImplementedError placeholder (no real docking engine "
        "wired up), so without this flag a full run always fails at that last step. "
        "--ligand_library/--module3_config/ranked_candidates.csv don't apply when set.",
    )
    parser.add_argument(
        "--ligand_library",
        help="Path to the ligand library file (module3). Required unless --skip_module3.",
    )
    parser.add_argument(
        "--module3_config",
        help="Path to module3's config YAML (optional — `top_k` defaults to 10 if omitted). Ignored with --skip_module3.",
    )
    parser.add_argument("--output_dir", required=True, help="Base directory for all outputs (see module docstring).")
    parser.add_argument("--python", default=sys.executable, help="Python executable to use for each step.")
    parser.add_argument("-v", "--verbose", action="store_true", help="Pass -v/--verbose through to each step.")
    args = parser.parse_args()
    if not args.skip_module3 and not args.ligand_library:
        parser.error("--ligand_library is required unless --skip_module3 is set.")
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
    verbose_flag = ["-v"] if args.verbose else []

    output_dir = os.path.abspath(os.path.expanduser(args.output_dir))
    os.makedirs(output_dir, exist_ok=True)

    module0_out = os.path.join(output_dir, "module0_raw.h5ad")
    module1_out = os.path.join(output_dir, "module1_processed.h5ad")
    module2_dir = os.path.join(output_dir, "module2")
    ranked_out = None if args.skip_module3 else os.path.join(output_dir, "ranked_candidates.csv")

    timings = {}
    pipeline_start = time.perf_counter()

    try:
        timings["module0"] = run_step(
            "1/4 module0",
            [args.python, RUN_MODULE0, "--config", args.module0_config, "-o", module0_out, *verbose_flag],
        )

        module1_cmd = [args.python, RUN_MODULE1, "-i", module0_out, "-o", module1_out, *verbose_flag]
        if args.module1_config:
            module1_cmd += ["--config", args.module1_config]
        timings["module1"] = run_step("2/4 module1", module1_cmd)

        module2_cmd = [
            args.python, RUN_MODULE2,
            "--adata", module1_out,
            "--config", args.module2_config,
            "--output_dir", module2_dir,
        ]
        timings["module2"] = run_step("3/4 module2", module2_cmd)

        key_tf_table = os.path.join(module2_dir, KEY_TF_TABLE_RELPATH)
        if args.skip_module3:
            print(
                "\n[4/4 module3] Skipped (--skip_module3) -- map_genes_to_structures/"
                "load_ligand_library/dock_one are still NotImplementedError placeholders."
            )
        else:
            module3_cmd = [
                args.python, RUN_MODULE3,
                "-i", key_tf_table,
                "-l", args.ligand_library,
                "-o", ranked_out,
                *verbose_flag,
            ]
            if args.module3_config:
                module3_cmd += ["--config", args.module3_config]
            timings["module3"] = run_step("4/4 module3", module3_cmd)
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
    else:
        print(f"\nDone (module3 skipped). Final candidate list: {key_tf_table}")
    print(f"Timing report saved to {report_path}")


if __name__ == "__main__":
    main()
