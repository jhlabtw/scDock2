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
    module3: PROJECT_FOLDER in --module3_config (module3's real predecessor for this
             wiring is module1, not module2 -- see the Output layout note below)
See each configs/moduleN_config.yaml for the exact key.

Output layout under --output_dir (only the files for the modules actually
run appear):
    module0_raw.h5ad
    module1_processed.h5ad          (raw counts, full gene set -- GRNinference.py's input)
    module1_processed_hvg.h5ad      (log1p/HVG/PCA -- processDataAddGRN.py's input;
                                      see run_module1.py)
    module1_processed_gpu_extras/   (markers, LIANA tables, docking_protein_list.csv/.txt, ...)
    module2/04_key_tf_identification/   (key TF table + TF_list_global.txt; key_TF_table_perturbation.csv
                                         + TF_list_perturbation.txt with key_tf_method: perturbation;
                                         key_TF_table.csv with key_tf_method: out_degree;
                                         + module2's other subfolders)
    module3/                        (module3's project folder -- see below)
      protein_list.txt              (copied here from module1_processed_gpu_extras/
                                      docking_protein_list.txt, only when module1 is
                                      also selected in this run -- the original stays
                                      in module1_processed_gpu_extras/ too)
      protein/, diffdock_results/   (written by run_module3.py itself)
    pipeline_timing.txt

module3 needs a DiffDock NIM container (docker login + docker run, handled by
run_module3.py itself -- see its own docstring) and a project folder containing
protein_list.txt. When module1 is also selected in this same run, that folder is
built for you at --output_dir/module3, by moving module1's
docking_protein_list.txt (LIANA output, under module1_processed_gpu_extras/) there
and renaming it protein_list.txt. NGC_API_KEY and DRUG_FOLDER always come from
--module3_config, never from run_pipeline.py's own flags.

Example (everything):
    python run_pipeline.py \\
        --module0_config configs/module0_config.yaml \\
        --module1_config configs/module1_config.yaml \\
        --module2_config configs/module2_config.yaml \\
        --module3_config configs/module3_config.yaml \\
        --output_dir outputs/run

Example (stop after module2's key TFs -- --module3_config is then not
needed and module3's project folder is not built):
    python run_pipeline.py \\
        --module0_config configs/module0_config.yaml \\
        --module1_config configs/module1_config.yaml \\
        --module2_config configs/module2_config.yaml \\
        --module 0,1,2 \\
        --output_dir outputs/run

Example (module3 standalone -- PROJECT_FOLDER must already be set in
--module3_config, since there's no module1 run in this invocation to build it
from):
    python run_pipeline.py \\
        --module 3 \\
        --module3_config configs/module3_config.yaml \\
        --output_dir outputs/run
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
RUN_MODULE0 = os.path.join(SCRIPT_DIR, "module0", "run_module0.py")
RUN_MODULE1 = os.path.join(SCRIPT_DIR, "module1", "run_module1.py")
RUN_MODULE2 = os.path.join(SCRIPT_DIR, "module2", "run_module2.py")
RUN_MODULE3 = os.path.join(SCRIPT_DIR, "module3", "run_module3.py")

# Must match run_module2.py's own `run_full_pipeline()` output layout.
KEY_TF_DIR_RELPATH = "04_key_tf_identification"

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
        "--module3_config",
        help="Path to module3's config YAML (NGC_API_KEY, PROJECT_FOLDER, DRUG_FOLDER; "
        "see configs/module3_config.yaml). Required iff module3 is selected -- it always "
        "supplies NGC_API_KEY/DRUG_FOLDER, and PROJECT_FOLDER too unless module1 also "
        "runs in this same invocation (in which case it's built for you, see this "
        "script's module docstring).",
    )
    parser.add_argument("--output_dir", required=True, help="Base directory for all outputs (see module docstring).")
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
    if 3 in modules and not args.module3_config:
        parser.error(
            "--module3_config is required when module3 is selected (--module includes 3) -- "
            "it always supplies NGC_API_KEY and DRUG_FOLDER, and PROJECT_FOLDER too unless "
            "module1 is also selected in this same run (see configs/module3_config.yaml)."
        )
    if 3 in modules:
        key_error = check_ngc_api_key(args.module3_config)
        if key_error:
            parser.error(key_error)
    return args


def check_ngc_api_key(module3_config: str) -> str | None:
    """Check module3's NGC API key before any module runs, so a missing key or an
    unreplaced `<your key>` stops the run now instead of after module0-2 have
    finished. Resolves the key the way run_module3.py does: NGC_API_KEY from
    --module3_config, else the NGC_API_KEY environment variable. A placeholder
    such as "<your key>" in the config counts as unset. Returns an error
    message, or None if the key looks usable."""
    if os.environ.get("SCDOCK_MODULE3_EXTERNAL_NIM"):
        return None  # run_module3.py skips docker login, so it needs no key
    import yaml

    try:
        with open(module3_config) as f:
            config = yaml.safe_load(f) or {}
    except OSError as e:
        return f"Can't read --module3_config: {e}"

    config_key = config.get("NGC_API_KEY")
    if _is_placeholder_key(config_key):
        config_key = None  # run_module3.py treats it as unset too
    key = str(config_key or os.environ.get("NGC_API_KEY") or "").strip()

    if _is_placeholder_key(key):
        return (
            f"The NGC_API_KEY environment variable is still the placeholder {key!r}. "
            "Replace it with your own key from https://build.nvidia.com/settings/api-keys"
        )
    if not key:
        return (
            "No NGC API key, which module3 needs. Run `export NGC_API_KEY=<your key>` "
            "with your own key in place of <your key>, or set NGC_API_KEY in "
            f"{module3_config}. Get a key at https://build.nvidia.com/settings/api-keys"
        )
    return None


def _is_placeholder_key(key) -> bool:
    """Same rule as run_module3.py's is_placeholder_key(): "<your key>" etc."""
    key = str(key or "").strip()
    return key.startswith("<") and key.endswith(">")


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
    key_tf_dir = os.path.join(module2_dir, KEY_TF_DIR_RELPATH)
    # module3's project folder, built from module1's docking_protein_list.txt when module1
    # also runs in this invocation -- see run_step's module3 block and the module docstring.
    module3_dir = os.path.join(output_dir, "module3")
    module1_extras_dir = os.path.join(
        output_dir, os.path.splitext(os.path.basename(module1_out))[0] + "_gpu_extras"
    )

    timings = {}
    pipeline_start = time.perf_counter()
    step_i = 0

    try:
        if 0 in modules:
            step_i += 1
            timings["module0"] = run_step(
                f"{step_i}/{n_steps} module0",
                [sys.executable, RUN_MODULE0, "--config", args.module0_config, "-o", module0_out, *verbose_flag],
            )

        if 1 in modules:
            step_i += 1
            module1_cmd = [sys.executable, RUN_MODULE1, "-o", module1_out,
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
                sys.executable, RUN_MODULE2,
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
            module3_cmd = [sys.executable, RUN_MODULE3, "--config", args.module3_config, *verbose_flag]
            if 1 in modules:
                # module1 ran in this same invocation -- build module3's project folder
                # from its docking_protein_list.txt (LIANA output) instead of requiring
                # one to already exist.
                os.makedirs(module3_dir, exist_ok=True)
                docking_list_src = os.path.join(module1_extras_dir, "docking_protein_list.txt")
                if not os.path.isfile(docking_list_src):
                    raise RuntimeError(
                        f"module3: {docking_list_src} not found -- check Run_LIANA_run_liana "
                        f"in --module1_config; module3 needs module1's docking_protein_list.txt."
                    )
                shutil.copy2(docking_list_src, os.path.join(module3_dir, "protein_list.txt"))
                module3_cmd += ["--project", module3_dir]
            # else: module3 is the first selected module -- no --project override, its own
            # --module3_config supplies PROJECT_FOLDER instead (see configs/module3_config.yaml).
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

    if 3 in modules:
        if 1 in modules:
            print(f"\nDone. Final docking results under: {os.path.join(module3_dir, 'diffdock_results')}")
        else:
            print(
                "\nDone. Final docking results under PROJECT_FOLDER/diffdock_results "
                "(PROJECT_FOLDER from --module3_config)."
            )
    elif 2 in modules:
        print(f"\nDone (module3 not run). Key TFs under: {key_tf_dir}")
    elif 1 in modules:
        print(f"\nDone (module2/3 not run). Final processed AnnData: {module1_out}")
    else:
        print(f"\nDone (module1/2/3 not run). Final raw AnnData: {module0_out}")
    print(f"Timing report saved to {report_path}")


if __name__ == "__main__":
    main()
