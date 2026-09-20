# Running the Full Pipeline

`run_pipeline.py` chains `run_module0.py` → `run_module1.py` → `run_module2.py`
→ `run_module3.py`, each as its own subprocess, wiring each step's output
file into the next step's input automatically.

Every module is also runnable standalone (see each script's own `--help`) —
`run_pipeline.py` is only the "run everything in one command" convenience on
top. See [Pipeline Overview](../pipeline-overview.md) for the rules on which
`--module` combinations actually get their inputs auto-wired.

## Basic usage

```bash
python scripts/run_pipeline.py \
    --module0_config configs/module0_config.yaml \
    --module1_config configs/module1_config.yaml \
    --module2_config configs/module2_config.yaml \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run1
```

## Flags

| Flag | Meaning |
|---|---|
| `--module` | Which modules to run, e.g. `--module 0 1 2 3` or `--module 1,2`. Default: all four. Always run in 0→1→2→3 order regardless of the order given here. |
| `--module0_config` | Required iff module0 is selected. |
| `--module1_config` | Optional when module0 also runs in the same invocation (module1's own defaults are used if omitted). Required when module1 is the first selected module, to supply `Load_QC_input_files`/`Load_QC_input_type`. |
| `--module2_config` | Required iff module2 is selected. |
| `--module3_config` | Required iff module3 is selected — always supplies `NGC_API_KEY`/`DRUG_FOLDER`, and `PROJECT_FOLDER` too unless module1 also runs in the same invocation. |
| `--output_dir` | Required. Base directory for every module's output. |
| `--python` | Python executable to use for each step. Defaults to the interpreter running `run_pipeline.py`. |
| `-v`/`--verbose` | Passed through to each step. |

## Output layout

Only the files for the modules actually run appear under `--output_dir`:

```text
module0_raw.h5ad
module1_processed.h5ad          (raw counts, full gene set — GRNinference.py/
                                  KeyTFidentification.py's input)
module1_processed_hvg.h5ad      (log1p/HVG/PCA — processDataAddGRN.py's input;
                                  see the Module 1 Tutorial)
module1_processed_gpu_extras/   (markers, LIANA tables, docking_protein_list.csv/.txt, ...)
module2/04_key_tf_identification/key_TF_table.csv   (+ module2's other subfolders)
module3/                        (module3's project folder — see below)
  protein_list.txt              (copied here from module1's
                                  docking_protein_list.txt, only when module1 is
                                  also selected in this run — the original stays
                                  in module1_processed_gpu_extras/ too)
  protein/, diffdock_results/   (written by run_module3.py itself)
pipeline_timing.txt
```

module3 needs a DiffDock NIM container (`docker login` + `docker run`,
handled by `run_module3.py` itself) and a project folder containing
`protein_list.txt`. When module1 is also selected in the same run, that
folder is built for you at `--output_dir/module3`, by **copying** module1's
`docking_protein_list.txt` (LIANA output) there and renaming it
`protein_list.txt` — the original file is left in place. `NGC_API_KEY` and
`DRUG_FOLDER` always come from `--module3_config`, never from
`run_pipeline.py`'s own flags.

## Examples

**Everything:**

```bash
python scripts/run_pipeline.py \
    --module0_config configs/module0_config.yaml \
    --module1_config configs/module1_config.yaml \
    --module2_config configs/module2_config.yaml \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run1
```

**Stop after module2's `key_TF_table.csv`** (`--module3_config` isn't needed,
and module3's project folder isn't built):

```bash
python scripts/run_pipeline.py \
    --module0_config configs/module0_config.yaml \
    --module1_config configs/module1_config.yaml \
    --module2_config configs/module2_config.yaml \
    --module 0,1,2 \
    --output_dir outputs/run1
```

**module3 standalone** (`PROJECT_FOLDER` must already be set in
`--module3_config`, since there's no module1 run in this invocation to build
it from):

```bash
python scripts/run_pipeline.py \
    --module 3 \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run1
```
