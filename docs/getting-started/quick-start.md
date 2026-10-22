# Quick Start

scDock2 has four modules (module0~3), and you don't have to run all of them:
choose the module, or the combination of modules, that matches what you want
to do (see [scDock2's key applications](../index.md#scdock2s-key-applications)),
then run it as shown below. Every module is also a standalone script, and you
can find how to run each one on its own in its tutorial.

## Before you start

Finish the [Installation](installation.md) first, then prepare whatever the
modules you plan to run need:

- **module0:** a one-time download of the reference and the example data, see
  the [Module 0 Tutorial](../tutorials/module0.md#one-time-setup-reference--example-data).
- **module1:** Docker with the compose plugin and a GPU, see the
  [Module 1 Tutorial](../tutorials/module1.md).
- **module2:** the GRN inference files, see
  [Installation](installation.md#files-module2-needs-for-grn-inference).
- **module3:** an NGC API key (`export NGC_API_KEY=<your key>`) and
  `DRUG_FOLDER` set in `configs/module3_config.yaml`, see
  [Installation](installation.md#the-ngc-api-key-module3-needs).

## Run the whole pipeline

```bash
python scripts/run_pipeline.py \
    --module0_config configs/module0_config.yaml \
    --module1_config configs/module1_config.yaml \
    --module2_config configs/module2_config.yaml \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run1
```

These commands use the settings in the YAML files under `configs/`. Each
module has many parameters you can adjust there, such as QC thresholds,
clustering resolution and species. See the
[Configuration Reference](../configuration.md) for the common ones and where
to find the rest.

`run_pipeline.py` runs module0, module1, module2 and module3 in that order,
each as its own subprocess so that their heavy, sometimes conflicting
dependencies stay separate. Between modules it passes the files on for you:

- module0's `.h5ad` becomes module1's input.
- module1's two `.h5ad` files become module2's inputs.
- module1's `docking_protein_list.txt` is **copied** into module3's project
  folder (`--output_dir/module3`) and renamed `protein_list.txt`. The original
  stays in module1's extras folder.

`NGC_API_KEY` and `DRUG_FOLDER` always come from `--module3_config`, never
from `run_pipeline.py`'s own flags. module3 only receives module1's list,
never module2's results, even in a full run. To dock module2's key TFs, see
[Docking key TFs from module2](../tutorials/module3.md#docking-key-tfs-from-module2).

## Run only some of the modules

`--module` picks which modules run, separated by spaces and/or commas, for
example `--module 0 1 2 3` or `--module 1,2`. Omit it to run all four. For
example, to stop after module2 and get `key_TF_table.csv`, skip
`--module3_config`:

```bash
python scripts/run_pipeline.py \
    --module 0,1,2 \
    --module0_config configs/module0_config.yaml \
    --module1_config configs/module1_config.yaml \
    --module2_config configs/module2_config.yaml \
    --output_dir outputs/run1
```

A few rules apply:

- The selected modules always run in the order 0→1→2→3, whatever order you
  type them in.
- A module's input is only wired in automatically from the module before it
  when that module is also selected. Otherwise, set the input in that
  module's own config, the same as when running it standalone (see the table
  below).
- module3 is a special case: it reads **module1**'s output, not module2's.
  Selecting `--module 2,3` therefore wires nothing into module3.
- Nothing checks that a file you set by hand is in the right format, so an
  error only shows up once that module's script is partway through running.

| If you select | but not | Set this in its config |
| ------ | ------ | ---- |
| module1 | module0 | `Load_QC_input_files` and `Load_QC_input_type` (one of `h5ad`, `10x`, `multi10x`, `h5`, `txt`) in `--module1_config` |
| module2 | module1 | `adata` in `--module2_config` |
| module3 | module1 | `PROJECT_FOLDER` in `--module3_config`, a folder that already contains `protein_list.txt` |

`NGC_API_KEY` and `DRUG_FOLDER` are always required for module3, whether or
not module1 is selected. See the [Configuration Reference](../configuration.md)
for every setting.

For example, to continue from an existing `module1_processed.h5ad` into
module2 and module3, set `adata` in `configs/module2_config.yaml` and
`PROJECT_FOLDER` in `configs/module3_config.yaml`, then run:

```bash
python scripts/run_pipeline.py \
    --module 2,3 \
    --module2_config configs/module2_config.yaml \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run1
```

## Options of run_pipeline.py

| Flag | Meaning |
|---|---|
| `--module` | Which modules to run, for example `--module 0 1 2 3` or `--module 1,2`. Default: all four. They always run in 0→1→2→3 order, whatever order you type. |
| `--module0_config` | Required if module0 is selected. |
| `--module1_config` | Optional when module0 also runs in the same invocation (module1's own defaults are used if you leave it out). Required when module1 is the first selected module, to supply `Load_QC_input_files` and `Load_QC_input_type`. |
| `--module2_config` | Required if module2 is selected. |
| `--module3_config` | Required if module3 is selected. It always supplies `NGC_API_KEY` and `DRUG_FOLDER`, and `PROJECT_FOLDER` too unless module1 also runs in the same invocation. |
| `--output_dir` | Required. The base folder for every module's output. |
| `--python` | The Python executable used for each step. Defaults to the one running `run_pipeline.py`. |
| `-v` / `--verbose` | Passed through to each step. |

## Output layout

After `run_pipeline.py` finishes, `--output_dir` contains the files below, for
the modules that ran. To see what to expect in each module's results, read
**Check the results** in its tutorial:
[Module 0](../tutorials/module0.md#check-the-results),
[Module 1](../tutorials/module1.md#check-the-results),
[Module 2](../tutorials/module2.md#check-the-results) and
[Module 3](../tutorials/module3.md#check-the-results).

```text
module0_raw.h5ad
module1_processed.h5ad                 ← read by module2's GRNinference.py/
                                          KeyTFidentification.py (.X is RAW counts,
                                          full gene set; .obs carries scType/leiden labels)
module1_processed_hvg.h5ad             ← read by module2's processDataAddGRN.py
                                          (.X is log1p/HVG/scaled, with
                                          PCA/neighbors/UMAP already computed)
module1_processed_gpu_extras/          ← module1's extra outputs: markers.csv,
                                          sctype_scores.csv, LIANA tables and figures,
                                          docking_protein_list.csv/.txt, etc.
                                          (module3 only reads docking_protein_list.txt from here)
module2/04_key_tf_identification/key_TF_table.csv   (+ module2's other subfolders)
module3/                               ← module3's project folder
  protein_list.txt                     ← copy of module1_processed_gpu_extras/
                                          docking_protein_list.txt (only created when
                                          module1 is in this run's --module)
  protein/                             ← downloaded receptor structures
  diffdock_results/                    ← DiffDock output per gene
  unidock_results/                     ← Uni-Dock output per gene; the refined poses and scores
                                          in <gene>/local_refined/ are the final results
  module3_timing.txt
pipeline_timing.txt
```

- `module1_processed.h5ad` and `module1_processed_hvg.h5ad` carry the *same*
  clustering/annotation/UMAP in `.obs`/`.obsm`. They only differ in what `.X`
  (and the gene set) holds. See the
  [Module 1 Tutorial](../tutorials/module1.md#check-the-results)
  for why.
- module3's `protein_list.txt` is a **copy**, so the original
  `docking_protein_list.txt` stays in `module1_processed_gpu_extras/` and you
  can always check which proteins were selected for docking.
- module2's `key_TF_table.csv` is a separate ranking of GRN transcription
  factors. module3 does **not** use it automatically; module3's target list
  always comes from module1's LIANA output (see [About scDock2](../index.md)),
  even in a full run. To dock the key TFs, prepare them as your own protein
  list and run module3 on its own, see
  [Docking key TFs from module2](../tutorials/module3.md#docking-key-tfs-from-module2).

## Next

To understand what each module does, read [About scDock2](../index.md) or the
matching tutorial.
