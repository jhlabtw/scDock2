# Configuration Reference

Each module has its own YAML config — simpler than one big nested config,
since every script only reads its own file, and `--config` can be omitted
entirely to fall back to each step's own defaults.

| Module | Config | Contents |
|---|---|---|
| module0 | `configs/module0_config.yaml` (required) | `reference` (kb ref params) + `kb_count` (kb count params + a `samples` list). |
| module1 | `configs/module1_config.yaml` (optional) | `scDock2_gpu.py`'s own flat key schema (`Load_QC_*`/`DR_Cluster_*`/`Markers_Annotation_*`/`Run_LIANA_*`, ...) — different from the other modules' nested, short-key style; it's passed straight through upstream with no translation layer. Omit it to use `scDock2_gpu.py`'s built-in defaults (mouse/kidney). `output_dir` is always overwritten by `run_module1.py` from `-o`. `Load_QC_input_files`/`Load_QC_input_type` are only overwritten when `-i` is passed (forced to `h5ad`); without `-i`, both keys are read straight from the config — `Load_QC_input_files` must be a path visible inside the container (`/work/...` or `/data/...`), and `Load_QC_input_type` can be `h5ad`/`10x`/`multi10x`/`h5`/`txt`, and now must be set explicitly (omitting it raises an error instead of silently defaulting to `multi10x`). |
| module2 | `configs/module2_config.yaml` (required) | `tf_list_path` / `feathers_path` / `motif_path` / `species` / `processing` / `class_key` / `top_n_tfs`. Only replaces `run_module2.py`'s own flags — the 4 real scripts underneath (`GRNinference.py`, etc.) still take their own plain CLI flags, unaffected by this file. `adata` is only read when `--adata` is omitted. |
| module3 | `configs/module3_config.yaml` (required) | `NGC_API_KEY` (can also be supplied via the `NGC_API_KEY` environment variable instead of the file) and `DRUG_FOLDER` (ligand `.sdf` folder) are always read; `PROJECT_FOLDER` is only read when `--module 3` isn't selected together with module1 and `--project` isn't passed. |

## module0

See `configs/module0_config.yaml` for the annotated file. Two top-level
sections:

- **`reference`** — `kb ref --workflow nac ...` params, built once and reused
  across every run (`genome_fasta`, `gtf`, `index_path`, `t2g_path`,
  `cdna_fa`, `nascent_fa`, `t2c_cdna`, `t2c_nascent` are required; `workflow`,
  `tmp_dir`, `keep_tmp`, `verbose`, `skip_if_index_exists` have defaults).
- **`kb_count`** — `kb count --workflow nac --h5ad --cellranger ...` params +
  a `samples` list (one entry per sample, each with `name`, `output_dir`,
  `fastqs`).

## module1

See `configs/module1_config.yaml` for the fully annotated file — every key
has a `# [type] Description. Default X.` comment. Sections: Output,
Input/QC, Normalization, Dimensionality Reduction/Clustering, Batch
correction (Integration), Annotation, Visualization, LIANA, and scVI
(read only when `DR_Cluster_representation_method` is `"scvi"`).

## module2

See `configs/module2_config.yaml`. Grouped by which of the four real scripts
each key feeds:

- GRN inference (`GRNinference.py`): `tf_list_path`, `feathers_path`,
  `motif_path`, `species` — all required.
- Process + attach prior GRN (`processDataAddGRN.py`): `processing`,
  `include_ambiguous`.
- RegVelo (`RegVelo_analysis.py`): `class_key`.
- Key TF identification (`KeyTFidentification.py`): `top_n_tfs` (optional).

## module3

See `configs/module3_config.yaml`. Three keys: `NGC_API_KEY`,
`PROJECT_FOLDER`, `DRUG_FOLDER` — see
[Installation](getting-started/installation.md#the-ngc-api-key-module3-needs)
for how `NGC_API_KEY` resolves between the config file and the environment
variable.
