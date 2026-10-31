# Configuration Reference

Each module has its own YAML config in the `configs/` folder. Pass it with
`--config`, and edit the file to change a module's parameters.

This page lists the settings you are most likely to change. **Every** setting,
with its type and default value, is documented in the comments of the YAML
file itself. Each section below links to that file on GitHub.

| Module | Config file | Required? |
|---|---|---|
| module0 | [`configs/module0_config.yaml`](https://github.com/jhlabtw/scDock2/blob/main/configs/module0_config.yaml) | Yes |
| module1 | [`configs/module1_config.yaml`](https://github.com/jhlabtw/scDock2/blob/main/configs/module1_config.yaml) | No. Without it, module1 uses its built-in defaults (mouse, kidney). |
| module2 | [`configs/module2_config.yaml`](https://github.com/jhlabtw/scDock2/blob/main/configs/module2_config.yaml) | Yes |
| module3 | [`configs/module3_config.yaml`](https://github.com/jhlabtw/scDock2/blob/main/configs/module3_config.yaml) | Yes |

## module0

Config file: [`configs/module0_config.yaml`](https://github.com/jhlabtw/scDock2/blob/main/configs/module0_config.yaml).
The paths in the file are examples, so point them at wherever you downloaded
your reference and fastq files (see the
[Module 0 Tutorial](tutorials/module0.md)).

| Setting | What it does |
|---|---|
| `reference` (`genome_fasta`, `gtf`, `index_path`, ...) | Paths of the reference files for `kb ref`. The index is built once and reused on later runs. |
| `kb_count.samples` | Your samples. Each entry has a `name`, an `output_dir` and its `fastqs` (R1/R2 pairs, one pair per lane). |
| `kb_count.technology` | The technology passed to `kb count`. It has to match how your library was made. Default `10xv2`, so change it for other chemistries such as 10x v3. |
| `kb_count.threads` / `kb_count.memory` | Resources for `kb count`. Defaults `8` threads and `16G`. |

## module1

Config file: [`configs/module1_config.yaml`](https://github.com/jhlabtw/scDock2/blob/main/configs/module1_config.yaml).
The defaults are for mouse kidney data. For another dataset, change
`Load_QC_species`, `Run_LIANA_resource` and `Markers_Annotation_tissue_type`
**together**: the species and the LIANA resource must agree, or the run
raises an error. For human data, use `Load_QC_species: "human"` and
`Run_LIANA_resource: "consensus"`.

| Setting | What it does |
|---|---|
| `Load_QC_input_files` / `Load_QC_input_type` | Your input data and its format (`h5ad`, `10x`, `multi10x`, `h5` or `txt`). Not needed when module0 runs in the same command, because its result is passed to module1 automatically. |
| `Load_QC_metadata_file` | A CSV with information about your samples, such as a `group` column with each sample's condition. The first column is the sample name. |
| `Load_QC_species` | `mouse` or `human`. Default `mouse`. |
| `Load_QC_min_features` / `Load_QC_min_cells` / `Load_QC_max_mito` | QC thresholds. Defaults `200`, `3` and `0.1`. |
| `DR_Cluster_dims` | Number of principal components (PCs) used for clustering. Give an integer to set it yourself, or `"auto"` to pick it with the elbow of the scree curve, which tends to pick a small number. Default `50`. |
| `DR_Cluster_resolution` | Clustering resolution. A higher resolution gives more clusters. Default `1.0`. |
| `DR_Cluster_clustering_algorithm` | `leiden` or `louvain`. Default `leiden`. |
| `DR_Cluster_leiden_backend` | Where Leiden clustering runs. `gpu` (cuGraph) is fast but not exactly reproducible on large datasets; `cpu` (igraph, on the GPU-built graph) gives the same clusters every run but is about 30 times slower for this step. See [Clusters can differ between runs](tutorials/module1.md#things-worth-knowing). Default `gpu`. |
| `Run_Integration_run_integration` | Turn on Harmony batch correction. Default `false`. |
| `Markers_Annotation_tissue_type` | The tissue scType scores against. It must match a `tissueType` in `sctype_marker_db.xlsx`. To use your own markers, see [Use your own annotation database](tutorials/module1.md#use-your-own-annotation-database). Default `Kidney`. |
| `Run_LIANA_resource` | The ligand-receptor resource: `mouseconsensus` for mouse, `consensus` for human. |
| `Run_LIANA_top_n` | Number of top interactions kept. These also become the proteins written to `docking_protein_list.txt`, so this sets how many proteins module3 docks. Default `20`. |
| `Run_LIANA_multigroup` / `Run_LIANA_group_key` / `Run_LIANA_groups` | Compare two conditions instead of running over all cells, for example `["Normal", "Tumor"]`. |
| `Run_LIANA_comparison_type` | How the two conditions are compared. `directional` keeps only the pairs that are stronger in the second group of `Run_LIANA_groups` (swap the two names to keep the other side). `absolute` keeps both directions. The shipped config uses `directional`. |
| `Run_LIANA_multigroup_top_n` | When you compare two conditions, the number of top pairs kept. It plays the role of `Run_LIANA_top_n` in a comparison, so it also sets how many proteins go to `docking_protein_list.txt` and module3. Default `20`. |

## module2

Config file: [`configs/module2_config.yaml`](https://github.com/jhlabtw/scDock2/blob/main/configs/module2_config.yaml).

| Setting | What it does |
|---|---|
| `species` | `human` or `mouse`. Required. |
| `tf_list_path` / `feathers_path` / `motif_path` | The GRN inference files. Required. See [Installation](getting-started/installation.md#files-module2-needs-for-grn-inference) for where to download them. |
| `include_ambiguous` | Add the `ambiguous` layer to `spliced`, so `spliced` is `mature` + `ambiguous`. Default `true`. Set `false` to use `mature` alone as `spliced`. |
| `class_key` | The `adata.obs` column the velocity plot is coloured by. Default `leiden`. Set it to `cell_type` to colour by module1's annotation. |
| `top_n_tfs` | Keep only the top N transcription factors by out-degree. By default every identified TF is kept. |

## module3

Config file: [`configs/module3_config.yaml`](https://github.com/jhlabtw/scDock2/blob/main/configs/module3_config.yaml).
It has three settings.

| Setting | What it does |
|---|---|
| `NGC_API_KEY` | Your NVIDIA NGC API key. It can also come from the `NGC_API_KEY` environment variable, see [Installation](getting-started/installation.md#the-ngc-api-key-module3-needs). |
| `DRUG_FOLDER` | The folder of ligand `.sdf` files, one molecule per file. Always required. |
| `PROJECT_FOLDER` | module3's working folder: it reads `protein_list.txt` from it and writes all its results into it. Only needed when module1 isn't in the same run, see the [Quick Start](getting-started/quick-start.md#run-only-some-of-the-modules). |
