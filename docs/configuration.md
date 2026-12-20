# Configuration Reference

Each module has its own YAML config in the `configs/` folder. Pass it to
`run_pipeline.py` with `--module0_config` to `--module3_config`, and edit the
file to change the module's parameters.

Each section below lists the settings you have to fill in yourself and, for
module1 and module2, the optional ones you are most likely to change. The rest
can stay at their defaults. Every setting, with its type and default, is in the
comments of the YAML file, which each section links to on GitHub.

## module0

Config file: [`configs/module0_config.yaml`](https://github.com/jhlabtw/scDock2/blob/main/configs/module0_config.yaml).
The paths in the file are examples, so point them at wherever you downloaded
your reference and fastq files (see the
[Module 0 Tutorial](tutorials/module0.md)).

Required:

| Setting | What it does |
|---|---|
| `reference.genome_fasta` / `reference.gtf` / `reference.index_path` | Paths of the genome FASTA and the gene annotation GTF for `kb ref`, and where the index is written. The index is built once and reused on later runs. `kb ref` also writes `t2g_path`, `cdna_fa`, `nascent_fa`, `t2c_cdna` and `t2c_nascent`, so point them at the same folder. |
| `kb_count.samples` | Your samples. Each entry has a `name`, an `output_dir` and its `fastqs`. List the fastqs as R1, R2 of the first lane, then R1, R2 of the next lane, and so on, because `kb count` reads them in this order. |

Optional:

| Setting | What it does |
|---|---|
| `kb_count.technology` | The technology your library was made with. Default `10xv2`. It has to match your data, so change it for another one, for example 10x v3. Run `kb --list` to see the supported values. |

## module1

Config file: [`configs/module1_config.yaml`](https://github.com/jhlabtw/scDock2/blob/main/configs/module1_config.yaml).
You can run module1 with its defaults, but you have to set the settings in
the first table yourself. `Load_QC_species` and `Run_LIANA_resource` must
agree, or the run raises an error.

Required:

| Setting | What it does |
|---|---|
| `Load_QC_input_files` / `Load_QC_input_type` | Your input data and its format (`h5ad`, `10x`, `multi10x`, `h5` or `txt`). Not needed when module0 runs in the same command, because its result is passed to module1 automatically. |
| `Load_QC_metadata_file` | A CSV with information about your samples, such as a `group` column with each sample's condition. The first column is the sample name. |
| `Load_QC_species` | `mouse` or `human`. Default `mouse`. |
| `Markers_Annotation_tissue_type` | The tissue scType scores against. It must match a `tissueType` in `sctype_marker_db.xlsx`. To use your own markers, see [Use your own annotation database](tutorials/module1.md#use-your-own-annotation-database-optional). Default `Kidney`. |
| `Run_LIANA_resource` | The ligand-receptor resource: `mouseconsensus` for mouse, `consensus` for human. It has to match `Load_QC_species`. |

Optional:

| Setting | What it does |
|---|---|
| `Load_QC_min_features` / `Load_QC_min_cells` / `Load_QC_max_mito` | QC thresholds. Defaults `200`, `3` and `0.1`. |
| `DR_Cluster_dims` | Number of principal components (PCs) used for clustering. Give an integer to set it yourself, or `"auto"` to pick it with the elbow of the scree curve, which tends to pick a small number. Default `50`. |
| `DR_Cluster_resolution` | Clustering resolution. A higher resolution gives more clusters. Default `1.0`. |
| `DR_Cluster_clustering_algorithm` | `leiden` or `louvain`. Default `leiden`. |
| `Run_Integration_run_integration` | Turn on Harmony batch correction. Default `false`. |
| `Run_LIANA_magnitude_threshold` | An interaction counts as significant when its `magnitude_rank` is below this value. Default `0.05`. It decides which interactions are counted in the circle plots and which are kept in the significant tables. |
| `Run_LIANA_specificity_threshold` | If you set it, an interaction also needs a `specificity_rank` below this value to count as significant. Default `null`, which uses `magnitude_rank` alone. |
| `Run_LIANA_circle_min_edge` | Which arrows the circle plots draw. An arrow goes from a sender to a receiver cell type, and its thickness is the number of significant interactions. `auto` (the default) draws every arrow in a single-group run, and in a comparison only the arrows at or above the 75th percentile of the two groups together, roughly the busiest quarter, so a missing arrow does not mean no interaction. Give an integer to draw every arrow with at least that many interactions, for example `1` for all. |
| `Run_LIANA_top_n` | Number of top interactions (cell-pair rows) kept, written to `top<N>_LR_singleGroup.csv`. The proteins in these rows, with duplicates removed, become `docking_protein_list.txt`, so this sets how many proteins module3 docks, but the number of proteins is not the same as `N`. `Bubble_singleGroup_top<N>_narrow` is the same selection drawn with the x axis held to the cell-pairs those N rows were picked at, instead of every cell-pair where a kept ligand-receptor pair is significant. Default `20`. |
| `Run_LIANA_multigroup` | `true` compares two conditions, `false` runs LIANA once over all cells. The shipped config uses `false`. |
| `Run_LIANA_group_key` | The column of `obs` that holds the condition labels. Default `group`. |
| `Run_LIANA_groups` | The two values of that column to compare, for example `["Normal", "Tumor"]`. The second is the group being tested, and the order sets the direction, see `Run_LIANA_comparison_type`. |
| `Run_LIANA_comparison_type` | Which interactions to keep when you compare two conditions. `directional` keeps only the interactions that are stronger in the second group of `Run_LIANA_groups`. For example, with `["Normal", "Tumor"]` it keeps the ones stronger in `Tumor`, and to keep the ones stronger in `Normal` you swap the two names. `absolute` keeps the interactions that differ in either direction. The shipped config uses `directional`. |
| `Run_LIANA_multigroup_top_n` | When you compare two conditions, the number of top interactions (cell-pair rows) kept, written to `top<N>_LR_multiGroup.csv`. It plays the role of `Run_LIANA_top_n` in a comparison, so it also sets which proteins go to `docking_protein_list.txt` and module3. `Bubble_comparison_<g1>vs<g2>_top<N>_narrow` is the same selection drawn with the x axis held to the cell-pairs those N rows were picked at, instead of every cell-pair where a kept ligand-receptor pair is significant. Default `20`. |

This table lists only some of module1's settings. module1 has many more. To
see all of them, with their types and defaults, open
[`configs/module1_config.yaml`](https://github.com/jhlabtw/scDock2/blob/main/configs/module1_config.yaml)
on GitHub.

## module2

Config file: [`configs/module2_config.yaml`](https://github.com/jhlabtw/scDock2/blob/main/configs/module2_config.yaml).

Required:

| Setting | What it does |
|---|---|
| `species` | `human` or `mouse`. |
| `tf_list_path` / `feathers_path` / `motif_path` | The GRN inference files. See [Installation](getting-started/installation.md#files-module2-needs-for-grn-inference) for where to download them. |

Optional:

| Setting | What it does |
|---|---|
| `seed` | The random seed of GRN inference, so running again on the same data gives the same GRN (the last digits can still differ on a different GPU or library version). Default `0`. Set `null` to pick a new seed every run; the log then prints it as `GRN seed: N`, and `seed: N` repeats that run. |
| `include_ambiguous` | Add the `ambiguous` layer to `spliced`, so `spliced` is `mature` + `ambiguous`. Default `true`. Set `false` to use `mature` alone as `spliced`. |
| `class_key` | The `adata.obs` column the velocity plot is coloured by. Default `leiden`. Set it to `cell_type` to colour by module1's annotation. With `key_tf_method: perturbation`, the terminal states are also named after this column. |
| `key_tf_method` | How the key transcription factors (TFs) are found. Default `regulon_activity`: score each TF's regulon in the GRN that RegVelo learned, in every cell, and keep the TFs whose program is running in enough cells (`TF_list_global.txt`). Needs a GPU. `perturbation`: knock out each TF in RegVelo's model and measure how much the cells' chances of reaching each terminal state change; CellRank picks the terminal states (`TF_list_perturbation.txt`). Needs a GPU and takes one to three minutes per TF. `out_degree`: rank the TFs of the prior GRN by how many genes each one regulates (`key_TF_table.csv`). See the [Module 2 Tutorial](tutorials/module2.md#what-module2-does). |
| `min_frac_active` | `regulon_activity` only. A TF is a key TF when its program is significantly running in at least this fraction of cells. Default `0.1`. |
| `min_frac_expressed` | `regulon_activity` only. ...and its own mRNA is detected in at least this fraction of cells. Default `0.1`. |
| `n_states` | `perturbation` only. How many macrostates CellRank computes before it keeps the stable ones as terminal states. Default `10`. Too many splits off small clusters that CellRank then calls terminal. |
| `min_effect` | `perturbation` only. A TF is a key TF when knocking it out shifts the chance of reaching some terminal state by at least this, measured as AUC − 0.5. Default `0.03`. |
| `top_n_tfs` | `out_degree` only. Keep only the top N transcription factors by out-degree. By default every identified TF is kept. |

## module3

Config file: [`configs/module3_config.yaml`](https://github.com/jhlabtw/scDock2/blob/main/configs/module3_config.yaml).
You have to fill in its settings yourself, there are no defaults.

| Setting | What it does |
|---|---|
| `NGC_API_KEY` | Your NVIDIA NGC API key. It can also come from the `NGC_API_KEY` environment variable, see [Installation](getting-started/installation.md#the-ngc-api-key-module3-needs). |
| `DRUG_FOLDER` | The folder of ligand `.sdf` files, one molecule per file. Always required. |
| `PROJECT_FOLDER` | module3's working folder: it reads `protein_list.txt` from it and writes all its results into it. Only needed when module1 isn't in the same run, see the [Quick Start](getting-started/quick-start.md#run-only-some-of-the-modules). |
