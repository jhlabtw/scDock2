# Module 1 — Single-cell Analysis

module1 takes a single-cell **raw count matrix** (how many times each gene was
detected in each cell), and optionally a
file with information about your samples, such as which condition each sample
belongs to. It runs QC, clustering, cell-type annotation and cell-cell
communication analysis on the GPU, and finds the proteins that go on to
docking. When it finishes you will have:

- the **processed scRNA-seq data**, an `.h5ad` file with the clusters, cell
  types and UMAP;
- **figures** for each step of the analysis, such as QC, clustering, cell-type
  annotation and cell-cell communication;
- the **cell-cell communication results**, as tables and plots;
- `docking_protein_list.txt`, the list of candidate targets for
  [Module 3](module3.md).

**Which module to start at depends on your data:**

- **You have raw fastq files:** run [Module 0](module0.md) first. Its output,
  `module0_raw.h5ad`, is module1's input.
- **You already have a raw count matrix:** start here, at module1. Skip
  module0. module1 reads several file formats, listed in
  [What you need](#what-you-need).

If you start at module1, you can still run module3. But module2 needs
spliced and unspliced counts (`spliced` and `unspliced` layers, or `mature`
and `nascent` layers). If your data doesn't have them, module2 stops with
an error. Only module0 produces them from fastq files.

**Citing the tools:** module1 uses rapids-singlecell, scanpy, the scType method with the scMayoMap marker database, LIANA and Leiden clustering, and optionally Harmony and scVI. See [References](../references.md#module1) for the papers to cite.

## What you need

The settings named below (`Load_QC_...`) go in the module1
config, `configs/module1_config.yaml`, which you pass with `--module1_config`
(see [Step 1](#step-1-set-the-config)). When module0 runs in the same command
(`--module 0,1`), its result is passed to module1 automatically, and you
don't need to set `Load_QC_input_files` or `Load_QC_input_type`.

- **A raw count matrix**, either `module0_raw.h5ad` from module0 or your own
  data. Choose the format with `Load_QC_input_type` in the config, and point
  `Load_QC_input_files` at your data:

  | `Load_QC_input_type` | What to point `Load_QC_input_files` at |
  |---|---|
  | `h5ad` | One `.h5ad` file. |
  | `10x` | One 10x matrix folder (a single sample). |
  | `multi10x` | A folder that contains one 10x matrix folder for each sample. |
  | `h5` | A folder of 10x `.h5` files, one file per sample. |
  | `txt` | A folder of `.txt` files, one file per sample, with genes as rows and cells as columns. |

  Every stage assumes it holds **raw counts**, not normalized values. If your `.h5ad` stores
  raw counts in a layer instead of `.X`, name that layer with
  `Load_QC_counts_layer`. Any embeddings or clusters already stored in your
  `.h5ad` are dropped and recomputed. Other formats, such as Seurat or loom
  files, are not read directly, so convert them to `.h5ad` first.
- **Docker with the compose plugin, and an NVIDIA GPU** (with its driver and
  the NVIDIA Container Toolkit). module1's analysis runs in a
  container, which module1 starts for you. See the
  [Installation](../getting-started/installation.md#host-requirements-for-module1)
  page.

## Step 1: Set the config

Open `configs/module1_config.yaml` and point `Load_QC_input_files` and
`Load_QC_input_type` at your data (see [What you need](#what-you-need)). To
continue from an earlier module0 run, use its result:

```yaml
Load_QC_input_files: outputs/run/module0_raw.h5ad
Load_QC_input_type: h5ad
```

The data has to be inside the repository folder, because module1's container
can only see files there.

The other defaults are for **mouse kidney** data. For another dataset, change
`Load_QC_species`, `Run_LIANA_resource` and `Markers_Annotation_tissue_type`
together. `Markers_Annotation_tissue_type` must be one of the tissue names in
the marker database. See
[Use your own annotation database](#use-your-own-annotation-database) for what
is in it and how to add your own tissue. The full list of names is the
`tissueType` column of
[sctype_marker_db.xlsx](https://github.com/jhlabtw/scDock2/blob/main/scripts/module1/sctype_marker_db.xlsx).

**Compare two conditions (optional).** To compare the cell-cell communication
between two conditions, for example `Normal` and `Tumor`, tell module1 which
condition each sample belongs to:

1. Make a CSV file whose first column is the sample name. The other columns
   are added to every cell of that sample. Add a `group` column with the
   condition of each sample:

   ```text
   sample,group
   S1,Normal
   S2,Normal
   S3,Tumor
   ```

2. Set `Load_QC_metadata_file` to the path of this file.
3. Set `Run_LIANA_multigroup: true`, because the comparison is off in the
   shipped config, and name the two groups in `Run_LIANA_groups`, for example
   `["Normal", "Tumor"]`.

`Run_LIANA_group_key` is the column that holds the conditions. It is `group` by
default, so change it only if your column has another name. With an `.h5ad`
input, the columns can already be in `.obs`, so you don't need the CSV.
`Load_QC_sample_key` names the column that identifies the samples.

The other settings you may want to change are QC thresholds, clustering and
batch correction. See the [Configuration Reference](../configuration.md#module1).

## Step 2: Run module1

```bash
python scripts/run_pipeline.py --module 1 \
    --module1_config configs/module1_config.yaml \
    --output_dir outputs/run
```

- `--module 1`: run only module1.
- `--module1_config`: the config file from Step 1.
- `--output_dir`: the folder where module1 saves its results. Choose any
  folder you like.

To run module0 and module1 together, use `--module 0,1` and add
`--module0_config`. module0's result is then passed to module1 automatically.

## What module1 does

module1 first starts the GPU container, hands the data and config to it, and
copies the results back afterwards.

1. **Load and QC.** Reads the input (and the sample information file, if
   you gave one) and drops low-quality cells and rarely detected genes, using
   the QC thresholds in the config.
2. **Normalization and HVG.** Normalizes and log-transforms the counts, then
   selects the highly variable genes. A full-gene, log-normalized copy is
   kept in `adata.raw`.
3. **PCA, clustering and UMAP.** Runs PCA, picks the number of components
   (`DR_Cluster_dims`), optionally corrects batch effects with Harmony,
   clusters the cells with Leiden, and computes a UMAP for visualization.
4. **Marker genes.** Finds the differentially expressed genes for each
   cluster and writes `markers.csv`. If there are fewer than two clusters,
   it raises an error asking you to raise the resolution.
5. **Cell-type annotation.** Uses the scType method to score each cluster
   against a marker database for the tissue you set, labels it with the
   best-scoring cell type, and labels clusters scoring too low as "Unknown".
   The database is mainly based on scMayoMap, and you can add your own cell
   types and markers, see
   [Use your own annotation database](#use-your-own-annotation-database).
6. **Cell-cell communication.** Uses LIANA to find significant
   ligand-receptor pairs between cell types, either over all cells or by
   comparing two conditions. The top-ranked pairs give
   `docking_protein_list.txt`, **which is where module3's target proteins
   come from.**

## Use your own annotation database

module1 annotates cell types with the scType method, using the marker
database `scripts/module1/sctype_marker_db.xlsx`. You can add your own tissue,
cell types and markers to it.

**What is in the database now.** It has 741 cell types for 36 tissues. The
`source` column of each row says where it came from:

| Source | Tissues |
|---|---|
| [scMayoMap](https://github.com/chloelulu/scMayoMap) (most of the database) | 28 tissues, such as `kidney`, `brain`, `blood`, `lung`, `liver`, `heart` and `skin` |
| [ScTypeDB](https://github.com/IanevskiAleksandr/sc-type) | `Adrenal`, `Hippocampus`, `Immune system`, `Intestine` |
| scDock | `Neuroblastoma`, `breast cancer` |
| Published studies | `fetal brain` ([Braun 2023](../references.md#module1)), `LUAD_paper` ([Kim 2020](../references.md#module1)) |

The `tissueType` column has the full list of tissue names.

There is no setting for the file's location. The file always has to be
`scripts/module1/sctype_marker_db.xlsx`, so you edit that file. It is read from
the repository folder, so there is nothing to rebuild.

**1. Add your cell types to the file.** Each row is one cell type. The columns
that module1 reads are:

| Column | What to put in it |
|---|---|
| `tissueType` | The tissue this cell type belongs to. All the rows of one tissue share the same value. This is the name you will give module1 in step 2. |
| `cellName` | The name of the cell type. This is the label that ends up in `cell_type`. |
| `geneSymbolmore1` | The **positive** markers: genes expressed in this cell type. Separate them with commas, for example `Nphs1,Nphs2,Podxl`. |
| `geneSymbolmore2` | The **negative** markers: genes that should *not* be expressed in this cell type. Can be left empty. |

The file also has `shortName` and `source` columns. module1 doesn't use
them, but fill in `source` for your own rows so that you can tell later where
your markers came from. Use gene symbols that
match your data. Capital letters don't matter, so `Nphs1` and `NPHS1` are the
same.

The easiest way is to **add new rows** with a new `tissueType` and keep the
existing ones. To use only your own markers, you can replace the file with
one of your own that has the same name and columns.

**2. Tell module1 which tissue to use.** Set `Markers_Annotation_tissue_type`
in `configs/module1_config.yaml` to your `tissueType` value. Capital letters
don't matter here either. If the name isn't in the file, module1 stops with
an error that lists the tissues it found.

```yaml
Markers_Annotation_tissue_type: "my_tissue"
```

A few things to know about how the markers are scored:

- Each cluster is scored against every cell type of the chosen tissue, and
  gets the label of the highest scorer. The scores are written to
  `sctype_scores.csv`, so you can see how close the second choice was.
- A marker that appears in only a few cell types counts for more than one
  shared by many, so choose markers that tell your cell types apart.
- Clusters whose best score is too low are labeled `Unknown`. If your new
  cell types are not being picked up, check `Unknown` in the log and lower
  `Markers_Annotation_unknown_fraction`, see the
  [Configuration Reference](../configuration.md#module1).

## Check the results

The results are saved as shown below.

```text
outputs/run/                            # the --output_dir you gave
├── module1_processed.h5ad              # raw counts, full gene set
├── module1_processed_hvg.h5ad          # log-normalized, HVG subset
├── module1_processed_gpu_extras/       # everything else
│   ├── qc_violin_preQC.png             # figures
│   ├── qc_violin_postQC.png
│   ├── ElbowPlot.pdf
│   ├── umap_clusters.png
│   ├── umap_samples.png
│   ├── umap_celltype_sctype.png
│   ├── markers.csv                     # marker genes and annotation
│   ├── sctype_scores.csv
│   ├── obs_annotated.csv.gz
│   ├── liana_results.csv               # cell-cell communication
│   ├── singleGroup_significant_LR.csv
│   ├── top<N>_LR_singleGroup.csv
│   ├── Bubble_*.pdf                    # bubble plots, circle plots and heatmap
│   ├── Circle_plot_*.pdf
│   ├── Signaling_strength_heatmap.pdf
│   ├── docking_protein_list.csv        # the proteins for module3
│   └── docking_protein_list.txt
└── pipeline_timing.txt
```

- The two `.h5ad` files are the processed scRNA-seq data. They differ in what
  `.X` holds, see [Things worth knowing](#things-worth-knowing).
- When you compare two conditions, `liana_res_<group>.csv` and
  `multiGroup_significant_LR.csv` replace the `singleGroup` files.

For where these sit in a full pipeline run, see the
[Output Layout](../getting-started/quick-start.md#output-layout).

## Things worth knowing

- **The GPU container keeps running after module1 finishes.** It sits idle
  between runs, which lets the next run skip the roughly five minute package
  install, even when you switch to a different dataset (each run is a fresh
  process, so nothing from a previous run carries over). See
  [Installation](../getting-started/installation.md#host-requirements-for-module1)
  for how to shut it down.
- **Why two `.h5ad` files?** The container's own output is the
  log-normalized one (`module1_processed_hvg.h5ad`). To make
  `module1_processed.h5ad`, module1 takes
  the full-gene shape from `adata.raw` and puts the original raw counts back
  into `.X`, because module2 runs its own normalization and can't take
  already-processed values.
- **Clusters can differ between runs on large datasets.** Leiden on the GPU
  is not exactly reproducible, and the difference grows with the number of
  cells. Two runs with the same data, config and container gave:

  | Cells | Clusters in two runs | Agreement (ARI) |
  |---|---|---|
  | 31,115 | 33 and 33 | 1.0000 |
  | 95,461 | 38 and 38 | 1.0000 |
  | 208,501 | 42 and 40 | 0.9671 |
  | 646,275 | 30 and 39 | 0.8582 |

  Below about 100,000 cells the clusters were the same. With several hundred
  thousand cells, don't treat the number of clusters as exact. If you compare
  conditions, take them from one clustering rather than from two runs. When a
  run must be exactly reproducible, set `DR_Cluster_leiden_backend: "cpu"` in
  the config: the clustering then gives the same result every time, but takes
  about 30 times longer.
- **Changing `SCDOCK_DATA` needs a container restart.** The data folder is
  mounted into the GPU container when the container starts. If the container
  is already running, setting `SCDOCK_DATA` has no effect until you stop it:

  ```bash
  docker compose -f docker-compose.gpu.yaml down
  ```

  The next module1 run starts the container again with the new folder.

## Next

module1's two `.h5ad` outputs feed [Module 2](module2.md), and its LIANA
output (`docking_protein_list.txt`) feeds [Module 3](module3.md).
