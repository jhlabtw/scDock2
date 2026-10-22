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
- **Sample information (optional)**: a CSV file whose first column is the
  sample name and whose other columns are added to every cell of that sample,
  for example a `group` column with the condition of each sample. Set it with
  `Load_QC_metadata_file`. This is how you tell module1 which samples belong
  to which condition, so that the cell-cell communication analysis can
  compare conditions (`Run_LIANA_group_key`, which is `group` by default).
  With an `.h5ad` input, the columns can already be in `.obs`, and
  `Load_QC_sample_key` names the column that identifies the samples.
- **Docker with the compose plugin, and a GPU.** module1's analysis runs in a
  container, which `run_module1.py` starts for you. See the
  [Installation](../getting-started/installation.md#the-module1-exception-the-gpu-analysis-container)
  page. (No Docker? See [Running without Docker](#running-without-docker-hpc--slurm).)

## Step 1: Set the config

The config is optional. Without it, module1 uses its built-in defaults,
which are for **mouse kidney** data. For another dataset, change
`Load_QC_species`, `Run_LIANA_resource` and `Markers_Annotation_tissue_type`
together. The other settings you may want to change are QC thresholds,
clustering and batch correction. See the
[Configuration Reference](../configuration.md#module1).

## Step 2: Run module1

```bash
python scripts/module1/run_module1.py -i module0_raw.h5ad -o module1_processed.h5ad \
    --output-hvg module1_processed_hvg.h5ad \
    --config configs/module1_config.yaml
```

- `-i`: the **input** file, here module0's output.
- `-o`: the **output** file, where module1 saves its main result. Choose any
  name and location you like.
- `--output-hvg`: where module1 saves its second `.h5ad` file. If you leave it
  out, it is saved next to `-o`, with `_hvg` added to the name.
- `--config`: the config file from Step 1.

`-i` is optional: leave it out (for example when running module1 standalone,
or as the first module in `run_pipeline.py`'s `--module` selection) and
`Load_QC_input_files` and `Load_QC_input_type` are read from `--config`
instead. `Load_QC_input_type` must then be set to one of `h5ad`, `10x`,
`multi10x`, `h5` or `txt`.

## What module1 does

`run_module1.py` is a wrapper: it starts the GPU container, hands the data and
config to the container, and copies the results back. The analysis itself is
done by `scDock2_gpu.py` inside the container, in six stages. The log prints
`[1/6]` to `[6/6]` as it goes.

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
   [Use your own database](#use-your-own-database).
6. **Cell-cell communication.** Uses LIANA to find significant
   ligand-receptor pairs between cell types, either over all cells or by
   comparing two conditions. The top-ranked pairs give
   `docking_protein_list.txt`, **which is where module3's target proteins
   come from.**

## Use your own database

module1 annotates cell types with the scType method, using the marker
database `scripts/module1/sctype_marker_db.xlsx`. You can add your own tissue,
cell types and markers to it.

**What is in the database now.** It has 741 cell types for 36 tissues. The
`source` column of each row says where it came from:

| Source | Tissues |
|---|---|
| [scMayoMap](https://github.com/chloelulu/scMayoMap) (most of the database) | 28 tissues, such as `kidney`, `brain`, `blood`, `lung`, `liver`, `heart` and `skin` |
| ScTypeDB | `Adrenal`, `Hippocampus`, `Immune system`, `Intestine` |
| scDock (added by us) | `Neuroblastoma`, `breast cancer` |
| Published studies | `fetal brain` (Braun 2023), `LUAD_paper` (Kim 2020) |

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
module1_processed.h5ad             ← the path you gave with -o
module1_processed_hvg.h5ad         ← the path you gave with --output-hvg
module1_processed_gpu_extras/      ← a folder next to -o, with everything else
├── qc_violin_preQC.png            figures
├── qc_violin_postQC.png
├── ElbowPlot.pdf
├── umap_clusters.png
├── umap_samples.png
├── umap_celltype_sctype.png
├── markers.csv                    marker genes and annotation
├── sctype_scores.csv
├── obs_annotated.csv.gz
├── liana_results.csv              cell-cell communication
├── singleGroup_significant_LR.csv
├── top<N>_LR_singleGroup.csv
├── Bubble_*.pdf                   bubble plots, circle plots and heatmap
├── Circle_plot_*.pdf
├── Signaling_strength_heatmap.pdf
├── docking_protein_list.csv       the proteins for module3
└── docking_protein_list.txt
```

- The two `.h5ad` files are the processed scRNA-seq data. They differ in what
  `.X` holds, see [Things worth knowing](#things-worth-knowing). Keep
  `Output_save_h5ad` at its default `true`, or module1 stops with an error.
- When you compare two conditions, `liana_res_<group>.csv` and
  `multiGroup_significant_LR.csv` replace the `singleGroup` files.

For where these sit in a full pipeline run, see the
[Output Layout](../getting-started/quick-start.md#output-layout).

## Things worth knowing

- **The GPU container keeps running after module1 finishes.** It sits idle
  between runs, which lets the next run skip the roughly five minute package
  install, even when you switch to a different dataset (each run is a fresh
  process, so nothing from a previous run carries over). See
  [Installation](../getting-started/installation.md#the-module1-exception-the-gpu-analysis-container)
  for how to shut it down.
- **Why two `.h5ad` files?** The container's own output is the
  log-normalized one (`--output-hvg`). To make `-o`, `run_module1.py` takes
  the full-gene shape from `adata.raw` and puts the original raw counts back
  into `.X`, because module2 runs its own normalization and can't take
  already-processed values.

## Running without Docker (HPC / Slurm)

On a host with no `docker` CLI (for example a Slurm + Pyxis job), install the
GPU stack from `docker-compose.gpu.yaml` into a conda env ahead of time, then
point module1 at it:

```bash
export SCDOCK_MODULE1_CONDA_ENV=<env name>
```

`run_module1.py` then skips Docker and runs `scDock2_gpu.py` with
`conda run -n <env name>`, using the host paths as they are. Inputs, outputs
and the result files stay the same.

## Next

module1's two `.h5ad` outputs feed [Module 2](module2.md), and its LIANA
output (`docking_protein_list.txt`) feeds [Module 3](module3.md).
