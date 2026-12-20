# Neuroblastoma drug discovery (M1+M3)

This example runs **module1 and module3 only**, on a public scRNA-seq dataset
of human neuroblastoma (see [References](../references.md#example-datasets)).
It starts from downloading the data and ends with a table that ranks 43 common
drugs by how strongly they are predicted to bind the candidate proteins.
module0 and module2 are not run.

module1 does QC, clustering and scType annotation, then uses LIANA to compare
cell-cell communication between high-risk and low-risk tumors, which gives the
candidate proteins. module3 docks the 43 drugs against those proteins.

## The data

| Item | Content |
|---|---|
| GEO | [GSE147766](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147766), *The immune cell atlas of human neuroblastoma* |
| Species and platform | Human, 10x Genomics (GPL18573) |
| Samples | 19 tumor samples (NB01 to NB37), 86,280 cells in total |
| Groups | `risk`: High 13, Low 5, Intermediate 1. LIANA only compares Low with High. |

## Before you start

Finish the [Installation](../getting-started/installation.md) first: clone the
repository, create the `scdock2` environment, set up the module1 GPU
requirements (Docker, the NVIDIA Container Toolkit) and get an
[NGC API key](../getting-started/installation.md#the-ngc-api-key-module3-needs)
for module3. You also need about 1 GB of disk space for the raw data and its
conversion, and about 3.5 GB for the output `.h5ad` files.

Then activate the environment and go to the repository root:

```bash
conda activate scdock2
cd scDock2
```

Run every command below from the repository root, `scDock2/`, because the paths
in the config files are relative to it. The conversion scripts also use the
`scdock2` environment. The data and the outputs go in these places:

| What | Where |
|---|---|
| scRNA-seq data | `data/GSE147766/` |
| Drugs | `data/drugs/sdf43/` |
| Outputs | `outputs/Neuroblastoma_M1andM3/` |

## Step 1: Download the scRNA-seq data and convert it

GEO provides a single `GSE147766_RAW.tar` file (about 147 MB). It holds one
`GSM*_NB*.count.csv.gz` file per sample, a count table with genes as rows and
cells as columns. module1 can't read this format directly, so we convert each
sample to the 10x format and use `Load_QC_input_type: "multi10x"`, which
expects one folder per sample with `barcodes.tsv.gz`, `features.tsv.gz` and
`matrix.mtx.gz`.

Save the data inside the repository, as the commands below do (in
`data/GSE147766/`). module1 runs in a GPU container that can only see files
inside the repository, so it can't read data from somewhere else, such as your
Desktop. (To keep the data elsewhere, set the environment variable
`SCDOCK_DATA` to that folder. If the GPU container is already running, stop
it first, see
[Changing `SCDOCK_DATA` needs a container restart](module1.md#things-worth-knowing).)

```bash
mkdir -p data/GSE147766/geo_raw
wget -O data/GSE147766/GSE147766_RAW.tar \
    https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147766/suppl/GSE147766_RAW.tar
tar -xf data/GSE147766/GSE147766_RAW.tar -C data/GSE147766/geo_raw
ls data/GSE147766/geo_raw | wc -l     # 19
```

Run the following command in your terminal to create the conversion script.
Then, execute the script using the next command.

:::{dropdown} Show the conversion script
```bash
cat > data/GSE147766/csv_to_10x.py <<'EOF'
"""Convert GSE147766 per-sample count CSVs (genes x cells) into a multi10x tree."""
import glob
import gzip
import os
import sys

import pandas as pd
import scipy.io
import scipy.sparse

src, dst = sys.argv[1], sys.argv[2]

for path in sorted(glob.glob(os.path.join(src, "GSM*_NB*.count.csv.gz"))):
    sample = os.path.basename(path).split("_")[1].split(".")[0]  # GSM4445608_NB01.count.csv.gz -> NB01
    out = os.path.join(dst, sample)
    os.makedirs(out, exist_ok=True)

    df = pd.read_csv(path, index_col=0)  # rows = genes, columns = cell barcodes
    mat = scipy.sparse.csr_matrix(df.values.astype("int32"))

    with gzip.open(os.path.join(out, "matrix.mtx.gz"), "wb") as f:
        scipy.io.mmwrite(f, mat, field="integer")
    with gzip.open(os.path.join(out, "features.tsv.gz"), "wt") as f:
        for gene in df.index:
            f.write(f"{gene}\t{gene}\tGene Expression\n")
    with gzip.open(os.path.join(out, "barcodes.tsv.gz"), "wt") as f:
        f.write("\n".join(df.columns) + "\n")

    print(f"{sample}: {df.shape[0]} genes x {df.shape[1]} cells")
EOF
```
:::

```bash
python data/GSE147766/csv_to_10x.py data/GSE147766/geo_raw data/GSE147766/raw10x
```

It prints 19 lines. NB01 to NB26 have 33,868 genes, NB34 and NB37 have 32,966
genes, and the cell counts add up to 86,280.

Next, create the sample information file. Its first column, `sample`, has to
match the folder names in `raw10x/`. module1 uses it to add the other columns to
every cell of that sample. `risk` is the column that LIANA uses to compare the
groups. The values come from the characteristics of each GSM on GEO. Run the
following command in your terminal to create the file.

:::{dropdown} Show the sample information file
```bash
cat > data/GSE147766/meta_scdock2.csv <<'EOF'
sample,gsm,age,risk,tumor_type
NB01,GSM4445608,4,Low,Primary
NB02,GSM4445609,18,Low,Primary
NB09,GSM4445610,82,High,Recurrence
NB11,GSM4445611,138,High,Recurrence
NB12,GSM4445612,101,High,Primary
NB13,GSM4445613,48,High,Recurrence
NB15,GSM4445614,76,High,Primary
NB16,GSM4445615,23,High,Primary
NB17,GSM4445616,63,High,Primary
NB18,GSM4445617,111,High,Primary
NB19,GSM4445618,6,Low,Primary
NB20,GSM4445619,83,High,Primary
NB21,GSM4445620,93,High,Primary
NB22,GSM4445621,33,High,Primary
NB23,GSM4445622,7,Intermediate,Primary
NB24,GSM4445623,128,High,Primary
NB26,GSM4445624,4,Low,Primary
NB34,GSM6058205,100,High,Recurrence
NB37,GSM6058206,60,Low,Primary
EOF
```
:::

After the conversion, `geo_raw/` and `GSE147766_RAW.tar` are no longer needed
and can be deleted.

## Step 2: Download the 43 drugs

The CAS numbers of the 43 drugs are in `examples/drug_dataset/cas.txt`. This command downloads the 3D structure
(SDF) of each drug from PubChem:

```bash
python examples/drug_dataset/download_sdf.py \
    --cas examples/drug_dataset/cas.txt \
    --out data/drugs/sdf43 \
    --info data/drugs/sdf43/drug_info.csv
```

The last line should be `43/43 downloaded`. It creates:

| File | What it is |
|---|---|
| `data/drugs/sdf43/<CAS>.sdf` | One file per drug. This folder is `DRUG_FOLDER` in the module3 config. |
| `data/drugs/sdf43/drug_info.csv` | A `cas,cid,name` table, saved in the drug folder. The docking results are named with the PubChem **CID** (for example `1983_rank1.sdf`), and module3 reads this table to put the drug names into its ranking tables. |

You can save the drugs anywhere, not only inside the repository. Unlike the
module1 data, they are read by module3 directly, not through a container. Just
set `DRUG_FOLDER` in the module3 config to the folder (Step 3).

The 43 drugs are only the example. The repository also has the full
FDA-approved drug list (`examples/drug_dataset/fda_20261110/fda.txt`, 1862 CAS
numbers). Only the drugs that have a 3D structure in PubChem are kept once
you download it. To use it, or your own list, see
[The drug list](module3.md#the-drug-list).

## Step 3: Copy and edit the configs

The settings for this example are already prepared in
[`examples/Neuroblastoma_M1andM3/config/`](https://github.com/jhlabtw/scDock2/tree/main/examples/Neuroblastoma_M1andM3/config),
which you got when you cloned the repository. Copy the two files and edit the
copies, so that the originals stay unchanged. You can also change any other
parameter in the copies, see the [Configuration Reference](../configuration.md):

```bash
mkdir -p my_configs/NB
cp examples/Neuroblastoma_M1andM3/config/module1_config.yaml my_configs/NB/
cp examples/Neuroblastoma_M1andM3/config/module3_config.yaml my_configs/NB/
```

Open the copies in a text editor. The table lists the settings that point to
your files. They already match where Step 1 and Step 2 save the data, so you
only change them if you saved the files somewhere else or use your own data:

| File | Setting | Value in the example | What to put |
|---|---|---|---|
| `module1_config.yaml` | `Load_QC_input_files` | `./data/GSE147766/raw10x` | The path to the folder of your scRNA-seq data. |
| `module1_config.yaml` | `Load_QC_metadata_file` | `./data/GSE147766/meta_scdock2.csv` | The path to the sample information CSV file. |
| `module3_config.yaml` | `DRUG_FOLDER` | `./data/drugs/sdf43` | The path to the folder of your drugs (`.sdf` files). |
| `module3_config.yaml` | `NGC_API_KEY` | empty | Leave it empty and export `NGC_API_KEY` instead. |

The paths are relative to the repository root, and the two module1 paths have
to stay inside the repository (see Step 1).

You don't set the output in the configs. All the results are saved in the
`--output_dir` you give to `run_pipeline.py` in Step 4.

The example configs differ from the default ones in these settings:

| Setting | Value |
|---|---|
| `Load_QC_species` | `human` |
| `Markers_Annotation_tissue_type` | `Neuroblastoma` |
| `Run_LIANA_resource` | `consensus` |
| `Run_LIANA_multigroup` | `true`, to compare two groups (it is `false` in the default config) |
| `Run_LIANA_group_key` | `risk`, the column of the sample information CSV that holds the group of each sample. The default is `group`, so if your column has another name, like `risk` here, set this to that name |
| `Run_LIANA_groups` | `["Low", "High"]`, the two groups to compare. The first is the baseline and the second is the group being tested. The default `Run_LIANA_comparison_type` is `directional`, which keeps only the pairs that are stronger in the second group, High |

The other settings keep their defaults. See the
[Configuration Reference](../configuration.md) for everything else you can
change.

## Step 4: Run

Replace `<your key>` with your own NGC API key before you run these commands.

```bash
export NGC_API_KEY=<your key>

python scripts/run_pipeline.py \
    --module 1,3 \
    --module1_config my_configs/NB/module1_config.yaml \
    --module3_config my_configs/NB/module3_config.yaml \
    --output_dir outputs/Neuroblastoma_M1andM3
```

`--output_dir` is where you set the output folder for the whole run. All the
results of module1 and module3 are saved in it, so you don't set the output in
the configs. To save them somewhere else, change it here.

Run times in the reference run:

| Step | Time |
|---|---|
| module1 | 1 min 31 s |
| module3 (11 proteins x 43 drugs) | 18 min 7 s |
| Total | 19 min 38 s |

The first time you run module1, add about 5 minutes for the GPU container to
install its packages.

## Expected results

These are the results of the reference run. Your numbers may differ a little:
Leiden clustering on the GPU and DiffDock both have some randomness, so the
number of clusters, the number of cells in each cell type, the chosen proteins
and the drug ranking can all vary slightly. The numbers before and after QC do
not vary, so they should be exactly the same, and you can use them to check that
you prepared the data correctly.

Everything is under `outputs/Neuroblastoma_M1andM3/`:

```text
outputs/Neuroblastoma_M1andM3/
├── module1_processed.h5ad
├── module1_processed_hvg.h5ad
├── module1_processed_gpu_extras/        (all the other module1 files)
├── module3/                             (all the module3 files)
└── pipeline_timing.txt
```

### module1

module1 writes two `.h5ad` files and a folder, `module1_processed_gpu_extras/`,
with everything else. The files below are listed in the order the analysis
runs.

#### The processed data

The two `.h5ad` files hold the same clusters, cell types and UMAP. They differ
in what `.X` holds.

- `module1_processed.h5ad` (about 0.8 GB): `.X` is the raw counts of all genes.
  `.obs` has `cell_type`, `leiden`, `risk` and the other columns. This is the
  file module2 reads.
- `module1_processed_hvg.h5ad` (about 1.9 GB): log-normalized, highly variable
  genes only, scaled. PCA and UMAP are already computed.

In `module1_processed_gpu_extras/`:

- `adata_annotated_sctype.h5ad`: the same as `module1_processed_hvg.h5ad`.
- `adata_raw_counts_full.h5ad`: the raw counts of all genes after QC, before the
  highly variable genes were selected.
- `obs_annotated.csv.gz`: one row per cell (80,357 rows). The columns are
  `sample`, `n_counts`, `n_genes`, `n_genes_by_counts`, `total_counts`,
  `total_counts_mt`, `pct_counts_mt`, the sample information (`gsm`, `age`,
  `risk`, `tumor_type`), `leiden`, `cell_type`, and the UMAP coordinates
  `umap_1` and `umap_2`.
- `config_resolved.yaml`: the module1 settings that were actually used,
  including the defaults.

#### Quality control

Before and after QC there are 86,280 and 80,357 cells, and 33,868 and 25,130
genes.

`qc_violin_preQC.png` shows the genes per cell, the total counts per cell and
the percentage of mitochondrial counts of each sample before filtering.
`qc_violin_postQC.png` shows the same after filtering.

:::{figure} ../_static/nb_m1_m3/qc_violin_preQC.png
:alt: QC metrics per sample before filtering
:width: 100%

`qc_violin_preQC.png`
:::

:::{figure} ../_static/nb_m1_m3/qc_violin_postQC.png
:alt: QC metrics per sample after filtering
:width: 100%

`qc_violin_postQC.png`
:::

#### Dimensionality reduction and clustering

module1 uses 50 principal components and Leiden clustering with resolution 1.0,
which gives 47 clusters.

`ElbowPlot.png` shows the variance of each principal component. The red line is
the 50 components that were used, and the dashed line is where the scree elbow
would have picked (PC 7). `ElbowPlot_cumvar.png` shows the cumulative variance:
the 50 components hold 30.0% of it, and the first 7 hold 19.2%. The `.pdf` files
with the same names hold the same plots.

The number of components was set to 50 in the config, but module1 still draws
the elbow plots, so you can see where the elbow would have been. This is
normal.

:::{figure} ../_static/nb_m1_m3/ElbowPlot.png
:alt: Elbow plot of the PCA
:width: 70%

`ElbowPlot.png`
:::

:::{figure} ../_static/nb_m1_m3/ElbowPlot_cumvar.png
:alt: Cumulative variance of the PCA
:width: 70%

`ElbowPlot_cumvar.png`
:::

`umap_clusters.png` and `umap_samples.png` show the UMAP coloured by cluster and
by sample.

:::{figure} ../_static/nb_m1_m3/umap_clusters.png
:alt: UMAP coloured by cluster
:width: 70%

`umap_clusters.png`
:::

:::{figure} ../_static/nb_m1_m3/umap_samples.png
:alt: UMAP coloured by sample
:width: 70%

`umap_samples.png`
:::

#### Cell type annotation

- `markers.csv`: the marker genes of each cluster, one row per gene and
  cluster. The columns are `group` (the cluster), `names` (the gene), `scores`,
  `logfoldchanges`, `pvals`, `pvals_adj`, `pct_nz_group`, `pct_nz_reference` and
  `names_upper`.
- `sctype_scores.csv`: the scType score of every cluster for every candidate
  cell type (columns `cluster`, `cellName`, `score`). The highest score gives
  the label.

scType found 12 cell types, and 3,057 cells are labelled Unknown.

:::{figure} ../_static/nb_m1_m3/umap_celltype_sctype.png
:alt: UMAP coloured by cell type
:width: 90%

`umap_celltype_sctype.png`: the UMAP coloured by the cell type that scType
assigned.
:::

#### Cell-cell communication

LIANA compares Low with High, using 77,733 cells and 12 cell types. Sample NB23
is Intermediate, so it is left out.

- `liana_res_Low.csv`, `liana_res_High.csv`: the LIANA results of each group,
  one row per ligand-receptor pair between two cell types. `magnitude_rank` and
  `specificity_rank` are LIANA's rank scores, where a smaller value is
  stronger.
- `multiGroup_significant_LR.csv`: the comparison of Low and High. It has the
  rank scores of both groups, `mag_diff` (the difference between them) and
  `higher_group` (the group where the pair is stronger).

`Circle_plot_Low.png` and `Circle_plot_High.png` show which cell types signal to
which, one plot for each group. How to read them:

- **Circles and arrows.** Each circle is a cell type. An arrow goes from the
  sender cell type to the receiver cell type.
- **What an arrow means.** Its thickness and colour is the **number** of
  significant ligand-receptor interactions from that sender to that receiver,
  counted in that group alone. An interaction is significant when its
  `magnitude_rank` is below `Run_LIANA_magnitude_threshold` (0.05 by default,
  and you can change it). It counts interactions, it does not show how strong
  they are.
- **Not every arrow is drawn.** A missing arrow does not mean there is no
  interaction. See `Run_LIANA_circle_min_edge` in the
  [Configuration Reference](../configuration.md#module1).
- **The two plots can be compared directly.** They use the same cutoff and the
  same colour scale.

:::{figure} ../_static/nb_m1_m3/Circle_plot_Low.png
:alt: Cell-cell communication network of the Low group
:width: 80%

`Circle_plot_Low.png`
:::

:::{figure} ../_static/nb_m1_m3/Circle_plot_High.png
:alt: Cell-cell communication network of the High group
:width: 80%

`Circle_plot_High.png`
:::

module1 writes three bubble plots of the Low vs High comparison. All three put
the ligand-receptor pair on the y axis and the sender-receiver cell-pair on the
x axis, split into a Low and a High column so the two groups sit side by side.
Dot colour is the strength of the interaction and dot size its specificity.

`Bubble_comparison_LowvsHigh_top20_narrow.png` is the one to read first. It is
the top 20 rows of `top20_LR_multiGroup.csv`, drawn over just the cell-pairs
those rows were selected at. Note that neither axis comes out at exactly 20:
the 20 rows share only 6 distinct ligand-receptor pairs between them (hence 6
rows) and 19 distinct cell-pairs (hence 38 columns, two per cell-pair).

:::{figure} ../_static/nb_m1_m3/Bubble_comparison_LowvsHigh_top20_narrow.png
:alt: Bubble plot of the top 20 differential pairs, selected cell-pairs only
:width: 100%
:target: ../_static/nb_m1_m3/Bubble_comparison_LowvsHigh_top20_narrow.pdf

`Bubble_comparison_LowvsHigh_top20_narrow.png`
:::

`Bubble_comparison_LowvsHigh_top20.png` is the same 6 ligand-receptor pairs,
but its x axis adds every other cell-pair where they are also significant. That
is what to open when you want to see where else an interaction fires, and it is
why the figure is 192 columns wide instead of 38.
`Bubble_comparison_LowvsHigh_all.png` drops the top-20 cut and draws every
significant pair. Both are too wide to read on this page; click a plot to open
its PDF, where you can zoom in.

:::{figure} ../_static/nb_m1_m3/Bubble_comparison_LowvsHigh_top20.png
:alt: Bubble plot of the top 20 differential pairs
:width: 100%
:target: ../_static/nb_m1_m3/Bubble_comparison_LowvsHigh_top20.pdf

`Bubble_comparison_LowvsHigh_top20.png`
:::

:::{figure} ../_static/nb_m1_m3/Bubble_comparison_LowvsHigh_all.png
:alt: Bubble plot of all differential pairs
:width: 100%
:target: ../_static/nb_m1_m3/Bubble_comparison_LowvsHigh_all.pdf

`Bubble_comparison_LowvsHigh_all.png`
:::

#### The proteins for module3

- `docking_protein_list.csv`: the 11 proteins for module3. module1 takes the
  top 20 interactions (`Run_LIANA_multigroup_top_n`). The same protein can
  appear in several of them, so each protein is listed once. The columns are
  `protein` (the gene name), `role` (`ligand`, `receptor` or `both`),
  `n_lr_pairs` and `lr_pairs` (the ligand-receptor pairs it is in):

  | protein | role | n_lr_pairs | lr_pairs |
  |---|---|---|---|
  | KLRD1 | receptor | 2 | B2M -> KLRD1; HLA-B -> KLRD1 |
  | APP | ligand | 1 | APP -> CD74 |
  | B2M | ligand | 1 | B2M -> KLRD1 |
  | CD44 | receptor | 1 | VIM -> CD44 |
  | CD74 | receptor | 1 | APP -> CD74 |
  | HLA-B | ligand | 1 | HLA-B -> KLRD1 |
  | ITGB8 | receptor | 1 | TGFB1 -> ITGB8 |
  | LGALS1 | ligand | 1 | LGALS1 -> PTPRC |
  | PTPRC | receptor | 1 | LGALS1 -> PTPRC |
  | TGFB1 | ligand | 1 | TGFB1 -> ITGB8 |
  | VIM | ligand | 1 | VIM -> CD44 |

- `docking_protein_list.txt`: the same proteins, one gene name per line. This is
  the input of module3:

```text
KLRD1, APP, B2M, CD44, CD74, HLA-B, ITGB8, LGALS1, PTPRC, TGFB1, VIM
```

#### Timing

- `gpu_step_timing.json`, `pipeline_timing.json`: how long each step took.

### module3

Every protein goes through the steps described in
[What module3 does](module3.md#what-module3-does). In the reference run:

- All the receptor structures are AlphaFold models.
- Sitagliptin (CID 4369359) failed in DiffDock for every protein and is recorded
  in `dropout.csv`, so 42 drugs were ranked.
- The top 20% of the 42 by DiffDock confidence, which is 9 drugs, were kept in
  `top20_rank1/` and refined with Uni-Dock. The name means the top 20%, not the
  top 20 drugs.

The files are in `outputs/Neuroblastoma_M1andM3/module3/`. The tree shows
protein `APP` as an example. The folders of the other 10 proteins have the same
structure.

```text
module3/
├── protein_list.txt
├── protein/
│   ├── download_summary.csv
│   └── APP/
│       ├── P05067.pdb
│       └── info.json
├── diffdock_results/
│   └── APP/
│       ├── run.log
│       ├── batch/
│       │   ├── batch_000001.json
│       │   └── batch_000002.json
│       └── top20_rank1/
│           ├── selected_ligands.csv
│           ├── dropout.csv
│           ├── ligand_index.txt
│           └── sdf/
│               └── <CID>_rank1.sdf
├── unidock_results/
│   └── APP/
│       ├── receptor/
│       │   └── P05067.pdbqt
│       ├── prepared/
│       │   └── <CID>_rank1.sdf
│       ├── paired_grids/
│       │   └── <CID>_rank1_grid.json
│       ├── paired_batch.json
│       └── local_refined/
│           ├── <CID>_rank1_out.sdf
│           └── <CID>_rank1_score.txt
├── docking_by_protein/
│   └── <GENE>.csv
└── module3_timing.txt
```

- `protein_list.txt`: copied from `docking_protein_list.txt`.
- `protein/download_summary.csv`: the UniProt ID and the source of the structure
  of each protein.
- `protein/<GENE>/`: the AlphaFold structure (for example `P05067.pdb`,
  AF-P05067-F1) and `info.json` with the UniProt ID, the structure source and
  the download link.
- `diffdock_results/<GENE>/run.log`: DiffDock's log for this protein.
- `diffdock_results/<GENE>/batch/`: DiffDock's raw output, one file per batch of
  30 drugs (`batch_000001.json` has drugs 1 to 30, `batch_000002.json` has
  drugs 31 to 43).
- `diffdock_results/<GENE>/top20_rank1/`: the drugs that were kept.
  `selected_ligands.csv` ranks them by confidence, `dropout.csv` lists the drugs
  where DiffDock failed, `ligand_index.txt` lists the selected ligands, and
  `sdf/` has their poses (9 files).
- `unidock_results/<GENE>/receptor/`: the receptor converted for Uni-Dock
  (`.pdbqt`).
- `unidock_results/<GENE>/prepared/`: the 9 ligands prepared as the input of
  Uni-Dock.
- `unidock_results/<GENE>/paired_grids/`: the search box of each ligand,
  centred on its DiffDock pose.
- `unidock_results/<GENE>/paired_batch.json`: the list that pairs each ligand
  with its search box for Uni-Dock.
- `unidock_results/<GENE>/local_refined/`: the final results.
  `<CID>_rank1_out.sdf` is the refined pose and `<CID>_rank1_score.txt` is the
  affinity (kcal/mol).
- `docking_by_protein/<GENE>.csv`: the ranking table of one protein, which is
  the file to look at. It has one row per drug and two columns, `drug` and
  `unidock_affinity_kcal_mol`, sorted from low to high. The affinity is the
  binding affinity estimated by Uni-Dock: the more negative, the stronger the
  predicted binding, so the drug at the top is the one predicted to bind that
  protein the strongest. The table has the drugs DiffDock kept for that protein
  (the top 20%), so the other drugs have no score. These are only computational
  predictions, and they need experimental validation.
- `module3_timing.txt`: how long each step took for each protein.

The reference run gives 11 tables (one for each protein) with 9 drugs each. The
top of `TGFB1.csv`:

| drug | unidock_affinity_kcal_mol |
|---|---|
| Atorvastatin | -7.38 |
| Prednisolone | -7.36 |
| Citalopram | -7.30 |
| ... | ... |

## Next

To run all four modules, from fastq files to docking, see
[Forebrain development (M0 to M3)](forebrain-m0-m3.md).
