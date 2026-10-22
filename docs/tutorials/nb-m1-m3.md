# NB_M1+M3

This example runs **module1 and module3 only**, on a public scRNA-seq dataset
of human neuroblastoma. It starts from downloading the data and ends with a
table that ranks 43 common drugs by how strongly they are predicted to bind the
candidate proteins. module0 and module2 are not run.

module1 does QC, clustering and scType annotation, then uses LIANA to compare
cell-cell communication between high-risk and low-risk tumors, which gives the
candidate proteins. module3 docks the 43 drugs against those proteins.

The numbers on this page come from one reference run. Yours can
differ slightly, see [Expected results](#expected-results).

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
`scdock2` environment. The data and the outputs go in these places, all of
which are already in `.gitignore`:

| What | Where |
|---|---|
| scRNA-seq data | `data/GSE147766/` |
| Drugs | `data/drugs/sdf43/` |
| Outputs | `outputs/Neuroblastoma_M1andM3/` |

`data/` is also the folder that the module1 GPU container mounts by default, so
the data has to be there for the container to read it.

## Step 1: Download the scRNA-seq data and convert it

GEO provides a single `GSE147766_RAW.tar` file (about 147 MB). It holds one
`GSM*_NB*.count.csv.gz` file per sample, a count table with genes as rows and
cells as columns. module1's `multi10x` format expects one folder per sample,
each with `barcodes.tsv.gz`, `features.tsv.gz` and `matrix.mtx.gz`, so the files
have to be converted first.

```bash
mkdir -p data/GSE147766/geo_raw
wget -O data/GSE147766/GSE147766_RAW.tar \
    https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147766/suppl/GSE147766_RAW.tar
tar -xf data/GSE147766/GSE147766_RAW.tar -C data/GSE147766/geo_raw
ls data/GSE147766/geo_raw | wc -l     # 19
```

Create the conversion script, then run it:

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
groups. The values come from the characteristics of each GSM on GEO.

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

The 43 drugs are the same as in the original scDock tutorial. Their CAS numbers
are in `examples/drug_dataset/cas.txt`. This command downloads the 3D structure
(SDF) of each drug from PubChem:

```bash
python examples/drug_dataset/download_sdf.py \
    --cas examples/drug_dataset/cas.txt \
    --out data/drugs/sdf43 \
    --info data/drugs/drug_info.csv
```

The last line should be `43/43 downloaded`. It creates:

| File | What it is |
|---|---|
| `data/drugs/sdf43/<CAS>.sdf` | One file per drug. This folder is `DRUG_FOLDER` in the module3 config. |
| `data/drugs/drug_info.csv` | A `cas,cid,name` table. The docking results are named with the PubChem **CID** (for example `1983_rank1.sdf`), so use this table to get back to the drug name. |

To use your own list of drugs, see `examples/drug_dataset/README.md`.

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

Open the copies in a text editor. These are the settings for the input, which
you change if you put the data somewhere else:

| File | Setting | Value in the example | What it is |
|---|---|---|---|
| `module1_config.yaml` | `Load_QC_input_files` | `./data/GSE147766/raw10x` | The folder of your scRNA-seq data. |
| `module1_config.yaml` | `Load_QC_metadata_file` | `./data/GSE147766/meta_scdock2.csv` | The sample information CSV. |
| `module3_config.yaml` | `DRUG_FOLDER` | `./data/drugs/sdf43` | The folder of the drugs. |
| `module3_config.yaml` | `NGC_API_KEY` | empty | Leave it empty and export `NGC_API_KEY` instead. |

If you downloaded the data to the places in Step 1 and Step 2, you don't need to
change any of these. Otherwise, change the three paths. The paths are relative to the repository root. The two module1
paths have to be inside the repository, or inside the folder that `$SCDOCK_DATA`
points to, because the GPU container only mounts those two places.

You don't set the output in the configs. All the results are saved in the
`--output_dir` you give to `run_pipeline.py` in Step 4.

The example configs differ from the default ones in these settings:

| Setting | Value |
|---|---|
| `Load_QC_input_type` | `multi10x` |
| `Load_QC_species` | `human` |
| `Normalization_Scale_nVariableFeatures` | `3000` |
| `Run_Integration_run_integration` | `false` |
| `Markers_Annotation_tissue_type` | `Neuroblastoma` |
| `Run_LIANA_resource` | `consensus` |
| `Run_LIANA_multigroup`, `Run_LIANA_group_key`, `Run_LIANA_groups` | `true`, `risk`, `["Low", "High"]` |
| `Run_LIANA_comparison_type` | `directional` (keeps only the pairs that are stronger in High) |

## Step 4: Run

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
├── docking_summary.csv                  (made in Step 5)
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

scType found 13 cell types: T cell 29,594; Neuroendocrine tumor cell 17,504; NK
cell 6,148; Monocyte 4,642; B cell 4,601; Mesenchyme 4,595; Macrophage 4,310;
Endothelial cell 3,317; Unknown 3,057; Fibroblast 1,494; Schwann cell 646;
Plasmacytoid dendritic cell 437; Neuron 12.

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
- `top20_LR_multiGroup.csv`: the top-ranked pairs, with a `rank` column. The
  top 20 pairs, with duplicates removed, are these 6 ligand-receptor pairs, all
  stronger in High:

| Source to target | Ligand to receptor |
|---|---|
| Unknown to NK cell | B2M to KLRD1 |
| Schwann cell to Macrophage | VIM to CD44 |
| Endothelial cell to NK cell | LGALS1 to PTPRC |
| NK cell to Schwann cell | TGFB1 to ITGB8 |
| Endothelial cell to Schwann cell | APP to CD74 |
| NK cell to NK cell | HLA-B to KLRD1 |

`Circle_plot_Low.png` and `Circle_plot_High.png` show which cell types signal to
which, for each group. Each line is the number of significant interactions
(`magnitude_rank` < 0.05) from one cell type to another.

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

`Bubble_comparison_LowvsHigh_all.png` and `Bubble_comparison_LowvsHigh_top20.png`
are bubble plots of the Low vs High comparison, for all pairs and for the top
20. They are very wide, so they are too small to read on this page. Click a
plot to open its PDF, where you can zoom in.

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

- `docking_protein_list.csv`: the 11 proteins for module3. The columns are
  `protein`, `role` (`ligand`, `receptor` or `both`), `n_lr_pairs` and
  `lr_pairs`.
- `docking_protein_list.txt`: the same proteins, one gene name per line. This is
  the input of module3:

```text
KLRD1, APP, B2M, CD44, CD74, HLA-B, ITGB8, LGALS1, PTPRC, TGFB1, VIM
```

#### Timing

- `gpu_step_timing.json`, `pipeline_timing.json`: how long each step took.

### module3

Every protein goes through the same steps:

1. The receptor structure is downloaded from AlphaFold (into `protein/<GENE>/`).
2. All 43 drugs are docked with DiffDock (blind docking). In the reference run,
   Sitagliptin (CID 4369359) failed for every protein, and it is recorded in
   `dropout.csv`. So 42 drugs were ranked.
3. The top 20% by DiffDock confidence are kept, which is 9 of the 42, and
   written to `top20_rank1/`. The name means the top 20%, not the top 20 drugs.
4. Those 9 poses are refined with Uni-Dock around the DiffDock pose, which
   gives a binding affinity in kcal/mol.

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
- `module3_timing.txt`: how long each step took for each protein.

To collect the results into one ranked table of the drugs, see Step 5.

## Step 5: Make a drug ranking table

module3 saves its results in separate files for each protein and each drug, named
with the CID. This script collects them into one table and adds the drug names:

:::{dropdown} Show the summary script
```bash
cat > data/drugs/summarize_docking.py <<'EOF'
"""Collect module3's per-protein docking results into one table, sorted by Uni-Dock affinity."""
import csv
import glob
import os
import re
import sys

module3_dir, drugs_csv, out_csv = sys.argv[1], sys.argv[2], sys.argv[3]

drugs = {row["cid"]: row for row in csv.DictReader(open(drugs_csv))}

rows = []
for gene_dir in sorted(glob.glob(os.path.join(module3_dir, "unidock_results", "*"))):
    gene = os.path.basename(gene_dir)

    # DiffDock rank / confidence of the ligands that were passed on to Uni-Dock
    selected = os.path.join(module3_dir, "diffdock_results", gene, "top20_rank1", "selected_ligands.csv")
    diffdock = {row["ligand_id"]: row for row in csv.DictReader(open(selected))} if os.path.exists(selected) else {}

    for score_file in sorted(glob.glob(os.path.join(gene_dir, "local_refined", "*_score.txt"))):
        cid = os.path.basename(score_file).split("_")[0]  # 1983_rank1_score.txt -> 1983
        # one line per pose: affinity(kcal/mol)[0]=-4.73907 -- keep the best (most negative)
        values = [float(v) for v in re.findall(r"=\s*(-?[\d.]+)", open(score_file).read())]
        if not values:
            continue
        drug = drugs.get(cid, {})
        dd = diffdock.get(cid, {})
        rows.append({
            "gene": gene,
            "cid": cid,
            "cas": drug.get("cas", ""),
            "drug": drug.get("name", ""),
            "diffdock_rank": dd.get("rank", ""),
            "diffdock_confidence": dd.get("confidence", ""),
            "unidock_affinity_kcal_mol": min(values),
        })

rows.sort(key=lambda r: r["unidock_affinity_kcal_mol"])
with open(out_csv, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    writer.writeheader()
    writer.writerows(rows)

print(f"{len(rows)} protein-drug pairs -> {out_csv}")
print("Top 10 (most negative affinity = strongest predicted binding):")
for r in rows[:10]:
    print(f"  {r['gene']:<8} {r['drug']:<22} {r['unidock_affinity_kcal_mol']:>8.2f} kcal/mol")
EOF
```
:::

```bash
python data/drugs/summarize_docking.py \
    outputs/Neuroblastoma_M1andM3/module3 \
    data/drugs/drug_info.csv \
    outputs/Neuroblastoma_M1andM3/docking_summary.csv
```

Each row of `docking_summary.csv` is one protein and one drug:

| Column | Meaning |
|---|---|
| `gene` | The protein (gene name) |
| `cid`, `cas`, `drug` | The PubChem CID, the CAS number and the name of the drug |
| `diffdock_rank` | The rank of this drug for this protein in DiffDock (1 is the highest confidence) |
| `diffdock_confidence` | DiffDock's confidence in the pose. A higher value (closer to 0 or positive) is more reliable. |
| `unidock_affinity_kcal_mol` | The binding affinity estimated by Uni-Dock. **The more negative, the stronger the predicted binding.** |

The table is sorted by `unidock_affinity_kcal_mol` from low to high. Look first at
the combinations with a more negative affinity and a high DiffDock rank. These are
only computational predictions, and they need experimental validation.

The reference run gives 99 rows (11 proteins x 9 drugs). The top 10:

| gene | drug | affinity (kcal/mol) |
|---|---|---|
| TGFB1 | Atorvastatin | -7.38 |
| TGFB1 | Prednisolone | -7.36 |
| TGFB1 | Citalopram | -7.30 |
| APP | Sertraline | -7.05 |
| CD44 | Alprazolam | -7.02 |
| APP | Propranolol | -6.36 |
| PTPRC | Hydrochlorothiazide | -6.36 |
| CD44 | Diazepam | -6.34 |
| CD74 | Diazepam | -6.31 |
| TGFB1 | Salbutamol | -6.30 |

## Change the config for your own data

To run your own data, edit the copies you made in Step 3 (or make new copies)
and pass them to `--module1_config` and `--module3_config` in Step 4. The
settings you will most likely change are:

**module1**

| Setting | What to change |
|---|---|
| `Load_QC_input_files` and `Load_QC_input_type` | Point to your data and choose the format (`h5ad`, `10x`, `multi10x`, `h5` or `txt`). See [What you need](module1.md#what-you-need). |
| `Load_QC_metadata_file` | A CSV with your sample information. Its first column is the sample name, and the other columns, for example `risk`, are added to every cell of that sample. Leave it `null` if you have none. |
| `Load_QC_species` | `human` or `mouse`. |
| `Markers_Annotation_tissue_type` | The tissue for cell-type annotation. It has to match a `tissueType` in the marker database, or one you add yourself. See [Use your own database](module1.md#use-your-own-database). |
| `Run_LIANA_resource` | `consensus` for human, `mouseconsensus` for mouse. It has to match `Load_QC_species`. |
| `Run_LIANA_group_key` and `Run_LIANA_groups` | The metadata column with your conditions, and the two values to compare, for example `risk` and `["Low", "High"]`. To skip the comparison and run LIANA over all cells, set `Run_LIANA_multigroup` to `false`. |
| `Run_LIANA_comparison_type` | `directional` keeps only the pairs that are stronger in the second group. `absolute` keeps both directions. |
| `Run_LIANA_multigroup_top_n` | How many top pairs to keep. This also decides how many proteins go to module3. |
| `Load_QC_min_features`, `Load_QC_min_cells`, `Load_QC_max_mito` | The QC thresholds. |
| `DR_Cluster_resolution`, `DR_Cluster_dims` | Clustering resolution and the number of principal components. |

**module3**

| Setting | What to change |
|---|---|
| `DRUG_FOLDER` | The folder of your drugs, one `.sdf` file per drug. |
| `NGC_API_KEY` | Leave it empty and export `NGC_API_KEY` instead. |
| `PROJECT_FOLDER` | Leave it empty when module1 runs in the same command. |

See the [Configuration Reference](../configuration.md) for more settings.

## Next

To run all four modules, from fastq files to docking, see
[Forebrain_M0toM3](forebrain-m0-m3.md).
