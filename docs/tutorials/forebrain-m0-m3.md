# Forebrain development (M0 to M3)

This example runs **all four modules**, from raw fastq files to docking, on a
public human embryo forebrain dataset (see
[References](../references.md#example-datasets)). In this example:

- **module0** quantifies the fastq files with kb-python and produces both
  mature (spliced) and nascent (unspliced) counts.
- **module1** does QC, clustering and scType annotation, then uses LIANA to
  find the candidate proteins.
- **module2** builds a GRN, runs RegVelo and finds the key TFs.
- **module3** docks 43 drugs against the candidate proteins.

To run only module1 and module3 from a count matrix, see
[Neuroblastoma drug discovery (M1+M3)](nb-m1-m3.md).

## The data

| Item | Content |
|---|---|
| Source | SRA [PRJNA429950](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA429950) (SRP129388), *Single cell RNA-seq of human 10 week embryo forebrain tissue* |
| Samples | SRR6470906 and SRR6470907, forebrain tissue from the same 10-week embryo |
| Species and platform | Human, 10x Genomics v2, Illumina HiSeq 2500 |

This is the human forebrain dataset used in the velocyto (RNA velocity) paper
and in the kb-python tutorial. The cells are differentiating, which makes it a
good fit for module2's RegVelo.

## Before you start

Finish the [Installation](../getting-started/installation.md) first: clone the
repository, create the `scdock2` environment, set up the module1 GPU
requirements (Docker, the NVIDIA Container Toolkit) and get an
[NGC API key](../getting-started/installation.md#the-ngc-api-key-module3-needs)
for module3.

This example also needs a lot of disk space and memory:

| What | How much |
|---|---|
| The reference archive | About 15 GB |
| The GRN files for module2 | About 0.7 GB |
| `kb count` output | About 33 GB for the two samples |
| The final `.h5ad` files | About 3 GB |
| Memory | 64 GB for `kb count` (`kb_count.memory` in the module0 config) |

Then activate the environment and go to the repository root:

```bash
conda activate scdock2
cd scDock2
```

Run every command below from the repository root, `scDock2/`, because the paths
in the config files are relative to it. The data and the outputs go in these
places:

| What | Where |
|---|---|
| Reference | `data/reference/10x_arc_grch38_2020_a_2_0_0/` |
| fastq files | `data/forebrain/fastq/` |
| GRN files | `data/scenic/` |
| Drugs | `data/drugs/sdf43/` |
| Outputs | `outputs/Forebrain_M0toM3/` |

## Step 1: Download the reference (module0)

The reference is the 10x Cell Ranger ARC GRCh38-2020-A. module0 only needs the
genome FASTA and the GTF. The other index files are built by `kb ref` the first
time you run module0.

```bash
mkdir -p data/reference && cd data/reference
wget https://cf.10xgenomics.com/supp/cell-atac/refdata-cellranger-arc-GRCh38-2020-A-2.0.0.tar.gz
tar zxvf refdata-cellranger-arc-GRCh38-2020-A-2.0.0.tar.gz
mkdir 10x_arc_grch38_2020_a_2_0_0
cp refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa 10x_arc_grch38_2020_a_2_0_0/
cp refdata-cellranger-arc-GRCh38-2020-A-2.0.0/genes/genes.gtf.gz 10x_arc_grch38_2020_a_2_0_0/
gunzip 10x_arc_grch38_2020_a_2_0_0/genes.gtf.gz
cd -
```

Building the index with `kb ref --workflow nac` takes several hours, but you
only do it once. Afterwards the folder also holds `nac_index.idx`, `t2g.txt`,
`cdna.fa`, `nascent.fa`, `t2c_cdna.txt` and `t2c_nascent.txt`. Later runs skip
`kb ref` because the config has `skip_if_index_exists: true`.

## Step 2: Download the fastq files (module0)

There are two samples with two lanes each, so 8 fastq files in total. They are
hosted on Caltech Box (the links used by the kb-python tutorial), with an md5
checksum file:

```bash
mkdir -p data/forebrain/fastq && cd data/forebrain/fastq
wget https://caltech.box.com/shared/static/8w79k2ydhqigkb4cfhosc6k32zycizdq.txt -O checksums.txt
# SRR6470906
wget https://caltech.box.com/shared/static/nvzqphhklk1yx938l6omursw7sr68y43.gz -O SRR6470906_S1_L001_R1_001.fastq.gz
wget https://caltech.box.com/shared/static/63fh2xa5t82x7s74rqa0e2u2ur59y5ox.gz -O SRR6470906_S1_L001_R2_001.fastq.gz
wget https://caltech.box.com/shared/static/zqi3durukillaw1pbns1kd1lowyfg5qk.gz -O SRR6470906_S1_L002_R1_001.fastq.gz
wget https://caltech.box.com/shared/static/i56qojfz41ns1kw9z86sla0vawsch96t.gz -O SRR6470906_S1_L002_R2_001.fastq.gz
# SRR6470907
wget https://caltech.box.com/shared/static/vrditbbk38tw3f61fwpg504vcc5x09ci.gz -O SRR6470907_S1_L001_R1_001.fastq.gz
wget https://caltech.box.com/shared/static/8ud3otwztjeqlmjctbu1fw7hg3k56ejr.gz -O SRR6470907_S1_L001_R2_001.fastq.gz
wget https://caltech.box.com/shared/static/ln14jjd4tz3hvgxf8zj2kmokof7f1nrf.gz -O SRR6470907_S1_L002_R1_001.fastq.gz
wget https://caltech.box.com/shared/static/o5bwf9u2g7egi02by3e3hbvov8fgwbb3.gz -O SRR6470907_S1_L002_R2_001.fastq.gz
md5sum -c checksums.txt     # all 8 should say OK
cd -
```

## Step 3: Download the GRN files (module2)

module2's first step infers the gene regulatory network (GRN) with flashSCENIC.
It needs three kinds of human (hg38) files, which match `tf_list_path`,
`feathers_path` and `motif_path` in the module2 config:

| File | What it is | Size |
|---|---|---|
| `allTFs_hg38.txt` | The list of human transcription factors (TFs), 1,797 genes. It is already in the repository (`examples/scenic_dataset/`). | About 10 KB |
| `hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather` | A cisTarget ranking database: the rank of every motif for every gene, within 500 bp upstream to 100 bp downstream of the transcription start site. | About 313 MB |
| `hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather` | The same database for 10 kb upstream and downstream. | About 311 MB |
| `motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl` | The annotation that tells which TFs each motif belongs to. | About 99 MB |

The two `.feather` files are the same version, and you need both. The files come
from the [Aerts lab](https://resources.aertslab.org/cistarget/). For the mouse
version, see [Installation](../getting-started/installation.md#files-module2-needs-for-grn-inference).

Create the folders and copy the TF list:

```bash
mkdir -p data/scenic/human
cp examples/scenic_dataset/allTFs_hg38.txt data/scenic/
```

Download the two `.feather` files with their checksum files, and check them:

```bash
cd data/scenic/human
BASE=https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based

wget $BASE/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
wget $BASE/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt
wget $BASE/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
wget $BASE/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt

sha1sum -c hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt
sha1sum -c hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt
```

Both checks should print `OK`. If one says `FAILED`, the download is incomplete:
delete that `.feather` file and download it again.

Download the motif annotation, then return to the repository root:

```bash
wget https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl
cd -
```

When you finish, `data/scenic/` should look like this:

```text
data/scenic/
├── allTFs_hg38.txt
└── human/
    ├── hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
    ├── hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt
    ├── hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
    ├── hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt
    └── motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl
```

You only need to download these files once. You can reuse them for any other
human dataset.

## Step 4: Download the 43 drugs (module3)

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
| `data/drugs/sdf43/drug_info.csv` | A `cas,cid,name` table, saved in the drug folder. The docking results are named with the PubChem **CID**, and module3 reads this table to put the drug names into its ranking tables. |

You can save the drugs anywhere, not only inside the repository. module3 reads
them directly, not through a container. Just set `DRUG_FOLDER` in the module3
config to the folder (Step 5).

The 43 drugs are only the example. The repository also has the full
FDA-approved drug list (`examples/drug_dataset/fda_20261110/fda.txt`, 1862 CAS
numbers). Only the drugs that have a 3D structure in PubChem are kept once
you download it. To use it, or your own list, see
[The drug list](module3.md#the-drug-list).

## Step 5: Copy and edit the configs

The settings for this example are already prepared in
[`examples/Forebrain_M0toM3/configs/`](https://github.com/jhlabtw/scDock2/tree/main/examples/Forebrain_M0toM3/configs),
which you got when you cloned the repository. Copy the four files and edit the
copies, so that the originals stay unchanged. You can also change any other
parameter in the copies, see the [Configuration Reference](../configuration.md):

```bash
mkdir -p my_configs/Forebrain
cp examples/Forebrain_M0toM3/configs/module*_config.yaml my_configs/Forebrain/
```

Open the copies in a text editor. The table lists the settings that point to
your files. They already match where Steps 1 to 4 save the data, so you only
change them if you saved the files somewhere else or use your own data:

| File | Setting | Value in the example | What to put |
|---|---|---|---|
| `module0_config.yaml` | `reference.genome_fasta`, `reference.gtf` | `./data/reference/10x_arc_grch38_2020_a_2_0_0/genome.fa`, `.../genes.gtf` | The path to the genome FASTA and the GTF file from Step 1. |
| `module0_config.yaml` | `reference.index_path`, `t2g_path`, `cdna_fa`, `nascent_fa`, `t2c_cdna`, `t2c_nascent` | `./data/reference/10x_arc_grch38_2020_a_2_0_0/...` | The paths of the index files that `kb ref` builds on the first run. Keep them in the same folder as the reference. |
| `module0_config.yaml` | `kb_count.samples[].fastqs` | `./data/forebrain/fastq/SRR647090*_S1_L00*_R*_001.fastq.gz` (listed one by one) | The paths to the fastq files from Step 2, in the order R1, R2 of each lane. |
| `module0_config.yaml` | `kb_count.samples[].output_dir` | `./outputs/Forebrain_M0toM3/module0_kb_count/<SRR>` | The path to the folder where `kb count` writes the intermediate files of each sample. |
| `module0_config.yaml` | `reference.tmp_dir`, `kb_count.log_dir` | `./outputs/Forebrain_M0toM3/tmp_kb_ref`, `./outputs/Forebrain_M0toM3/logs` | The paths to the folders for temporary files and logs. |
| `module2_config.yaml` | `tf_list_path` | `./data/scenic/allTFs_hg38.txt` | The path to the TF list file from Step 3. |
| `module2_config.yaml` | `feathers_path`, `motif_path` | `./data/scenic/human/...` | The paths to the cisTarget `.feather` files and the motif `.tbl` file from Step 3. |
| `module3_config.yaml` | `DRUG_FOLDER` | `./data/drugs/sdf43` | The path to the folder of your drugs (`.sdf` files) from Step 4. |
| `module3_config.yaml` | `NGC_API_KEY` | empty | Leave it empty and export `NGC_API_KEY` instead. |

The paths are relative to the repository root. module1's input is not in this
table, because module0's result is passed to it automatically.

You don't set the output in the configs. All the results are saved in the
`--output_dir` you give to `run_pipeline.py` in Step 6. The only files that go
elsewhere are module0's large `kb count` intermediate files and logs, which
are written to the `kb_count.samples[].output_dir`, `reference.tmp_dir` and
`kb_count.log_dir` in `module0_config.yaml` (shown in the table above).

`kb_count.threads` is 24, so change it to fit your machine.

The other settings keep their defaults. See the
[Configuration Reference](../configuration.md) for everything else you can
change.

## Step 6: Run

Replace `<your key>` with your own NGC API key before you run these commands.

```bash
export NGC_API_KEY=<your key>

python scripts/run_pipeline.py \
    --module0_config my_configs/Forebrain/module0_config.yaml \
    --module1_config my_configs/Forebrain/module1_config.yaml \
    --module2_config my_configs/Forebrain/module2_config.yaml \
    --module3_config my_configs/Forebrain/module3_config.yaml \
    --output_dir outputs/Forebrain_M0toM3
```

Without `--module`, the four modules run in the order 0, 1, 2, 3.

`--output_dir` is where you set the output folder for the whole run. All the
results are saved in `outputs/Forebrain_M0toM3`, so you don't set the output in
the configs. To save them somewhere else, change it here. For the files in it,
see the [Output Layout](../getting-started/quick-start.md#output-layout).

Run times in the reference run:

| Step | Time |
|---|---|
| module0 | 1 h 4 min: `kb count` 29 min for SRR6470906 and 35 min for SRR6470907 (the index already existed, so `kb ref` was skipped) |
| module1 | 1 min 37 s |
| module2 | 30 min 15 s: GRN inference 10 min 53 s, attaching the GRN 24 s, RegVelo 18 min 51 s, key TFs 7 s |
| module3 (7 proteins x 43 drugs) | 21 min 43 s |

The first time you run module0, `kb ref` builds the index first, which adds
about 1 h. The first time you run module1, add about 5 minutes for the GPU
container to install its packages.

## Expected results

These are the results of the reference run. Your numbers may differ a little:
Leiden clustering on the GPU, RegVelo and DiffDock all have some randomness, so
the number of clusters, the number of cells in each cell type, the chosen
proteins, the order of the key TFs and the drug ranking can all vary slightly.
module0's counts and the number of cells after QC do not vary, so they should be
exactly the same, and you can use them to check that you prepared the data
correctly.

Everything is under `outputs/Forebrain_M0toM3/`:

```text
outputs/Forebrain_M0toM3/
├── logs/                                (kb count's logs)
├── module0_kb_count/                    (kb count's files, one folder per sample)
├── module0_raw.h5ad
├── module1_processed.h5ad
├── module1_processed_hvg.h5ad
├── module1_processed_gpu_extras/        (all the other module1 files)
├── module2/                             (all the module2 files)
├── module3/                             (all the module3 files)
└── pipeline_timing.txt
```

`logs/` and `module0_kb_count/` are in this folder because the
module0 config points there (Step 5), not because of `--output_dir`.

### module0

- `module0_raw.h5ad` (about 1 GB): the counts of both samples, 13,154 cells
  (5,410 from SRR6470906 and 7,744 from SRR6470907) x 36,601 genes. The gene
  names are converted to gene symbols with `t2g.txt`. It has three layers,
  `mature` (spliced), `nascent` (unspliced) and `ambiguous`, which module2 uses
  for RNA velocity. `.obs` has `barcode` and `sample`.
- `module0_kb_count/<SRR>/`: what `kb count` writes for each sample (about 15 GB
  and 18 GB). `counts_filtered/adata.h5ad` holds the cells that passed
  bustools' filter, and module0 merges these two files into `module0_raw.h5ad`.
  `counts_unfiltered/` has the same files before filtering. `output.bus`,
  `matrix.ec`, `inspect.json` and `kb_info.json` are kb-python's intermediate
  files and run information.
- `logs/kb_count_<SRR>.log`: the log of `kb count` for each sample.
- `tmp_kb_ref/` is not left behind: `kb ref` deletes its temporary files when
  it finishes (`reference.keep_tmp: false`, the default), and `kb count` does the
  same for each sample (`kb_count.keep_tmp`). The index itself is saved next to
  the reference (Step 1).

Only module0 uses `module0_kb_count/`. When the run is done, you can delete it
to free about 33 GB.

### module1

The files are the same as in Neuroblastoma drug discovery (M1+M3), so see
[module1 in Neuroblastoma drug discovery (M1+M3)](nb-m1-m3.md#module1) for what each file holds. Two
differences:

- This example runs LIANA on all cells as one group
  (`Run_LIANA_multigroup: false`), not as a comparison of two groups. The LIANA
  files are named `singleGroup` instead of `multiGroup`, and there is one circle
  plot instead of one per group.
- The input is an `.h5ad` file from module0, so there is no
  `adata_raw_counts_full.h5ad`. `module1_processed.h5ad` already holds the raw
  counts of all genes.

The results:

| Item | Result |
|---|---|
| Before and after QC | 13,154 and 12,984 cells (5,323 from SRR6470906 and 7,661 from SRR6470907); 36,601 and 27,691 genes |
| Clustering | 50 principal components (35.7% of the variance; the scree elbow would have picked PC 7, 20.5%), Leiden resolution 1.0, 31 clusters |
| Cell types | 16, plus Unknown, see below |
| LIANA | 85,025 interactions in `liana_results.csv`, 4,922 of them significant (`magnitude_rank` < 0.05) in `singleGroup_significant_LR.csv` |
| Proteins for module3 | 7 |

scType found 16 cell types. 3 of the 31 clusters scored too low to be given a
cell type, so their 1,219 cells are labelled Unknown.

:::{figure} ../_static/forebrain_m0_m3/umap_celltype_sctype.png
:alt: UMAP coloured by cell type
:width: 90%

`umap_celltype_sctype.png`: the UMAP coloured by the cell type that scType
assigned.
:::

`Circle_plot_all.png` shows which cell types signal to which. Each circle is a
cell type, and each arrow goes from a sender to a receiver. The thickness and
colour of the arrow is the number of significant ligand-receptor interactions
from that sender to that receiver (`magnitude_rank` below
`Run_LIANA_magnitude_threshold`, 0.05 by default). It counts interactions, it
does not show how strong they are. Every pair of cell types with at least one
significant interaction gets an arrow. For how to read the circle plots in more
detail, see [module1 in Neuroblastoma drug discovery (M1+M3)](nb-m1-m3.md#module1).

:::{figure} ../_static/forebrain_m0_m3/Circle_plot_all.png
:alt: Cell-cell communication network of all cells
:width: 80%

`Circle_plot_all.png`
:::

`Bubble_singleGroup_top20.png` and `Bubble_singleGroup_all.png` are bubble plots
of the top 20 interactions and of all significant pairs. They are very wide, so
click the plot to open its PDF, where you can zoom in.

:::{figure} ../_static/forebrain_m0_m3/Bubble_singleGroup_top20.png
:alt: Bubble plot of the top 20 pairs
:width: 100%
:target: ../_static/forebrain_m0_m3/Bubble_singleGroup_top20.pdf

`Bubble_singleGroup_top20.png`
:::

`docking_protein_list.csv` has the 7 proteins for module3. module1 takes the
top 20 interactions (`Run_LIANA_top_n`). The same protein can appear in several
of them, so each protein is listed once. `role` is `both` when a protein is a
ligand in one pair and a receptor in another:

| protein | role | n_lr_pairs | lr_pairs |
|---|---|---|---|
| NLGN1 | both | 2 | NLGN1 -> NRXN3; NRXN3 -> NLGN1 |
| NRXN3 | both | 2 | NLGN1 -> NRXN3; NRXN3 -> NLGN1 |
| PTN | ligand | 2 | PTN -> PTPRS; PTN -> PTPRZ1 |
| DCC | receptor | 1 | DSCAM -> DCC |
| DSCAM | ligand | 1 | DSCAM -> DCC |
| PTPRS | receptor | 1 | PTN -> PTPRS |
| PTPRZ1 | receptor | 1 | PTN -> PTPRZ1 |

`docking_protein_list.txt`, the input of module3, has the same 7 proteins, one
per line:

```text
NLGN1, NRXN3, PTN, DCC, DSCAM, PTPRS, PTPRZ1
```

### module2

module2 runs the four steps described in
[What module2 does](module2.md#what-module2-does). The files are in
`outputs/Forebrain_M0toM3/module2/`:

```text
module2/
├── 01_grn_inference/
│   ├── regulon_mat_all_regulons.csv
│   ├── regulon_mat_processed_all_regulons.parquet
│   └── GRN_TF_list.txt
├── 02_process_add_grn/
│   ├── adata_processed_velo.h5ad
│   └── umap_leiden.png
├── 03_regvelo_analysis/
│   ├── adata_regvelo_output.h5ad
│   ├── regvelo_model/
│   │   └── model.pt
│   └── figures/
│       ├── umap_cluster.png
│       ├── umap_latent_time.png
│       ├── scatter_latent_time.png
│       ├── velocity_embedding_stream_class.png
│       └── velocity_embedding_stream_cluster.png
├── 04_key_tf_identification/
│   ├── key_TF_table_activity_global.csv
│   ├── TF_list_global.txt
│   ├── regvelo_refined_grn.parquet
│   ├── regulon_activity_ulm_scores.parquet
│   └── regulon_activity_ulm_padj.parquet
└── pipeline_timing.txt
```

#### GRN inference (`01_grn_inference/`)

- `regulon_mat_all_regulons.csv`: flashSCENIC's raw output. Each row is a
  regulon, a TF with the genes it regulates, named like `E2F2(+)`. Each column
  is a gene. The reference run found 301 regulons over 24,063 genes. A regulon
  has between 2 and 2,897 target genes (35 in the middle).
- `regulon_mat_processed_all_regulons.parquet`: the same network as a square
  TF/gene matrix, which is the GRN that the next steps use.
- `GRN_TF_list.txt`: the TFs in the GRN, one per line.

#### Attaching the GRN (`02_process_add_grn/`)

- `adata_processed_velo.h5ad`: 12,984 cells x 560 genes, with the `spliced` and
  `unspliced` layers that RNA velocity needs, plus `Ms` and `Mu` (their smoothed
  versions). It keeps module1's clusters, cell types and UMAP. The GRN is in
  `.uns["skeleton"]`, with the TFs and their targets in `.uns["regulators"]` and
  `.uns["targets"]`.
- `umap_leiden.png`: the UMAP coloured by the 31 module1 clusters.

#### RegVelo (`03_regvelo_analysis/`)

- `adata_regvelo_output.h5ad`: `adata_processed_velo.h5ad` plus the RNA velocity
  results: the `velocity` layer, the latent time of every cell in
  `.obs["latent_time"]`, and the velocity on the UMAP in
  `.obsm["velocity_umap"]`.
- `regvelo_model/model.pt`: the trained RegVelo model.
- `figures/`: the UMAP coloured by cluster (`umap_cluster.png`) and by latent
  time (`umap_latent_time.png`), the velocity streams on the UMAP coloured by
  cell type (`velocity_embedding_stream_class.png`) and by cluster
  (`velocity_embedding_stream_cluster.png`), and `scatter_latent_time.png`,
  which shows the latent time on its original scale (0.43 to 4.94 in the
  reference run). `umap_latent_time.png` scales it to 0 to 1.

The arrows show the direction each cell is predicted to move in its
differentiation.

:::{figure} ../_static/forebrain_m0_m3/velocity_embedding_stream_cluster.png
:alt: RNA velocity streams on the UMAP, coloured by cluster
:width: 90%

`velocity_embedding_stream_cluster.png`: the velocity streams coloured by the
31 Leiden clusters from module1.
:::

:::{figure} ../_static/forebrain_m0_m3/umap_latent_time.png
:alt: UMAP coloured by latent time
:width: 70%

`umap_latent_time.png`: the latent time of each cell, scaled to 0 to 1.
:::

#### Key TFs (`04_key_tf_identification/`)

module2 uses the default method, `regulon_activity`: it scores each TF's
regulon in every cell, using the GRN that RegVelo learned (see
[What module2 does](module2.md#what-module2-does)).

- `key_TF_table_activity_global.csv`: one row per TF in RegVelo's model, 49 in
  the reference run. For the columns, see
  [Reading the key TF table](module2.md#reading-the-key-tf-table).
- `TF_list_global.txt`: the key TFs, one per line: the TFs whose program is
  significantly running (`frac_sig_positive`) in at least 10% of cells and whose
  own mRNA is detected (`tf_frac_detected`) in at least 10% of cells. 16 in the
  reference run.
- `regvelo_refined_grn.parquet`: the GRN RegVelo learned, as TF, target and
  weight (27,391 edges).
- `regulon_activity_ulm_scores.parquet` and `regulon_activity_ulm_padj.parquet`:
  the activity of every TF in every cell (12,984 cells x 49 TFs) and its
  adjusted p-values.

The first 5 key TFs in the reference run:

| TF | tf_role | frac_sig_positive | tf_frac_detected |
|---|---|---|---|
| PAX6 | mixed | 36.4% | 18.3% |
| TCF7L1 | activator | 33.1% | 29.5% |
| ELF1 | activator | 31.4% | 16.7% |
| GATA3 | mixed | 25.9% | 16.9% |
| PDLIM5 | mixed | 25.0% | 28.3% |

The other 11 are LHX2, ZBTB20, NFIA, IRF1, PAX7, NFATC2, LHX5, MEIS1, NFIB, LHX1
and FOXO1.

The first rows of `key_TF_table_activity_global.csv` are EGR1, ETS1 and HEY1,
but they are not key TFs. The table is sorted by `frac_significant`, which
counts both directions, and for these three the targets go the opposite way
in 46% to 58% of cells (`frac_sig_negative`), while `frac_sig_positive` is at
most 1%.

module3 does not dock these TFs automatically. To dock them, see
[Docking key TFs from module2](module3.md#docking-key-tfs-from-module2).

#### Timing

- `pipeline_timing.txt`: how long each of the four steps took.

### module3

The files are the same as in Neuroblastoma drug discovery (M1+M3), so see
[module3 in Neuroblastoma drug discovery (M1+M3)](nb-m1-m3.md#module3) for what each file holds. In the
reference run:

- 6 of the 7 receptor structures are AlphaFold models. PTN uses an experimental
  structure from the PDB instead (2N6F, solved by NMR, chain A, residues 33 to
  168), so `protein/PTN/` has `2N6F.pdb`. `protein/download_summary.csv` lists
  the source of each one.
- DiffDock succeeded for all 43 drugs and every protein, so every `dropout.csv`
  is empty and 43 drugs were ranked.
- The top 20% of the 43 by DiffDock confidence, which is 9 drugs, were kept and
  refined with Uni-Dock.

`module3/docking_by_protein/` has 7 tables (one for each protein) with 9 drugs
each. The top of `PTPRS.csv`, which has the strongest predicted binding of the
run:

| drug | unidock_affinity_kcal_mol |
|---|---|
| Loratadine | -7.25 |
| Ciprofloxacin | -6.94 |
| Naproxen | -6.86 |
| ... | ... |

In `DCC.csv` Doxycycline appears under its long chemical name
(`4-(Dimethylamino)-1,5,10,11,12a-pentahydroxy-...`), because the drug names
come from PubChem.

## Next

To run only module1 and module3 on a count matrix, see
[Neuroblastoma drug discovery (M1+M3)](nb-m1-m3.md).
