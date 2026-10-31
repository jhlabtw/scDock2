# Forebrain_M0toM3

This example runs **all four modules**, from raw fastq files to docking, on a
public human embryo forebrain dataset from La Manno G, Soldatov R, Zeisel A,
et al. RNA velocity of single cells. *Nature* 560, 494–498 (2018).
[doi:10.1038/s41586-018-0414-6](https://doi.org/10.1038/s41586-018-0414-6).
In this example:

- **module0** quantifies the fastq files with kb-python and produces both
  mature (spliced) and nascent (unspliced) counts.
- **module1** does QC, clustering and scType annotation, then uses LIANA to
  find the candidate proteins.
- **module2** builds a GRN, runs RegVelo and finds the key TFs.
- **module3** docks 43 drugs against the candidate proteins.

To run only module1 and module3 from a count matrix, see
[NB_M1+M3](nb-m1-m3.md).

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
| `kb count` output | About 50 GB for the two samples, because the intermediate files are kept |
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

The 43 drugs are the same as in the original scDock tutorial. Their CAS numbers
are in `examples/drug_dataset/cas.txt`. This command downloads the 3D structure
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

To use your own list of drugs, see [The drug list](module3.md#the-drug-list).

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

Open the copies in a text editor. These are the settings for the input, which
you change if you put the data somewhere else:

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

These values already match where the commands in Steps 1 to 4 save the files,
so you can leave them as they are. Change them only if you saved the files
somewhere else, or if you use your own data.

The paths are relative to the repository root. module1's input is not in this
table, because module0's result is passed to it automatically.

You don't set the output in the configs. All the results are saved in the
`--output_dir` you give to `run_pipeline.py` in Step 6. The only files that go
elsewhere are module0's large `kb count` intermediate files and logs, which
are written to the `kb_count.samples[].output_dir`, `reference.tmp_dir` and
`kb_count.log_dir` in `module0_config.yaml` (shown in the table above).

`kb_count.threads` is 24, so change it to fit your machine.

The example configs differ from the default ones in these settings:

| Module | Setting |
|---|---|
| module0 | `kb count --workflow nac`, `technology: 10xv2`, `filter: bustools`, `sum: total` |
| module1 | `Load_QC_species: human`, `Markers_Annotation_tissue_type: brain`, 2000 highly variable genes, Leiden resolution 1.0, 50 PCs, no Harmony |
| module1 | `Run_LIANA_resource: consensus`, top 20 L-R pairs |
| module2 | `species: human`, `processing: true`, `class_key: cell_type`, all TFs kept |

See the [Configuration Reference](../configuration.md) for what each setting
does.

## Step 6: Run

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

<!-- TODO: run times, expected results and a file-by-file walkthrough of the outputs. For module1 and module3, link to NB_M1+M3 (nb-m1-m3.md#expected-results) instead of repeating it. -->

## Next

To run only module1 and module3 on a count matrix, see
[NB_M1+M3](nb-m1-m3.md).
