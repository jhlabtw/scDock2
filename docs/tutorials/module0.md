# Module 0 — Quantification

module0 uses [kb-python](https://www.kallistobus.tools/) (`kb ref` and
`kb count` with `--workflow nac`) to turn raw fastq files into an AnnData
object with spliced and unspliced counts. When it finishes you will have one
`.h5ad` file with all your samples in it, ready for [Module 1](module1.md).

Its scope is deliberately narrow: **quantification only, with no QC or
clustering**. That is module1's job.

**Start here if your data is raw sequencing reads (fastq files).** If you
already have a raw count matrix, such as an `.h5ad` file, 10x output folders
or `.h5` files, skip module0 and start at [Module 1](module1.md). Note that
module2 needs spliced and unspliced counts, which a standard raw count matrix
usually doesn't have. module0 is how you get them from fastq files.

**Citing the tools:** module0 uses kb-python, kallisto and bustools. See [References](../references.md#module0) for the papers to cite.

## What you need

- **Raw fastq files** for each sample.
- **A reference** (genome FASTA and gene annotation GTF) of your species. The
  one-time setup below downloads the human one. For mouse data, use a mouse
  genome FASTA and GTF instead.
- **The main conda environment** from [Installation](../getting-started/installation.md).
  It already includes `kb-python`, which bundles kallisto and bustools, so
  there is nothing else to install.
- **Time, disk space and memory.** The first run builds the reference index
  with `kb ref`, which takes several hours, but only that once. `kb count`
  keeps its intermediate files by default, which is tens of GB per sample. The
  memory it may use is set by `kb_count.memory`.

## One-time setup: the reference

Download the reference once. The pipeline doesn't repeat this on every run. The
commands below save it in `data/reference/`, inside the repository. You can
use another folder, as long as you set the paths in Step 1.

**10x Cell Ranger ARC GRCh38-2020-A reference (human):**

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

**Example fastq files (SRR6470906 / SRR6470907):** the download, with a
checksum check, is Step 2 of
[Forebrain development (M0 to M3)](forebrain-m0-m3.md#step-2-download-the-fastq-files-module0),
which also runs all four modules on this data.

## Step 1: Set the config

Open `configs/module0_config.yaml` and set:

- **`reference`:** the paths of your genome FASTA and GTF (`genome_fasta`,
  `gtf`), and where `kb ref` writes the index files (`index_path`, `t2g_path`,
  `cdna_fa`, `nascent_fa`, `t2c_cdna`, `t2c_nascent`). The example paths in the
  file (`~/scDock2/reference/...`) are on the author's machine, so change them.
- **`kb_count.samples`:** one entry per sample, with a `name`, an `output_dir`
  and the `fastqs`. List the fastq files in the order R1, R2 of the first lane,
  then R1, R2 of the next lane, and so on, because `kb count` reads them in
  this order.
- **`kb_count.technology`:** the technology your library was made with. The
  default is `10xv2`. If your data is another one, for example 10x v3, change
  it. It has to match your data. Run `kb --list` to see the supported values.

See the [Configuration Reference](../configuration.md#module0) for what each
setting does.

## Step 2: Run module0

```bash
python scripts/run_pipeline.py --module 0 \
    --module0_config configs/module0_config.yaml \
    --output_dir outputs/run
```

- `--module 0`: run only module0.
- `--module0_config`: the config file from Step 1.
- `--output_dir`: the folder where module0 saves its result,
  `module0_raw.h5ad`. Choose any folder you like.

To go straight on to module1 in the same command, use `--module 0,1` and add
`--module1_config`. module0's result is then passed to module1 automatically.

## What module0 does

1. **Builds the reference index.** Runs `kb ref --workflow nac` once. On
   later runs it is skipped, because `index_path` already exists.
2. **Quantifies each sample.** Runs `kb count --workflow nac --h5ad --cellranger`
   once per sample, which gives a spliced/unspliced `.h5ad` for each.
3. **Merges the samples.** Concatenates every sample into one AnnData, with a
   `sample` column in `.obs`. It then replaces the gene IDs in `.var_names`
   with gene symbols using `reference.t2g_path`, and keeps the original
   Ensembl ID in `adata.var["gene_id"]`. It writes the result to
   `module0_raw.h5ad` in `--output_dir`.

## Check the results

The results are saved as shown below.

```text
outputs/run/                  # the --output_dir you gave
├── module0_raw.h5ad          # the result
└── pipeline_timing.txt
<output_dir of each sample>/  # set in kb_count.samples: the kb count output
<reference folder>/           # where index_path points: the index built by kb ref
```

`module0_raw.h5ad` holds all the samples together, one row per cell. In it:

- `.obs["sample"]` is the sample name.
- `.var_names` are gene symbols, and the original Ensembl IDs are kept in
  `.var["gene_id"]`.
- `.layers` holds `mature`, `nascent` and `ambiguous`. module2 turns them
  into spliced and unspliced counts, see
  [What module2 does](module2.md#what-module2-does).
- `.X` is the sum of `mature`, `nascent` and `ambiguous`.

The `kb count` folders are large. If you don't need to quantify again, you can
delete them to free the disk space.

To run `kb count` again for a sample, first delete the `tmp_kb_count/` folder
inside that sample's `output_dir`. Otherwise `kb count` stops with
`Temporary directory ... exists!`. The reference index is not rebuilt.


## Next

`module0_raw.h5ad` is the input to [Module 1](module1.md).
