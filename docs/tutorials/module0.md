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
- **A reference** (genome FASTA and gene annotation GTF), prepared in the
  one-time setup below.
- **The main conda environment** from [Installation](../getting-started/installation.md).
  It already includes `kb-python`, which bundles kallisto and bustools, so
  there is nothing else to install.

## One-time setup: reference + example data

Download the reference once. If you want to try the example paths built into
`configs/module0_config.yaml`, download the example dataset too. The pipeline
doesn't repeat these downloads on every run.

**10x Cell Ranger ARC GRCh38-2020-A reference:**

```bash
wget https://cf.10xgenomics.com/supp/cell-atac/refdata-cellranger-arc-GRCh38-2020-A-2.0.0.tar.gz
tar zxvf refdata-cellranger-arc-GRCh38-2020-A-2.0.0.tar.gz
mkdir 10x_arc_grch38_2020_a_2_0_0/
cp refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa 10x_arc_grch38_2020_a_2_0_0/
cp refdata-cellranger-arc-GRCh38-2020-A-2.0.0/genes/genes.gtf.gz 10x_arc_grch38_2020_a_2_0_0/
cd 10x_arc_grch38_2020_a_2_0_0/ && gunzip genes.gtf.gz
```

For a walkthrough that starts from this download and runs all four modules,
see [Forebrain_M0toM3](forebrain-m0-m3.md#step-1-download-the-reference-module0).

**Example fastq dataset (SRR6470906 / SRR6470907):** see the download and
checksum verification script in `examples/toy_dataset/README.md`. You can also
follow `scripts/module0/run_module0_fresh_machine_test.md`, a step-by-step
guide that starts from cloning the repo on a fresh machine and runs only
module0.

## Step 1: Set the config

Open `configs/module0_config.yaml` and point the `reference` paths and the
`kb_count.samples` entries (`name`, `output_dir` and `fastqs`) at where you
downloaded your files. See the [Configuration Reference](../configuration.md#module0)
for what each setting does.

## Step 2: Run module0

```bash
python scripts/module0/run_module0.py --config configs/module0_config.yaml -o module0_raw.h5ad
```

- `--config`: the config file from Step 1.
- `-o`: the **output** file, where module0 saves its result. Choose any name
  and location you like.

## What module0 does

1. **Builds the reference index.** Runs `kb ref --workflow nac` once. On
   later runs it is skipped, because `index_path` already exists.
2. **Quantifies each sample.** Runs `kb count --workflow nac --h5ad --cellranger`
   once per sample, which gives a spliced/unspliced `.h5ad` for each.
3. **Merges the samples.** Concatenates every sample into one AnnData, with a
   `sample` column in `.obs`. It then replaces the gene IDs in `.var_names`
   with gene symbols using `reference.t2g_path`, and keeps the original
   Ensembl ID in `adata.var["gene_id"]`. It writes the result to the path
   you gave with `-o`.

## Check the results

The results are saved as shown below.

```text
module0_raw.h5ad                ← the path you gave with -o
<output_dir of each sample>/    ← set in kb_count.samples: the kb count output
<reference folder>/             ← where index_path points: the index built by kb ref
```


## Next

`module0_raw.h5ad` is the input to [Module 1](module1.md).
