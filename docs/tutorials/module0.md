# Module 0 — Quantification

module0 uses [kb-python](https://www.kallistobus.tools/) (`kb ref` / `kb count`,
`--workflow nac`) to quantify raw fastq into spliced/unspliced AnnData. Its
scope is deliberately narrow: **quantification only, no QC/clustering** —
that's [Module 1](module1.md)'s job.

## One-time setup: reference + example data

Before running the pipeline you need to download the reference and (if using
the example paths built into `configs/module0_config.yaml`) the example
dataset — these are one-time downloads that the pipeline doesn't repeat on
every run.

**10x Cell Ranger ARC GRCh38-2020-A reference:**

```bash
wget https://cf.10xgenomics.com/supp/cell-atac/refdata-cellranger-arc-GRCh38-2020-A-2.0.0.tar.gz
tar zxvf refdata-cellranger-arc-GRCh38-2020-A-2.0.0.tar.gz
mkdir 10x_arc_grch38_2020_a_2_0_0/
cp refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa 10x_arc_grch38_2020_a_2_0_0/
cp refdata-cellranger-arc-GRCh38-2020-A-2.0.0/genes/genes.gtf.gz 10x_arc_grch38_2020_a_2_0_0/
cd 10x_arc_grch38_2020_a_2_0_0/ && gunzip genes.gtf.gz
```

**Example fastq dataset (SRR6470906 / SRR6470907):** see the download +
checksum verification script in `examples/toy_dataset/README.md`. You can
also follow `scripts/module0/run_module0_fresh_machine_test.md` — a full
step-by-step guide starting from cloning the repo on a fresh machine and
running only module0.

Point `configs/module0_config.yaml`'s `reference` / `kb_count` paths at
wherever you downloaded things.

## Running it

```bash
python scripts/module0/run_module0.py --config configs/module0_config.yaml -o module0_raw.h5ad
```

`run_module0.py` will, in order:

1. Run `kb ref --workflow nac ...` once to build the index (skipped on later
   runs once `index_path` already exists).
2. Run `kb count --workflow nac --h5ad --cellranger ...` once per sample,
   producing a spliced/unspliced-quantified `.h5ad`.
3. Concatenate every sample's result into one raw AnnData, replace
   `.var_names` with gene symbols using `reference.t2g_path` (keeping the
   original Ensembl ID in `adata.var["gene_id"]`), and write it to the path
   given by `-o`.

QC/normalize/clustering are **not** part of module0.

`kb`/`kb-python` already bundles the kallisto/bustools binaries, so
`pip install kb-python` (already in `environment.yml`) is enough — no need to
install kallisto/bustools separately.

## Config reference

See the [Configuration Reference](../configuration.md#module0) for the full
field list.

## Next

module0's output (`module0_raw.h5ad`) is the input to [Module 1](module1.md).
