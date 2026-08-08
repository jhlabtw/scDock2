# Usage

## Installation

**Docker (recommended — includes GPU deps):**

```bash
docker build -t scdock2 .
```

**Local (conda):**

```bash
conda env create -f environment.yml
conda activate scdock2
pip install -e .
```

## One-time setup: reference + example data (module0)

Module0 quantifies raw fastq with [kb-python](https://www.kallistobus.tools/)
(`kb ref` / `kb count`, `--workflow nac`). Before running the pipeline,
download the reference and (for the example config) the example dataset —
these are one-off downloads, not something the pipeline re-does every run.

**10x Cell Ranger ARC GRCh38-2020-A reference:**

```bash
wget https://cf.10xgenomics.com/supp/cell-atac/refdata-cellranger-arc-GRCh38-2020-A-2.0.0.tar.gz
tar zxvf refdata-cellranger-arc-GRCh38-2020-A-2.0.0.tar.gz
mkdir 10x_arc_grch38_2020_a_2_0_0/
cp refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa 10x_arc_grch38_2020_a_2_0_0/
cp refdata-cellranger-arc-GRCh38-2020-A-2.0.0/genes/genes.gtf.gz 10x_arc_grch38_2020_a_2_0_0/
cd 10x_arc_grch38_2020_a_2_0_0/ && gunzip genes.gtf.gz
```

**Example fastq dataset (SRR6470906 / SRR6470907):** see
`examples/toy_dataset/README.md` for the download + checksum script.

Point `configs/example_config.yaml`'s `module0.reference` /
`module0.kb_count` paths at wherever you put these, then module0 will:

1. Run `kb ref --workflow nac ...` once to build the index (skipped on
   later runs if `index_path` already exists).
2. Run `kb count --workflow nac --h5ad --cellranger ...` per sample to
   produce a spliced/unspliced-quantified `.h5ad`.
3. Concatenate all samples into one raw AnnData.

QC/normalize/clustering are **not** part of module0 — that's module1's job
(see below).

`kb`/`kb-python` bundles its own kallisto/bustools binaries, so
`pip install kb-python` (already in `requirements.txt`/`environment.yml`)
is enough — no separate kallisto/bustools install needed. `/usr/bin/time
-v` (used in the original manual runs for resource logging) is a system
tool, not a Python dependency — install it via your OS package manager
(e.g. `apt install time`) if you want that logging; it's not required by
`module0_xxx/core.py`, which logs via Python's `logging` instead.

## Running the pipeline

```bash
python -m scdock2.cli --config configs/example_config.yaml
```

Flags:

- `--config PATH` (required) — pipeline config YAML, see [Config reference](#config-reference).
- `--dry-run` — validate the config and wire up the pipeline without executing
  module0~3. Useful for CI and for checking a config before a long GPU run.
- `-v / --verbose` — debug-level logging.

## Config reference

Top-level keys (see `configs/default_config.yaml` for a full example):

| Key           | Meaning                                              |
| ------------- | ----------------------------------------------------- |
| `input_path`  | Optional generic input path; unused by module0 now that it builds its own paths (see below). |
| `output_dir`  | Where module3 writes final results.                    |
| `module0`     | `reference` (kb ref params) + `kb_count` (kb count params + `samples` list). |
| `module1`     | `qc` / `hvg` / `pca` / `neighbors` / `cluster` params (scanpy).       |
| `module2`     | `grn` (`tf_list_path`, `feathers_path`, `motif_path`, `species`, `processing`); `output_dir` is set automatically by `pipeline.py`. |
| `module3`     | `ligand_library_path`, `engine` (docking engine params), `top_k`.      |

## Pipeline stages

1. **module0** — `kb ref`/`kb count` (kb-python) to quantify raw fastq into
   spliced/unspliced `.h5ad` per sample, concatenate. See
   [One-time setup](#one-time-setup-reference--example-data-module0) above.
2. **module1** — single-cell analysis on module0's AnnData: QC filter,
   normalize, select HVGs, PCA, neighbors, leiden clustering (scanpy).
3. **module2** — GRN inference + RegVelo, via three real scripts chained
   by `module2_xxx/run_pipeline.py`, each run as its own **subprocess**
   (flashscenic/regvelo/scvi pull in heavy, partially conflicting stacks,
   so they're never imported into the main scdock2 process):
   1. `GRNinference.py` — flashSCENIC GRN inference -> a prior GRN
      (regulon adjacency) parquet.
   2. `processDataAddGRN.py` — QC/normalize/cluster + attach the prior
      GRN to `adata.uns["skeleton"]`, flagging TF/velocity genes.
   3. `RegVelo_analysis.py` — train a REGVELOVI model (GPU) and produce
      GRN-informed RNA velocity + latent time.

   `module2_xxx.core.run()` wraps this chain; `identify_candidate_targets`
   (ranking TFs into module3's candidate list via an in-silico knock-out
   screen — what `RegVelo_analysis.py`'s own printed next-step hint calls
   "KeyTFinference") is **not implemented yet**, so `run()` currently logs
   a warning and passes an empty list to module3, while still writing the
   full RegVelo output `.h5ad` to `<output_dir>/module2/03_regvelo_analysis/`.

   The chain can also be run standalone, outside the scdock2 CLI, for
   debugging one step at a time:
   ```bash
   python scdock2/module2_xxx/run_pipeline.py \
       --adata raw.h5ad --tf_list_path tf_list.txt \
       --feathers_path db1.feather db2.feather --motif_path motifs.tbl \
       --species human --output_dir results/run1
   ```
4. **module3** — map candidate genes to protein structures (not yet
   implemented — see `module3_xxx.core.map_genes_to_structures`), load
   the ligand library, GPU-dock every (target, ligand) pair, rank per
   cluster, write `ranked_candidates.csv` to `output_dir`.

## Extending a module

Each module is a sub-package under `scdock2/` with a `core.py` exposing a
`run(...)` function (imported into the package's `__init__.py`). module2's
GRN/RegVelo chain is real and working; `identify_candidate_targets` (module2)
and `map_genes_to_structures`/`load_ligand_library`/`dock_one` (module3) are
still `NotImplementedError` placeholders — to fill one in:

1. Implement the functions in the relevant `core.py`.
2. Add/adjust unit tests in `tests/test_moduleN.py`.
3. If the module's config shape changes, update `configs/*.yaml` and
   `scdock2/config.py` accordingly.

## Outputs

- `outputs/<run>/ranked_candidates.csv` — top-k ligands per cluster, sorted
  by docking score (see `module3_xxx.core.rank_per_cluster`).
