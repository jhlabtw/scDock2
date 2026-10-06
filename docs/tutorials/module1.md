# Module 1 — Single-cell Analysis

module1 has two layers: a **host-side wrapper** (`run_module1.py`) that moves
data in and out of a GPU container, and the **actual implementation**
(`scDock2_gpu.py`) running inside that container, which does the real
analysis in six stages.

## Overview

```text
module0_raw.h5ad (or a 10x/h5/txt path from config)
        │
        ▼
┌─────────────────────────────────────────────┐
│ run_module1.py (host, wrapper — no analysis)  │
│  1. start/confirm the GPU container is up      │
│     (docker-compose.gpu.yaml)                  │
│  2. stage -i (+ the resolved config) into a     │
│     path the container can see                 │
│  3. docker compose exec scDock2_gpu.py inside   │
│     the container                               │
│  4. copy the results back out into -o /         │
│     --output-hvg / extras                       │
└─────────────────────────────────────────────┘
        │  (docker compose exec)
        ▼
┌─────────────────────────────────────────────┐
│ scDock2_gpu.py (in-container, rapids-singlecell)│
│  [1/6] Load & QC                                │
│  [2/6] Normalization & HVG                      │
│  [3/6] PCA → Elbow → Neighbors → Leiden → UMAP  │
│  [4/6] Marker genes (differential expression)    │
│  [5/6] scType cell-type annotation               │
│  [6/6] LIANA cell-cell communication             │
└─────────────────────────────────────────────┘
```

## The six in-container stages

| Stage | What it does |
|---|---|
| **1. Load & QC** | Reads the input according to `Load_QC_input_type` (h5ad/10x/multi10x/h5/txt); runs `filter_cells`/`filter_genes` and computes mitochondrial fraction on GPU (rapids_singlecell) or CPU, dropping low-quality cells by `min_features`/`max_mito`. For non-h5ad input it also writes `adata_raw_counts_full.h5ad`, which the host side later reads back to recover the original raw counts. |
| **2. Normalization & HVG** | `normalize_total` + `log1p`, then selects `N_HVG` highly variable genes by `HVG_METHOD` (vst/seurat/cell_ranger). `adata.raw` keeps a full-gene, log-normalized copy before `.X` is subset to the HVGs and scaled. |
| **3. PCA → Cluster → UMAP** | GPU PCA (cuML), an automatic elbow finder (or a manually set `DR_Cluster_dims`), optional Harmony batch correction, `neighbors` + Leiden clustering (resolution `DR_Cluster_resolution`), and UMAP/tSNE for visualization. |
| **4. Marker genes** | Runs a differential-expression test per cluster (wilcoxon/t-test/logreg), writing `markers.csv`. Fewer than 2 clusters raises an error asking you to raise the resolution. |
| **5. scType annotation** | Scores each cluster against marker genes from `sctype_marker_db.xlsx` for the configured tissue, assigns a cell-type label per `SCORING_METHOD` (sctype or marker_overlap), labels clusters below threshold "Unknown", and writes `sctype_scores.csv`. |
| **6. LIANA** | Cell-cell communication analysis. Runs in single-group or multi-group mode (comparing groups via `Run_LIANA_group_key`), computes significant ligand-receptor pairs, and — from the top-N ranked pairs — writes `docking_protein_list.csv/.txt`. **This is where module3's downstream docking target list comes from.** |

Regardless of `Output_save_h5ad`, `obs_annotated.csv.gz` (cluster/cell_type/UMAP
coordinates) is always written; when the flag is on, `adata_annotated_sctype.h5ad`
is written too.

## What the host side rebuilds after the container run

Once the container finishes, `run_module1.py` doesn't just copy files — it
rebuilds **two AnnData files with different contents**:

- `--output-hvg`: a direct copy of the container's `adata_annotated_sctype.h5ad`
  (log1p + HVG + scaled — what `processDataAddGRN.py` needs).
- `-o`: reassembled — it takes `annotated.raw` to recover the QC-surviving,
  full-gene shape, but swaps `.X` back to **the original raw counts** (read
  back from `original_input_path`, along with any mature/nascent/spliced/unspliced
  layers), because `GRNinference.py`/`KeyTFidentification.py` need to run
  their own normalize+log1p and can't take already-processed values.

Every other artifact (markers.csv, sctype_scores.csv, LIANA tables/figures,
`docking_protein_list.csv/.txt`, etc.) is copied wholesale into
`module1_processed_gpu_extras/` for later inspection.

## Running it

```bash
python scripts/module1/run_module1.py -i module0_raw.h5ad -o module1_processed.h5ad \
    --output-hvg module1_processed_hvg.h5ad \
    --config configs/module1_config.yaml
```

`-i` is optional: omit it (e.g. running module1 standalone, or as the first
module in `run_pipeline.py`'s `--module` selection) and
`Load_QC_input_files`/`Load_QC_input_type` are read from `--config` instead.
`Load_QC_input_type` must then be set explicitly to one of `h5ad`, `10x`,
`multi10x`, `h5` or `txt` — omitting it raises an error rather than silently
defaulting to `multi10x`.

## The GPU container

module1's GPU container (`docker-compose.gpu.yaml`) is started automatically
and left running (`sleep infinity`) between runs, on purpose — an idle
container doesn't keep holding GPU VRAM, and leaving it up skips the ~5
minute package-install step on the next run, including when you switch to a
different dataset (each run is a fresh, one-off `docker compose exec`
process, so nothing from a previous run leaks in). See
[Installation](../getting-started/installation.md#the-module1-exception-the-gpu-analysis-container)
for how to shut it down manually.

## Running without Docker (HPC / Slurm)

On a host with no `docker` CLI (e.g. a Slurm + Pyxis job), install the GPU
stack from `docker-compose.gpu.yaml` into a conda env ahead of time, then
point module1 at it:

```bash
export SCDOCK_MODULE1_CONDA_ENV=<env name>
```

`run_module1.py` then skips docker compose entirely and runs `scDock2_gpu.py`
with `conda run -n <env name>`, using host paths as-is. Everything else —
inputs, outputs, and the host-side rebuild described above — stays the same.

## Config reference

See the [Configuration Reference](../configuration.md#module1) for the full
field list.

## Next

module1's two outputs (`-o` and `--output-hvg`) feed [Module 2](module2.md);
its LIANA output (`docking_protein_list.txt`) feeds [Module 3](module3.md).
