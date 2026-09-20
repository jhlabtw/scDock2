# Module 2 — GRN + RNA Velocity

module2 is four independent scripts chained together via subprocess, driven
by `run_module2.py`'s `run_full_pipeline()`. Each step's output is wired
automatically into the next step's input.

## Overview

```text
--adata (module1 raw counts)         --adata-hvg (module1 log1p/HVG/PCA)
        │                                       │
        ▼                                       │
┌───────────────────────┐                       │
│ 1. GRNinference.py     │  flashSCENIC → prior GRN
└───────────┬───────────┘                       │
            │ regulon_mat_processed_all_regulons.parquet
            ▼                                   │
┌────────────────────────────────────────◄──────┘
│ 2. processDataAddGRN.py │ QC/normalize/cluster + attach the GRN to adata.uns["skeleton"]
└───────────┬────────────┘
            │ adata_processed_velo.h5ad
            ▼
┌────────────────────────┐
│ 3. RegVelo_analysis.py  │ train REGVELOVI (GPU) → RNA velocity + latent time
└───────────┬────────────┘
            │ adata_regvelo_output.h5ad (not read further by module2 itself)
            ▼
┌────────────────────────┐
│ 4. KeyTFidentification.py │ ranks TFs from the same GRN + the original
└─────────────────────────┘ --adata, by out_degree/degree/average_expression → key_TF_table.csv
```

## Step by step

| Step | Script | Input | What it does | Output |
|---|---|---|---|---|
| **1. GRN inference** | `GRNinference.py` | `--adata` (raw counts) | Filters low-expressed genes/cells (`min_cells=10`/`min_genes=200`) → converts Ensembl IDs to gene symbols via `mygene` (only if `ENSG`-prefixed IDs are detected) → CPM-normalizes + log1p → calls `flashscenic.run_flashscenic()` to infer regulons (a binary TF→target adjacency matrix) → assembles a square matrix, drops all-zero rows/columns, and writes `regulon_mat_processed_all_regulons.parquet` | GRN parquet + `GRN_TF_list.txt` |
| **2. Attach the prior GRN** | `processDataAddGRN.py` | `--adata-hvg` (or `--adata` as a fallback) + the GRN from step 1 | Converts `mature`/`nascent`(/`ambiguous`) layers into the conventional RNA-velocity `spliced`/`unspliced` layers; `--processing` (on by default) does velocity-gene filtering and **prefers module1's already-computed HVG/PCA/leiden/UMAP** (recomputing only if missing); then uses `regvelo.pp.set_prior_grn` to attach the GRN into `adata.uns["skeleton"]`, flagging which genes are TFs/velocity genes | `adata_processed_velo.h5ad` |
| **3. RegVelo training** | `RegVelo_analysis.py` | The h5ad from step 2 | Trains `REGVELOVI` (GPU, a VAE architecture, batch size 5000) using `skeleton` as a prior structure, computes velocity/latent time, and plots UMAP + velocity-stream figures | A trained model + `adata_regvelo_output.h5ad` + figures (not read further by module2's own pipeline — this is for inspecting the trajectory analysis afterward) |
| **4. Key TF ranking** | `KeyTFidentification.py` | The GRN parquet + the **original** `--adata` (not RegVelo's, since it recomputes average expression itself) | A non-zero out-degree row is what qualifies a gene as a TF; computes total (in+out) degree via `networkx.DiGraph`; computes mean expression per gene after CPM+log1p; sorts by `out_degree`, optionally keeping only the top N via `top_n_tfs` | `key_TF_table.csv` (columns: `gene_name`/`out_degree`/`degrees`/`average_expression`) |

## Things worth knowing

- **`key_TF_table.csv` is not the list module3 docks against.** As covered in
  the [Pipeline Overview](../pipeline-overview.md), module3 actually reads
  module1's LIANA output (`docking_protein_list.txt`). `key_TF_table.csv` is
  a separate, "important TFs in the regulatory network" ranking.
- Step 3's output (`adata_regvelo_output.h5ad`) only has its path recorded in
  `run_full_pipeline()`'s return dict — step 4 does **not** read it. Step 4
  bypasses step 3 entirely and recomputes directly from the original `adata`
  + the GRN.
- `GRNinference.py`/`processDataAddGRN.py` both have an almost identical
  `convert_ensembl_to_symbol()` (a `mygene` lookup) — duplicated code that
  could be shared.

## Running it

```bash
python scripts/module2/run_module2.py \
    --adata module1_processed.h5ad \
    --adata-hvg module1_processed_hvg.h5ad \
    --config configs/module2_config.yaml \
    --output_dir results/module2
```

`--adata` is optional: omit it (e.g. running module2 standalone, or as the
first module in `run_pipeline.py`'s `--module` selection) and `adata` is read
from `--config` instead. `--adata-hvg` is also optional — omit it and
`processDataAddGRN.py` falls back to `--adata`, redoing QC/normalize/HVG/PCA
from scratch instead of reusing module1's.

## Config reference

See the [Configuration Reference](../configuration.md#module2) for the full
field list.

## Next

module2's `key_TF_table.csv` is a standalone analysis output. For docking,
[Module 3](module3.md) reads module1's LIANA output instead.
