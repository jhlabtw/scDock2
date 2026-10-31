# Module 2 — GRN + RNA Velocity

module2 takes the data processed by module1 and infers a gene regulatory
network (GRN), trains RegVelo to compute GRN-informed RNA velocity and latent
time, and ranks the network's transcription factors (TFs). When it finishes
you will have the GRN, RNA velocity figures, and `key_TF_table.csv`, a
ranked list of key TFs.

**Citing the tools:** module2 uses flashSCENIC (with SCENIC and RegDiffusion), RegVelo, scVelo, CellRank and scvi-tools, and MyGene.info. See [References](../references.md#module2) for the papers to cite.

## What you need

- **module1's output.** `module1_processed.h5ad` (raw counts, the full gene
  set, and the clustering labels), and optionally `module1_processed_hvg.h5ad`.
  When module1 runs in the same command (`--module 1,2`), both are passed to
  module2 automatically. Otherwise you set them in the config (Step 1).
- **Spliced and unspliced counts** in your data (`spliced` and `unspliced`
  layers, or `mature` and `nascent` layers). module0 produces these from
  fastq files. If you started at module1 with your own raw count matrix that
  doesn't have them, module2 stops with an error.
- **The GRN inference files**: a TF list, cisTarget ranking databases and a
  motif annotation. See [Installation](../getting-started/installation.md#files-module2-needs-for-grn-inference).
- **A GPU**, for training RegVelo.

## Step 1: Set the config

Open `configs/module2_config.yaml` and set `species` and the paths of the
three GRN inference files (`tf_list_path`, `feathers_path`, `motif_path`).
You can also set `class_key` and `top_n_tfs` if you want to. See the
[Configuration Reference](../configuration.md#module2) for what each setting
does.

To continue from an earlier module1 run, also point module2 at module1's
results:

```yaml
adata: outputs/run/module1_processed.h5ad
adata_hvg: outputs/run/module1_processed_hvg.h5ad
```

`adata_hvg` is optional. Without it, module2 redoes QC, normalization, HVG
selection and PCA from scratch instead of reusing module1's.

## Step 2: Run module2

```bash
python scripts/run_pipeline.py --module 2 \
    --module2_config configs/module2_config.yaml \
    --output_dir outputs/run
```

- `--module 2`: run only module2.
- `--module2_config`: the config file from Step 1.
- `--output_dir`: module2 saves its results in a `module2/` folder inside it.

To run module1 and module2 together, use `--module 1,2` and add
`--module1_config`. module1's results are then passed to module2
automatically, so you don't set `adata` or `adata_hvg`.

## What module2 does

module2 runs four steps in order. Each step's output is passed to the next
step automatically.

1. **GRN inference.** Filters low-expressed genes and cells, converts Ensembl
   IDs to gene symbols if it finds any, normalizes the counts, and uses
   flashSCENIC to infer which TFs regulate which target genes. It writes the
   result as a square TF/gene matrix, the prior GRN.
2. **Attach the GRN.** Converts the layers into the `spliced` and `unspliced`
   layers that RNA velocity expects: `spliced` is `mature` + `ambiguous`, and
   `unspliced` is `nascent`. It then reuses module1's HVG, PCA, clustering and
   UMAP (and only recomputes them if they're missing), and attaches the GRN to
   `adata.uns["skeleton"]` as a prior structure for RegVelo.

   :::{note}
   To use `mature` alone as `spliced`, set `include_ambiguous: false` in the
   module2 config (see the
   [Configuration Reference](../configuration.md#module2)).
   :::
3. **RegVelo training.** Trains the RegVelo model (REGVELOVI) on the GPU using
   the GRN as a prior, computes RNA velocity and latent time, and plots the
   UMAP and velocity-stream figures.
4. **Key TF ranking.** Ranks the TFs in the GRN by how many genes each one
   regulates (its out-degree), and reports each TF's total degree and average
   expression.

## Check the results

The results are saved as shown below.

```text
outputs/run/module2/
├── 01_grn_inference/
│   ├── regulon_mat_processed_all_regulons.parquet  # the GRN
│   ├── GRN_TF_list.txt                             # the TFs in the GRN
│   └── regulon_mat_all_regulons.csv                # the raw flashSCENIC output
├── 02_process_add_grn/
│   └── adata_processed_velo.h5ad                   # the data with the GRN attached
├── 03_regvelo_analysis/
│   ├── adata_regvelo_output.h5ad                   # the data with velocity
│   ├── regvelo_model/                              # the trained model
│   └── figures/                                    # UMAP and velocity figures (.png)
├── 04_key_tf_identification/
│   └── key_TF_table.csv                            # the key TFs, ranked
└── pipeline_timing.txt
```

For where these sit in a full pipeline run, see the
[Output Layout](../getting-started/quick-start.md#output-layout).


## Things worth knowing

- **module3 does not use `key_TF_table.csv` automatically.** module3 normally
  docks the proteins from module1's cell-cell communication results
  (`docking_protein_list.txt`), even in a full pipeline run. To dock the key
  TFs instead, save the top ones from `key_TF_table.csv` as module3's
  `protein_list.txt` and run module3 on its own. See
  [Docking key TFs from module2](module3.md#docking-key-tfs-from-module2) for
  the steps. This only works for `species: human`, because module3 looks up
  human protein structures only.
- Step 4 does **not** read RegVelo's output. It recomputes directly from the
  original `module1_processed.h5ad` and the GRN, so
  `adata_regvelo_output.h5ad` is only for you to inspect the trajectory
  analysis afterward.

## Next

[Module 3](module3.md) docks a library of drug molecules against target
proteins on the GPU and ranks the drugs for each protein. Its targets come
from module1.
