# Module 2 — GRN + RNA Velocity

module2 takes the data processed by module1 and infers a gene regulatory
network (GRN), trains RegVelo to compute GRN-informed RNA velocity and latent
time, and ranks the network's transcription factors (TFs). When it finishes
you will have the GRN, RNA velocity figures, and `key_TF_table.csv`, a
ranked list of key TFs.

**Citing the tools:** module2 uses flashSCENIC (with SCENIC and RegDiffusion), RegVelo, scVelo, CellRank and scvi-tools, and MyGene.info. See [References](../references.md#module2) for the papers to cite.

## What you need

- **module1's output.** `module1_processed.h5ad` (raw counts, the full gene
  set, and the clustering labels), passed with `--adata`. Optionally
  `module1_processed_hvg.h5ad` too, passed with `--adata-hvg`.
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

## Step 2: Run module2

```bash
python scripts/module2/run_module2.py \
    --adata module1_processed.h5ad \
    --adata-hvg module1_processed_hvg.h5ad \
    --config configs/module2_config.yaml \
    --output_dir results/module2
```

- `--adata`: the file you gave to module1 with `-o`.
- `--adata-hvg`: the file you gave to module1 with `--output-hvg`.
- `--config`: the config file from Step 1.
- `--output_dir`: the folder where module2 saves all its results.

`--adata` is optional: leave it out (for example when running module2
standalone, or as the first module in `run_pipeline.py`'s `--module`
selection) and `adata` is read from `--config` instead. `--adata-hvg` is
also optional: leave it out and the second step falls back to `--adata`,
redoing QC, normalization, HVG selection and PCA from scratch instead of
reusing module1's.

## What module2 does

`run_module2.py` runs four scripts in order, each as its own subprocess. Each
step's output is passed to the next step automatically.

1. **GRN inference** (`GRNinference.py`). Filters low-expressed genes and
   cells, converts Ensembl IDs to gene symbols if it finds any, normalizes
   the counts, and uses flashSCENIC to infer which TFs regulate which target
   genes. It writes the result as a square TF/gene matrix, the prior GRN.
2. **Attach the GRN** (`processDataAddGRN.py`). Converts the layers into the
   `spliced` and `unspliced` layers that RNA velocity expects: `spliced` is
   `mature` + `ambiguous`, and `unspliced` is `nascent`. Set
   `include_ambiguous: false` to use `mature` alone as `spliced`. It then
   reuses module1's HVG, PCA, clustering and UMAP (and only recomputes them if
   they're missing), and attaches the GRN to `adata.uns["skeleton"]` as a
   prior structure for RegVelo.
3. **RegVelo training** (`RegVelo_analysis.py`). Trains the RegVelo model
   (REGVELOVI) on the GPU using the GRN as a prior, computes RNA velocity and
   latent time, and plots the UMAP and velocity-stream figures.
4. **Key TF ranking** (`KeyTFidentification.py`). Ranks the TFs in the GRN
   by how many genes each one regulates (its out-degree), and reports each
   TF's total degree and average expression.

## Check the results

The results are saved as shown below.

```text
<your --output_dir>/
├── 01_grn_inference/
│   ├── regulon_mat_processed_all_regulons.parquet    the GRN
│   ├── GRN_TF_list.txt                               the TFs in the GRN
│   └── regulon_mat_all_regulons.csv                  the raw flashSCENIC output
├── 02_process_add_grn/
│   └── adata_processed_velo.h5ad                     the data with the GRN attached
├── 03_regvelo_analysis/
│   ├── adata_regvelo_output.h5ad                     the data with velocity
│   ├── regvelo_model_human/                          the trained model
│   └── figures/                                      five .png figures (UMAP and velocity plots)
├── 04_key_tf_identification/
│   └── key_TF_table.csv                              the key TFs, ranked
└── pipeline_timing.txt
```

For where these sit in a full pipeline run, see the
[Output Layout](../getting-started/quick-start.md#output-layout).


## Things worth knowing

- **module3 does not use `key_TF_table.csv` automatically.** module3 only
  takes module1's LIANA output (`docking_protein_list.txt`), even in a full
  pipeline run. `key_TF_table.csv` is a separate ranking of the important TFs
  in the regulatory network. To dock these TFs, prepare them as your own
  protein list and run module3 on its own, see
  [Docking key TFs from module2](module3.md#docking-key-tfs-from-module2).
- Step 4 does **not** read RegVelo's output. It recomputes directly from the
  original `--adata` and the GRN, so `adata_regvelo_output.h5ad` is only for
  you to inspect the trajectory analysis afterward.
- The trained model folder is always named `regvelo_model_human`, even when
  `species` is `mouse`.

## Next

`key_TF_table.csv` is not passed on to another module automatically. The one
thing you can do with it next is to dock the key TFs with
[module3](module3.md), which takes a list of gene symbols. In short:

1. Save the top TFs as `protein_list.txt` in a new folder. The first column of
   `key_TF_table.csv` is `gene_name`, sorted from the most important TF down, so
   this takes the top 20:

   ```bash
   mkdir -p my_tf_project
   cut -d, -f1 results/module2/04_key_tf_identification/key_TF_table.csv        | tail -n +2 | head -20 > my_tf_project/protein_list.txt
   ```

2. Set `PROJECT_FOLDER` in `configs/module3_config.yaml` to that folder (and
   `DRUG_FOLDER` to your drugs), then run module3 on its own.

The steps in full, and why module3 has to be run on its own, are in
[Docking key TFs from module2](module3.md#docking-key-tfs-from-module2).
module3 only looks up **human** protein structures, so this works for data run
with `species: human`. The gene symbols of a mouse run are mouse symbols, which
module3 can't use.
