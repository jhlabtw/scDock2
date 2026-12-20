# Module 2 — GRN + RNA Velocity

module2 takes the data processed by module1 and infers a gene regulatory
network (GRN), trains RegVelo to compute GRN-informed RNA velocity and latent
time, and identifies the key transcription factors (TFs). When it finishes
you will have the GRN, RNA velocity figures, a table of every TF's activity
(`key_TF_table_activity_global.csv`) and the list of key TFs
(`TF_list_global.txt`).

**Citing the tools:** module2 uses flashSCENIC (with SCENIC and RegDiffusion), RegVelo, scVelo, CellRank and scvi-tools, decoupler, and MyGene.info. See [References](../references.md#module2) for the papers to cite.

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
- **A GPU**, for training RegVelo and for scoring the key TFs.

## Step 1: Set the config

Open `configs/module2_config.yaml` and set `species` and the paths of the
three GRN inference files (`tf_list_path`, `feathers_path`, `motif_path`).
You can also set `class_key`, and `key_tf_method` to choose how the key TFs
are found (see Step 4 below). See the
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
4. **Key TF identification.** By default (`key_tf_method: regulon_activity`):
   - Takes the GRN that RegVelo learned in step 3. RegVelo starts from the
     prior GRN but learns how strongly, and in which direction, each TF affects
     each target gene. A TF's targets and these weights are its *regulon*.
   - Scores every TF's regulon in every cell with decoupler's univariate
     linear model (ULM). A positive score means the TF's targets follow its
     weights in that cell (the genes it activates are high, the genes it
     represses are low), so the TF's program is running. A negative score
     means the targets go the opposite way.
   - Keeps as key TFs the TFs whose program is significantly running in at
     least 10% of cells and whose own mRNA is detected in at least 10% of
     cells (`min_frac_active` and `min_frac_expressed` in the config).

   With `key_tf_method: perturbation`, it instead knocks each TF out in
   RegVelo's model, as RegVelo's own TF scanning does:
   - CellRank computes the cells' transition probabilities from the
     velocity, groups the cells into `n_states` macrostates, and keeps the
     stable ones as **terminal states**: the fates the cells end up in. You
     don't choose them; check what it picked in `terminal_states.csv`.
   - For each TF, its outgoing links in the learned GRN are set to zero,
     the velocity and each cell's probability of reaching every terminal
     state are recomputed, and compared with the unperturbed model as a ROC
     AUC. 0.5 means no change; above 0.5 means the knock-out lowers the
     chance of reaching that state, so the TF drives cells toward it.
   - TFs are ranked by their largest effect over the terminal states,
     AUC − 0.5. Key TFs are those with an effect of at least 0.03
     (`min_effect` in the config).

   This takes one to three minutes per TF: 48 TFs took about 50 minutes on
   an H100 and two hours on an RTX 4080.

   With `key_tf_method: out_degree`, it instead ranks the TFs in the prior GRN
   by how many genes each one regulates (its out-degree), and reports each
   TF's total degree and average expression, as earlier versions of module2
   did.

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
│   ├── key_TF_table_activity_global.csv            # every TF's activity, one row per TF
│   ├── TF_list_global.txt                          # the key TFs, one per line
│   ├── regvelo_refined_grn.parquet                 # the GRN RegVelo learned (TF, target, weight)
│   ├── regulon_activity_ulm_scores.parquet         # activity of every TF in every cell
│   └── regulon_activity_ulm_padj.parquet           # its adjusted p-values
└── pipeline_timing.txt                             # the GPU, CPU cores and RAM; each step's time and peak memory
```

With `key_tf_method: perturbation`, `04_key_tf_identification/` holds instead:

```text
04_key_tf_identification/
├── key_TF_table_perturbation.csv   # every TF's knock-out effect, one row per TF
├── TF_list_perturbation.txt        # the key TFs, one per line
├── terminal_states.csv             # the cells CellRank picked as each terminal state
├── perturbation_auc.csv            # AUC of every TF in every terminal state
├── perturbation_pvalues.csv        # their p-values
├── perturbation_fdr.csv            # their FDR
└── _perturbation_cache_<id>/       # finished batches, so a stopped run resumes
```

With `key_tf_method: out_degree`, `04_key_tf_identification/` holds
`key_TF_table.csv` (the TFs ranked by out-degree) instead.

### Reading the key TF table

`key_TF_table_activity_global.csv` has one row per TF:

| Column | Meaning |
| --- | --- |
| `tf_role` | `activator`, `repressor` or `mixed`, from the sign of the TF's weights in the learned GRN |
| `tf_mean_expr`, `tf_frac_detected` | the TF's own mRNA: mean expression, and the fraction of cells it is detected in |
| `mean_score`, `median_score`, `std_score`, `q10_score`, `q90_score` | the TF's activity across all cells |
| `frac_sig_positive` | fraction of cells where the TF's program is significantly running (adjusted p < 0.05, score > 0) |
| `frac_sig_negative` | fraction of cells where its targets significantly go the opposite way |
| `frac_significant` | the two above added together |
| `frac_same_sign_when_sig` | among significant cells, the fraction with the same direction as the median |

The table is sorted by `frac_significant`, which counts both directions, so a
TF near the top can be one whose targets go the opposite way in most cells.
`TF_list_global.txt` only uses `frac_sig_positive`.

Activity is read from a TF's targets, not from the TF's own mRNA, so the two
can disagree. A repressor that is doing its job (its targets are low) gets a
positive score.

### Reading the perturbation table

`key_TF_table_perturbation.csv` has one row per TF, sorted by `max_effect`:

| Column | Meaning |
| --- | --- |
| `best_terminal_state` | the terminal state whose probability the knock-out lowers the most |
| `max_effect` | AUC − 0.5 in that state |
| `auc` | the AUC itself |
| `pvalue`, `fdr` | one-sided rank-sum test in that state, and its Benjamini-Hochberg FDR over every TF and state |
| `n_significant_states` | in how many terminal states the FDR is below 0.05 |

With thousands of cells almost every TF is significant, so rank by
`max_effect`, not by `fdr`. The `min_effect` default of 0.03 comes from two
runs of the same data made before the knock-outs shared a random seed with
the baseline: below about 0.03, the TFs changed order between the runs. With
the shared seed a rerun gives the same numbers, but treat effects that small
with caution.

Before reading the ranking, check `terminal_states.csv` (the log also prints
what each terminal state is made of). CellRank keeps any macrostate that cells
rarely leave, so a small, isolated cluster such as microglia or endothelial
cells, or even a progenitor population, can become a terminal state, and the
top TFs then act on it. If that happens, try a smaller `n_states`, or remove
the cells that are not part of the trajectory before module2.

### Cell-type-specific TFs and two-condition comparisons

`KeyTFidentification.py` can also find the TFs specific to each cell type, or
the TFs whose activity differs between two conditions. module2 doesn't run
these, so run the script yourself on module2's output:

```bash
M2=outputs/run/module2

# the key TFs of each cell type
python scripts/module2/KeyTFidentification.py \
    --input $M2/03_regvelo_analysis/adata_regvelo_output.h5ad \
    --model $M2/03_regvelo_analysis/regvelo_model \
    --output_dir $M2/04_key_tf_identification \
    --label cell_type --groups all

# TFs that differ between two conditions, e.g. high vs low risk
python scripts/module2/KeyTFidentification.py \
    --input $M2/03_regvelo_analysis/adata_regvelo_output.h5ad \
    --model $M2/03_regvelo_analysis/regvelo_model \
    --output_dir $M2/04_key_tf_identification \
    --compare_key risk --compare_groups high low \
    --sample_key sample --split_by cell_type
```

The first writes `key_TF_table_activity_by_cell_type.csv` and
`TF_list_by_cell_type.txt`. The second writes
`key_TF_table_compare_risk_high_vs_low.csv` and
`TF_list_compare_risk_high_vs_low.txt`. Replace `cell_type`, `risk`, `high`,
`low` and `sample` with your own `adata.obs` column names and values.

When the condition is a label given to each patient, pass `--sample_key`.
The cells of each sample are then averaged and the samples are compared, so
each condition needs at least two samples. Without it, the cells themselves
are compared, which treats cells from the same patient as independent and
makes almost any difference look significant. See
`python scripts/module2/KeyTFidentification.py --help` for all options.

For where these sit in a full pipeline run, see the
[Output Layout](../getting-started/quick-start.md#output-layout).


## Things worth knowing

- **module3 does not use the key TFs automatically.** To dock them, see
  [Docking key TFs from module2](module3.md#docking-key-tfs-from-module2).
- By default, step 4 reads RegVelo's output (`adata_regvelo_output.h5ad` and
  the trained model), so it only scores the genes RegVelo was trained on. With
  `key_tf_method: out_degree`, step 4 instead recomputes directly from the
  original `module1_processed.h5ad` and the prior GRN.
- The two methods answer different questions. `regulon_activity` asks where
  a TF's program is running; `perturbation` asks which fate a TF pushes cells
  toward. A TF that drives every terminal state equally scores low in
  `perturbation`, because its effect is measured relative to the other
  states.
- `perturbation` computes CellRank's macrostates once per run. CellRank does
  this fastest with petsc4py and slepc4py, but they are not in the `scdock2`
  env: their conda builds conflict with module3's Uni-Dock. Without them
  CellRank uses a dense cells × cells matrix instead, which took about 15
  minutes for 12,782 cells on a busy 24-thread server and needs a few GB of
  memory (8 bytes × cells², plus copies).
- `perturbation` is only as good as RegVelo's velocity. If the velocity
  stream does not run from progenitors toward mature cells, the knock-out
  effects don't either; check `velocity_embedding_stream_class.png` first.
- The learned GRN is the same for every cell (RegVelo computes it at the
  average state of all cells), so a cell type whose regulation differs from
  the average can get misleading scores.

## Next

[Module 3](module3.md) docks a library of drug molecules against target
proteins on the GPU and ranks the drugs for each protein. Its targets come
from module1.
