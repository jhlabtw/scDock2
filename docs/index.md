# About scDock2

```{figure} _static/scdock2_flowchart.png
:alt: scDock2 pipeline overview
:width: 100%
:align: center

Overview of the scDock2 pipeline: module0 (RNA quantification), module1
(scRNA-seq analysis), module2 (RNA velocity and GRN) and module3 (molecular
docking).
```

**scDock2 is the GPU version of scDock — from single-cell data analysis to
drug prediction by docking.** It is a reproducible, four-module pipeline that
starts from raw single-cell fastq data, identifies candidate drug targets for
each cell cluster/cell type, and runs GPU-accelerated molecular docking to
produce a ranked list of drug candidates.

The four modules run in sequence, and each one is **file-in, file-out** (the
`.h5ad`/`.csv` one step writes is exactly what the next step reads). Each can
be run on its own, or chained in one command with `run_pipeline.py`:

- **module0 — RNA quantification.** Uses
  [kb-python](https://www.kallistobus.tools/) (`kb ref` / `kb count`,
  `--workflow nac`) to quantify raw fastq into a spliced/unspliced `.h5ad`.
  It does quantification only, with no QC or clustering. See the
  [Module 0 Tutorial](tutorials/module0.md).
- **module1 — scRNA-seq analysis.** Runs QC, normalization, PCA and Leiden
  clustering, then [scType](https://sctype.app) cell-type annotation, then
  [LIANA](https://github.com/saezlab/liana) cell-cell communication
  analysis, all on the GPU with
  [rapids-singlecell](https://rapids-singlecell.scverse.org/en/latest/). The
  candidate docking targets come from the LIANA output. See the
  [Module 1 Tutorial](tutorials/module1.md).
- **module2 — RNA velocity and GRN.** Infers a gene regulatory network
  (GRN) with [flashSCENIC](https://github.com/haozhu233/flashscenic), trains RegVelo for GRN-informed RNA velocity, and
  identifies key transcription factors (TFs). By default it finds them from
  the activity of their regulons in the GRN RegVelo learned
  (`TF_list_global.txt`). With `key_tf_method: perturbation`, it instead
  knocks out each TF in RegVelo's model and measures how the cells' fates
  change (`TF_list_perturbation.txt`). It uses module1's clustering result
  and needs the spliced/unspliced layer from module0. See the
  [Module 2 Tutorial](tutorials/module2.md).
- **module3 — molecular docking.** For each candidate protein from
  module1's LIANA output, downloads a receptor structure, runs a coarse
  GPU-batched global docking screen with
  [NVIDIA DiffDock NIM](https://docs.nvidia.com/nim/bionemo/diffdock/latest/),
  keeps the top poses, and runs local pose refinement on them with
  [Uni-Dock](https://github.com/dptech-corp/Uni-Dock) on the GPU to produce a
  ranked list of drug candidates. See the
  [Module 3 Tutorial](tutorials/module3.md).

## scDock2's key applications

Different combinations of modules answer different questions:

- Quantify spliced and unspliced reads from raw fastq files (module0).
- Cluster single cells, annotate cell types, and infer cell-cell
  communication between them (module1).
- Recover gene regulatory networks and GRN-informed RNA velocity, and
  identify key transcription factors (module0→1→2).
- Predict drug candidates for the targets found in cell-cell communication,
  starting from raw fastq data (module0→1→2→3).
- Predict drug candidates starting from an existing raw count matrix
  (module1→3).
- Dock the key transcription factors found by module2 (module2, then module3
  on its own). You prepare the TFs as a protein list yourself, because
  module3 doesn't take module2's results automatically, see
  [Docking key TFs from module2](tutorials/module3.md#docking-key-tfs-from-module2).

## Resources

Coming soon.

## Tool availability

The source code is available on GitHub:
[https://github.com/jhlabtw/scDock2](https://github.com/jhlabtw/scDock2).

## Citation

If you use scDock2 in your research, please cite:

```text
TODO: add citation
```

scDock2 is built on many published tools. Please also cite the tools behind
the modules you ran, which are listed in [References](references.md).

## Support

- Found a bug or have a question? [Open an issue on GitHub](https://github.com/jhlabtw/scDock2/issues).
- General discussion: [GitHub Discussions](https://github.com/jhlabtw/scDock2/discussions).

## Important resources

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Installation
:link: getting-started/installation
:link-type: doc

Set up the conda environment, the module1 GPU container, and the
credentials the pipeline needs.
:::

:::{grid-item-card} Quick start
:link: getting-started/quick-start
:link-type: doc

Choose which modules to run, run them in one command, and see what files a
run produces.
:::

:::{grid-item-card} Configuration
:link: configuration
:link-type: doc

Adjust QC thresholds, clustering, species and other parameters for each
module.
:::

:::{grid-item-card} Tutorials
:link: tutorials/module0
:link-type: doc

Step-by-step guides for each module.
:::
::::

```{toctree}
:maxdepth: 2
:caption: User Guide
:hidden:

getting-started/installation
getting-started/quick-start
configuration
references
```

```{toctree}
:maxdepth: 2
:caption: Tutorials
:hidden:

tutorials/module0
tutorials/module1
tutorials/module2
tutorials/module3
tutorials/forebrain-m0-m3
tutorials/nb-m1-m3
```
