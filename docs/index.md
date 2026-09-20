# scDock2

**The GPU version of scDock — from single-cell data analysis to drug prediction by docking.**

scDock2 is a reproducible, four-module pipeline that starts from raw
single-cell fastq data, identifies candidate drug targets for each cell
cluster/cell type, and runs GPU-accelerated molecular docking to produce a
ranked list of drug candidates.

## Key Features

- **GPU-accelerated single-cell analysis** — QC, clustering and cell-type
  annotation via rapids-singlecell, end to end on the GPU.
- **LIANA-driven target discovery** — candidate docking targets come from
  cell-cell communication analysis, not a generic gene list.
- **GRN-informed RNA velocity** — flashSCENIC + RegVelo recover regulatory
  structure and trajectory information from the same data.
- **NVIDIA DiffDock NIM + Uni-Dock docking** — a coarse GPU-batched screen
  followed by local GPU refinement of the best poses.
- **File-in, file-out modules** — every module (module0~3) is independently
  runnable and testable, or chainable in one command with `run_pipeline.py`.

## Citation

If you use scDock2 in your research, please cite:

```text
TODO: add citation
```

## Support

- Found a bug or have a question? [Open an issue on GitHub](https://github.com/jhlabtw/scDock2/issues).
- General discussion: [GitHub Discussions](https://github.com/jhlabtw/scDock2/discussions).

```{toctree}
:maxdepth: 2
:caption: User Guide
:hidden:

about
getting-started/installation
getting-started/quick-start
pipeline-overview
configuration
outputs
extending
```

```{toctree}
:maxdepth: 2
:caption: Tutorials
:hidden:

tutorials/module0
tutorials/module1
tutorials/module2
tutorials/module3
tutorials/full-pipeline
```
