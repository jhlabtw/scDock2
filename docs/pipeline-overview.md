# Pipeline Overview

The four modules run in sequence, and each one is **file-in, file-out** (the
`.h5ad`/`.csv` one step writes is exactly what the next step's `-i`/`--adata`
reads). Each can be run independently, or chained in one shot with
`run_pipeline.py`:

1. **module0** (`run_module0.py`) — uses
   [kb-python](https://www.kallistobus.tools/) (`kb ref` / `kb count`,
   `--workflow nac`) to quantify raw fastq into a spliced/unspliced `.h5ad`
   (quantification only, no QC/clustering; see the
   [Module 0 Tutorial](tutorials/module0.md))
2. **module1** (`run_module1.py`) — runs single-cell analysis on module0's
   AnnData: QC → normalize → PCA → Leiden clustering → scType cell-type
   annotation → LIANA cell-cell communication analysis (GPU/rapids-singlecell;
   the real implementation is `scDock2_gpu.py`, and `run_module1.py` just
   wraps it in the same `-i/-o/--config` CLI as the other modules; see the
   [Module 1 Tutorial](tutorials/module1.md)). module2 only consumes its
   clustering result — annotation/LIANA are extra outputs, see
   [Output Layout](outputs.md)
3. **module2** (`run_module2.py`) — four scripts that actually do the work
   (`GRNinference.py` infers a GRN with flashSCENIC →
   `processDataAddGRN.py` attaches the prior GRN →
   `RegVelo_analysis.py` trains REGVELOVI for GRN-informed RNA velocity →
   `KeyTFidentification.py` ranks the GRN's TFs by out_degree/degree/mean
   expression, producing `key_TF_table.csv`), each run as its own
   **subprocess** (to keep flashscenic/regvelo/scvi — heavy, sometimes
   conflicting packages — out of the same process), chained together by
   `run_module2.py`. See the [Module 2 Tutorial](tutorials/module2.md)
4. **module3** (`run_module3.py`) — the candidate target-gene list actually
   comes from module1's LIANA output (`docking_protein_list.txt`, see
   [Output Layout](outputs.md)), not module2's `key_TF_table.csv`.
   `run_module3.py` first `docker login`s / starts the DiffDock NIM container
   and waits for it to be ready, then runs `m3main_script/run_m3.py`: for
   each candidate protein, download a receptor structure → batch-dock the
   entire ligand library with DiffDock NIM → keep the top 20% poses →
   refine locally with Uni-Dock on the GPU. See the
   [Module 3 Tutorial](tutorials/module3.md)

## Can `--module` be any combination?

`run_pipeline.py`'s `--module` accepts any subset at the CLI level, but
whether it actually runs — and produces something meaningful — depends on
three rules:

1. **`--module` itself accepts any non-empty subset** — `--module 0,3`,
   `--module 1,3`, `--module 2` all pass parsing.
2. **Execution order is always fixed at 0→1→2→3**, regardless of the order
   you type them in.
3. **Auto-wiring only kicks in for consecutively selected modules:**
    - module1's input is only auto-wired from module0's output when
      **module0 is also in this selection**. Otherwise you must set
      `Load_QC_input_files` (+ `Load_QC_input_type`) in `--module1_config`
      yourself.
    - module2's `--adata`/`--adata-hvg` are only auto-wired when
      **module1 is also in this selection**. Otherwise set `adata` in
      `--module2_config` yourself.
    - module3 is a special case: what it actually needs wired in is
      **module1**'s `docking_protein_list.txt` (not module2's!) — its
      `PROJECT_FOLDER` is only built for you automatically when
      **module1 is also in this selection**. Even selecting
      `--module 2,3` (module2 and module3 adjacent) wires nothing in,
      because the check is "is module1 selected", not "is module2
      selected".

There's no cross-module semantic validation — whether a manually-specified
file's *format* is actually correct isn't checked here; an error only
surfaces once that module's own script is partway through running.
