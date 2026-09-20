# About scDock2

scDock2 reorganizes the original scDock workflow into a set of reproducible,
independently runnable scripts: starting from single-cell data, it identifies
candidate targets for each cell cluster/cell type, then runs GPU-accelerated
docking to produce a ranked list of drug candidates.

## Directory Layout

```text
scDock2/
├── scripts/
│   ├── module0/
│   │   ├── run_module0.py
│   │   └── run_module0_fresh_machine_test.md   # step-by-step guide for running module0 alone on a fresh machine
│   ├── module1/
│   │   ├── run_module1.py    # wrapper: talks to the GPU container, does no analysis itself
│   │   ├── scDock2_gpu.py    # the actual implementation (runs inside docker-compose.gpu.yaml)
│   │   ├── functions/        # shared logic used by scDock2_gpu.py (load_qc / dr_cluster /
│   │   │                     #   sctype_scoring / annotation / run_liana / plotting ...)
│   │   ├── sctype_marker_db.xlsx
│   │   └── GPU_ENVIRONMENT.md  # details of module1's GPU container and why versions are pinned
│   ├── module2/
│   │   ├── run_module2.py     # chains the 4 scripts below (each run as its own subprocess)
│   │   ├── GRNinference.py
│   │   ├── processDataAddGRN.py
│   │   ├── RegVelo_analysis.py
│   │   └── KeyTFidentification.py
│   ├── module3/
│   │   ├── run_module3.py     # wrapper: docker login + start the DiffDock NIM container,
│   │   │                      #   wait for it to be ready, then call m3main_script/run_m3.py
│   │   └── m3main_script/     # the actual docking scripts, independent of environment.yml
│   │       ├── run_m3.py              # entry point: --project / --drug-folder
│   │       ├── receptor_download.py   # protein_list.txt → download receptor structures
│   │       ├── unidock_runner.py      # Uni-Dock GPU docking
│   │       ├── diffdock_nim_runner.py # NVIDIA BioNeMo DiffDock NIM docking
│   │       ├── extract_pose.py        # pick top poses/scores from the docking results
│   │       ├── env.yml                # module3's own conda environment (scdock2-m3)
│   │       └── prepare.txt            # data layout and how to run manually
│   └── run_pipeline.py   # chains module0~3 into one full run, lives under scripts/
├── configs/                  # one YAML config per module (module0~3)
├── examples/
│   └── toy_dataset/README.md # download + checksum verification for the toy dataset
├── environment.yml           # shared conda environment (module0/1(wrapper)/2/3; module1's analysis and module3's docking are NOT in here)
├── docker-compose.gpu.yaml   # module1's dedicated GPU container, independent of environment.yml (see the header comment in that file)
└── LICENSE
```

`scripts/` has no package-style layering — each module is one folder of flat
`.py` files, with function logic and the CLI (`argparse` + `main()`) in the
same file, so `python scripts/moduleN/run_moduleN.py --help` is enough to see
how to use it — the same style module2's `GRNinference.py`/`RegVelo_analysis.py`
already had. The two exceptions are module1 (wrapper + the in-container
`scDock2_gpu.py`/`functions/`, the only place with an `__init__.py`) and
module3 (`run_module3.py` is itself a wrapper; the real docking pipeline lives
in `m3main_script/`), see [Extending a Module](extending.md).

## Pipeline at a Glance

The four modules run in sequence, and each one is **file-in, file-out**. See
the [Pipeline Overview](pipeline-overview.md) for a full walkthrough of what
each module does and how `--module` selections wire together.
