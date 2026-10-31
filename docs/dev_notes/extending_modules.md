# Extending the modules

Developer note. This folder is excluded from the published documentation
(`exclude_patterns` in `docs/conf.py`).

The modules are not all built the same way. Before you change one, check which
file actually holds its logic.

## module0 and module2: plain scripts in the `scdock2` env

Both run directly in the `scdock2` conda env (`environment.yml`).

- **module0.** [`scripts/module0/run_module0.py`](../../scripts/module0/run_module0.py)
  is a set of plain functions (`build_reference_index`, `run_kb_count`,
  `quantifyRNA`, ...) plus a `parse_args()`/`main()` CLI, all in one file. Change
  the functions there.
- **module2.** [`scripts/module2/run_module2.py`](../../scripts/module2/run_module2.py)
  only chains four scripts, each run as its own subprocess:
  `GRNinference.py`, `processDataAddGRN.py`, `RegVelo_analysis.py` and
  `KeyTFidentification.py`. The analysis lives in those four scripts, so change
  them, not `run_module2.py`.

If a change adds, removes or renames a parameter, update the matching
`configs/moduleN_config.yaml` and `docs/configuration.md` too.

## module1 and module3: wrappers around a container

These two are wrappers, not a set of plain functions.

- **module1.** [`scripts/module1/run_module1.py`](../../scripts/module1/run_module1.py)
  does no analysis itself. It starts the GPU container defined in
  `docker-compose.gpu.yaml`, runs
  [`scripts/module1/scDock2_gpu.py`](../../scripts/module1/scDock2_gpu.py) inside
  it, and copies the results back to `-o`. The container is needed because
  rapids-singlecell and the other RAPIDS packages conflict with module2's
  regvelo/scvi-tools/torch pins (see the header of `environment.yml`), so they
  can't share one Python environment.
  - To change module1's analysis, change `scDock2_gpu.py` and
    `scripts/module1/functions/`.
  - Change `run_module1.py` only to change how the container is started or how
    the output files are handled.
- **module3.** [`scripts/module3/run_module3.py`](../../scripts/module3/run_module3.py)
  does no docking itself. It logs in to nvcr.io, starts the DiffDock NIM
  container, waits for it to be ready, and then runs
  [`scripts/module3/m3main_script/run_m3.py`](../../scripts/module3/m3main_script/run_m3.py)
  with the same Python (`sys.executable`), so in the `scdock2` env. The steps a
  user can run by hand are in `m3main_script/prepare.txt`.
  - To change the docking itself, change the scripts in `m3main_script/`.
  - Change `run_module3.py` only to change how the NIM container is started.

## Stale files in `m3main_script/`

module3 used to run in its own `scdock2-m3` conda env, defined in
`m3main_script/env.yml`. Its dependencies have since been merged into
`environment.yml`, and `run_module3.py` runs `run_m3.py` in the `scdock2` env.
`env.yml` is no longer used, and the line in `prepare.txt` that says the
pipeline uses `scdock2_m3` is out of date.
