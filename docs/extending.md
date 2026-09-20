# Extending a Module

module0/2 are the same shape: a set of pure functions (independently
testable/replaceable) plus a `parse_args()`/`main()` CLI, all running inside
the single `environment.yml` environment. module2's GRN/RegVelo chaining is
already a real, working implementation. To extend module0/module2:

1. Implement the function directly in the corresponding `run_moduleN.py`.
2. If the parameter shape changes, update the matching
   `configs/moduleN_config.yaml` to match.

**module1 and module3 are the exceptions** — they are not "a set of pure
functions", they're wrappers:

- `run_module1.py` does no analysis itself. It starts the GPU container
  defined by `docker-compose.gpu.yaml`, runs `scDock2_gpu.py` inside it, and
  copies the results back out to `-o`. This is because it needs
  rapids-singlecell and other RAPIDS packages, whose versions directly
  conflict with module2's regvelo/scvi-tools/torch pins (see the header of
  `environment.yml`) — they can't coexist in one Python environment, so a
  container is the only way to keep them apart. To change module1's analysis
  logic, edit `scDock2_gpu.py`/`functions/`, not `run_module1.py` —
  `run_module1.py` only needs to change when you're changing how the
  container is started or how output files are handled.
- `run_module3.py` doesn't do the docking itself either. It `docker login`s /
  starts the DiffDock NIM container, waits for it to be ready, then calls
  `m3main_script/run_m3.py` (which has its own `env.yml` environment — see
  `scripts/module3/m3main_script/prepare.txt`). To change the docking logic
  itself, edit the scripts under `m3main_script/`, not `run_module3.py` —
  `run_module3.py` only needs to change when you're changing how the
  container is started.
