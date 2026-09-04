# module1's GPU environment

module1 is not installable via `environment.yml` — it needs rapids-singlecell, cuML,
cuGraph and CuPy, which come from a RAPIDS container rather than from PyPI, and their
versions directly conflict with module2's regvelo/scvi-tools/torch pins (see
`environment.yml`'s header). `docker-compose.gpu.yaml` in the repository root is that
container.

`scripts/module1/run_module1.py` drives this itself — it starts the container, runs
`scripts/module1/scDock2_gpu.py` inside it, and copies the result back to
whatever `-o` path you gave it. This is the normal way to run module1; the manual
commands further down are for running the GPU pipeline directly instead (e.g. to debug the
environment itself, or to hand it a config `run_module1.py` doesn't have a flag for, like
`DR_Cluster_representation_method: "scvi"`).

## Running module1 the normal way

You never `docker exec` by hand for this — `run_module1.py` does it for you. Run it from
the host, from anywhere, with `-o`/`--output-hvg`/`--config` as ordinary host paths:

```bash
python scripts/module1/run_module1.py \
  -o outputs/module1_processed.h5ad \
  --output-hvg outputs/module1_processed_hvg.h5ad \
  --config /path/to/your_config.yaml
```

Add `-i module0_raw.h5ad` when chaining after module0 (the usual case — see
`run_module1.py`'s own docstring). Without `-i` (module1 run standalone, e.g. straight off
raw 10x data, or as the first module in `run_pipeline.py --module`), the config's own
`Load_QC_input_files`/`Load_QC_input_type` are used instead:

```yaml
Load_QC_input_files: "./<dataset>/raw10x"   # host-relative, absolute, or already /work.../data... -- see below
Load_QC_input_type: "10x"                   # "10x" for one sample dir, "multi10x" for a dir of per-sample subdirs, or "h5"/"txt"/"h5ad"
```

`Load_QC_input_files` can be written the ordinary, host-relative or host-absolute way (not
just the container's `/work/...`/`/data/...` form) — `run_module1.py` translates it,
provided it resolves under this repo (→ `/work`) or under `$SCDOCK_DATA`/`./data`
(→ `/data`), the only two directories `docker-compose.gpu.yaml` mounts in. A path outside
both is refused up front with a clear error rather than failing inside the container.
For a non-`h5ad` input type, `scDock2_gpu.py` also writes a full-gene, pre-HVG raw-counts
snapshot (`adata_raw_counts_full.h5ad`) into `output_dir`, which `run_module1.py` reads
back to build `-o`'s raw-counts output — there's no single host-readable "original" file
for 10x/multi10x/h5/txt the way there is for h5ad, so this is how that recovery step
still works for them.

If your data lives outside this repo, point `$SCDOCK_DATA` at wherever it actually is
*before* the container is (re)started:

```bash
export SCDOCK_DATA=/path/to/your/data   # e.g. the directory holding <dataset>/raw10x
```

`$SCDOCK_DATA` is only read when the container's volumes are set up — changing it does
**not** remount an already-running container. If one is already up under a different (or no)
`$SCDOCK_DATA`, bring it down first so `run_module1.py`'s own `up -d --wait` recreates it
with the new mount:

```bash
docker compose -f docker-compose.gpu.yaml down
```

## Running the GPU pipeline directly (debugging / flags `run_module1.py` has none for)

```bash
export SCDOCK_DATA=/path/to/your/data
docker compose -f docker-compose.gpu.yaml up -d
docker compose -f docker-compose.gpu.yaml exec backend bash

# inside the container
SCDOCK_CONFIG=/work/scripts/module1/config.yaml \
    python -u /work/scripts/module1/scDock2_gpu.py
```

The repository mounts at `/work` and your data read-only at `/data`. First start pulls the
image and installs the pinned pip set, which takes roughly five minutes — this happens
once per container *start*, not per run, so leaving the container up between runs
(`restart: unless-stopped`, no `down`) is what keeps `run_module1.py` fast on repeat calls.

## Verified stack

| Component | Version |
| --- | --- |
| Base image | `rapidsai/notebooks:25.10-cuda12-py3.12` |
| RAPIDS / cuGraph / cuML | 25.10 |
| CuPy | 13.6.0 |
| rapids-singlecell | 0.14.0 |
| scanpy / anndata / numpy | 1.11.1 / 0.11.4 / 2.2.6 |
| igraph / leidenalg | 1.0.0 / 0.12.0 |
| LIANA / harmonypy | 1.8.1 / 2.0.0 |
| torch (scVI branch) | 2.11.0+cu128 |
| scvi-tools (scVI branch) | 1.5.0.post1 |
| Driver this was verified against | 565.57.01 (caps at CUDA 12.7) |
| GPU | H100 / L40S |

This is a **separate, self-contained environment from `environment.yml`** — module0/2/3
never see these versions, and this container never sees module2's regvelo/scvi-tools/torch
pins. Do not try to reconcile the two into one environment: regvelo requires
`scvi-tools<1.2.1` and `torch<2.6.0`, which this container's `torch==2.11.0+cu128` /
`scvi-tools==1.5.0.post1` directly violate — see `environment.yml`'s header.

## The four pins that are not cosmetic

Each of these was a failure before it was a pin.

**1. RAPIDS 25.10, not 25.06.** rapids-singlecell 0.14.0 calls
`Graph.from_cudf_edgelist(vertices=...)`; cugraph 25.06 has no such keyword and raises
`TypeError: from_cudf_edgelist() got an unexpected keyword argument`. Both `rsc.tl.leiden`
and `rsc.tl.louvain` route through that call, so on 25.06 there is no working GPU
clustering path and `DR_Cluster_leiden_backend` has to be forced to `"cpu"`. If you are
stuck on RAPIDS < 25.10, set that key to `"cpu"` — the pipeline then runs igraph on the
GPU-built graph, correct but about 30× slower for the clustering step (1.92 s → 57.83 s on
208,501 cells at 50 PCs).

**2. A `cuda12` tag, not `cuda13`.** Driver 565.57.01 supports up to CUDA 12.7, so every
`cuda13` image fails to initialise. This is also the real reason torch must be a cu12
build, and it is a driver constraint rather than a package one — on a newer driver the
cuda13 line may work, but nothing here has been tested on it.

**3. `torch==2.11.0+cu128` with `LD_PRELOAD`.** PyPI's default torch pulls cu13 wheels.
They install, then `libtorch_cuda.so` looks for a newer NCCL than the RAPIDS conda NCCL
exports. The symptom misleads: two NCCL copies coexist and whichever loads first wins, and
because `anndata` imports torch eagerly, importing anndata first succeeded while importing
cugraph first crashed. Pinning `2.11.0+cu128` and preloading torch's own NCCL makes both
stacks share one NCCL build. Only a `DR_Cluster_representation_method: "scvi"` run needs
torch, but anndata's eager import means the trap fires on the plain PCA path too once torch
is installed at all.

**4. `igraph==1.0.0` here, `python-igraph==0.11.8` in the CPU pipeline's own requirements
(not part of this repo — see the upstream `scdock2-gpu-pipeline` project).** Not an
inconsistency across projects. The CPU pipeline calls scanpy's Leiden with
`n_iterations=-1` (run to convergence), which is roughly 14× slower on igraph 1.0.0 than
on 0.11.x. This GPU container never makes that call — cuGraph Leiden takes a fixed
`n_iterations` — so it can carry 1.0.0, which is what `leidenalg==0.12.0` requires.

## Reproducibility bound: scale-dependent, and worse than it first looks

Pinning versions is not enough to reproduce a GPU run exactly, and how far off it lands
depends on how many cells there are. Measured upstream, all with identical code, config,
image digest, package versions and driver:

| dataset | cells | clusters, two independent runs | leiden ARI |
| --- | --- | --- | --- |
| kidney GSE218563 | 31,115 | 33 vs 33 | **1.0000** |
| LUAD lung GSE131907 | 95,461 | 38 vs 38 | **1.0000** |
| LUAD full GSE131907 | 208,501 | 42 vs 40 | 0.9671 |
| COVID E-MTAB-10026 | 646,275 | **30 vs 39** | **0.8582** |

Below about 100k cells cuGraph Leiden reproduces exactly here. At 208k it drifts a little.
At 646k it is not close: a nine-cluster difference and 14% of pairs disagreeing, from two
runs launched minutes apart inside the same container.

Do not treat cluster counts as exact at several hundred thousand cells. Anything that must
be compared between two conditions should come from a single clustering, scored twice,
rather than from two runs. When a run has to be bit-reproducible, set
`DR_Cluster_leiden_backend: "cpu"` in the config — igraph runs to convergence and is
deterministic, at roughly 30x the clustering cost.

## Verifying the box

After the container comes up:

```python
import cugraph, cuml, cupy, rapids_singlecell as rsc, scanpy as sc
print(cugraph.__version__, cuml.__version__, cupy.__version__, rsc.__version__, sc.__version__)
import cugraph.structure.graph_classes as g   # 25.10 check
import inspect; print("vertices" in inspect.signature(
    __import__("cugraph").Graph().from_cudf_edgelist).parameters)   # must be True
import torch; print(torch.__version__, torch.cuda.is_available())   # scVI config only
```

`vertices` printing `False` means the image is older than 25.10 and GPU clustering will
fail; set `DR_Cluster_leiden_backend: "cpu"`.
