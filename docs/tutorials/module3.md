# Module 3 — Docking

module3 has two layers, like module1: a **host-side wrapper**
(`run_module3.py`) that manages the DiffDock NIM container, and the **actual
docking pipeline** underneath it, which is itself four chained steps.

## Overview

```text
┌───────────────────────────────────────────────┐
│ run_module3.py (host, wrapper)                  │
│  docker login → start/reuse the DiffDock NIM     │
│  container → wait for /v1/health/ready →          │
│  call run_m3.py → stop the container afterward     │
│  (unless --keep-container is passed)                │
└───────────────────────┬────────────────────────┘
                         ▼
┌───────────────────────────────────────────────┐
│ m3main_script/run_m3.py (the real docking flow)  │
│                                                 │
│  Step 1: receptor_download.py  ← runs once        │
│    for each gene in protein_list.txt → download     │
│    a receptor structure                               │
│                                                 │
│  For each gene folder under protein/, loop:           │
│    Step 2: diffdock_nim_runner.py                       │
│    Step 3: extract_pose.py                                │
│    Step 4: unidock_runner.py                                │
└───────────────────────────────────────────────┘
```

## Step by step

| Step | Script | What it does |
|---|---|---|
| **1. Receptor download** | `receptor_download.py` | Reads each gene symbol from `protein_list.txt` → queries UniProt (human only, `ORGANISM_ID=9606`) → prefers an experimentally solved PDB structure with coverage **≥ 80%** (`MIN_COVERAGE=0.80`), picking the best one; falls back to an **AlphaFold DB** predicted model when no PDB qualifies. Saves to `protein/<gene>/*.pdb` and writes a summary CSV recording whether each gene used a PDB or AlphaFold. |
| **2. DiffDock NIM batch docking** | `diffdock_nim_runner.py` | For each gene: batches every `.sdf` ligand in `DRUG_FOLDER` (30 per batch by default, `--batch-size`) and submits them to DiffDock NIM's HTTP API (`/molecular-docking/diffdock/generate`), requesting 10 poses per ligand by default (`--num-poses`). Existing, valid batch JSON files are skipped (resumable), and each batch's raw response is saved as `batch_NNNNNN.json`. |
| **3. Extract top 20% poses** | `extract_pose.py` | Takes each ligand's **rank-1 pose** (its highest-confidence pose) and `position_confidence` from every batch JSON; after validating the format, sorts by confidence **highest first**, keeps only the **top 20%** (`TOP_PERCENT=0.20`), writes each as `<ligand_id>_rank1.sdf`, and outputs a ranked CSV — all into `top20_rank1/`. |
| **4. Uni-Dock local refinement** | `unidock_runner.py` | Converts the receptor PDB to `.pdbqt` with `unidocktools proteinprep`, prepares ligands with `unidocktools ligandprep`; for each surviving DiffDock pose, computes a **local search box** centered on that pose's coordinates (refining around the binding site DiffDock already predicted, not a blind search of the whole protein); then runs GPU `unidock --local_only --scoring vina --num_modes 1` in batches for local refinement, producing a final, locally-optimized pose and Vina score per ligand. |

Each gene runs the full step 2→3→4 loop independently, one after another;
only step 1 (receptor download) fetches every gene at once. (Setting
`SCDOCK_M3_PREFETCH=1` overlaps the next gene's DiffDock with the current
gene's steps 3–4 — see "Running without Docker" below for when that's
worth it.)

## Worth noting

- Steps 2→3→4 form a funnel: DiffDock does a coarse pass (blind search +
  scoring) over every ligand, and only the top 20% by confidence go on to the
  more expensive, locally-focused GPU refinement in Uni-Dock — this avoids
  paying for local optimization on every single ligand.
- A gene that fails — no PDB or AlphaFold structure found, more than one PDB
  file, or any of steps 2–4 failing — is **skipped**, and the remaining genes
  keep running. Skipped genes and the reason for each are printed at the end
  and written to the timing summary. module3 only exits with an error if
  **every** gene fails (or if step 1, the receptor download, fails).

## Running it

`run_module3.py` is the entry point normally used (it manages the container
for you):

```bash
python scripts/module3/run_module3.py --config configs/module3_config.yaml
```

What it does, so you don't have to set the container up by hand:

1. `docker login nvcr.io` using `NGC_API_KEY` (from `--config`, or the
   `NGC_API_KEY` environment variable).
2. Starts the DiffDock NIM container if it isn't already running (a no-op,
   not a restart, if it's already up — avoids paying model-load time every
   run).
3. Waits for the container's `/v1/health/ready` to report ready.
4. Runs `m3main_script/run_m3.py --project PROJECT_FOLDER --drug-folder DRUG_FOLDER`.
5. Stops the DiffDock NIM container afterward, releasing its GPU VRAM — this
   runs even if step 4 fails. Pass `--keep-container` to skip this (e.g. if
   you're about to run module3 again right away and want to skip re-paying
   the model-load time); note that leaving it running risks GPU OOM in
   later module1/module2 GPU work, or another module3 run, on a single-GPU
   machine.

`PROJECT_FOLDER`/`DRUG_FOLDER` come from `--config` by default;
`--project`/`--drug-folder` override them on the command line.

## Running without Docker (HPC / Slurm)

On a cluster where jobs already run inside a container (e.g. Slurm + Pyxis)
there is no `docker` CLI, so `run_module3.py` can't start NIM itself. Start a
DiffDock NIM instance yourself on the **same node** (e.g. as its own Slurm
job), then set these before running module3:

| Variable | Default | Effect |
|---|---|---|
| `SCDOCK_MODULE3_EXTERNAL_NIM` | unset | Any non-empty value skips `docker login`, starting NIM and stopping it afterward. `NGC_API_KEY` is then not required. |
| `SCDOCK_DIFFDOCK_NIM_BASE_URL` | `http://localhost:8000` | Where the external NIM listens. Use another port when 8000 may be taken by another user on a shared node. |
| `SCDOCK_M3_PREFETCH` | `0` | `1` runs the next gene's DiffDock while the current gene runs pose extraction and Uni-Dock. |

```bash
export SCDOCK_MODULE3_EXTERNAL_NIM=1
export SCDOCK_DIFFDOCK_NIM_BASE_URL=http://localhost:8010
python scripts/module3/run_module3.py --config configs/module3_config.yaml
```

Notes:

- Only change `SCDOCK_DIFFDOCK_NIM_BASE_URL` together with
  `SCDOCK_MODULE3_EXTERNAL_NIM`. In Docker mode the wrapper always starts its
  own container on port 8000, so a different URL would make it wait for the
  wrong address until the 30-minute readiness timeout.
- Leave `SCDOCK_M3_PREFETCH` off on a single GPU. Prefetching only speeds
  things up when NIM has its own GPU; on one GPU, NIM and Uni-Dock compete for
  the same card (risking out-of-memory errors), and because genes overlap,
  per-gene times no longer add up to the total run time.

## Config reference

See the [Configuration Reference](../configuration.md#module3) for the full
field list.

## Next

See [Output Layout](../outputs.md) for where the final docking results land.
