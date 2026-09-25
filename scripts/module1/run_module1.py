#!/usr/bin/env python
"""module1: single-cell analysis on module0's raw AnnData.

Input : the raw, concatenated AnnData `run_module0.py` produces
        (spliced/unspliced layers, un-QC'd).
Output: two AnnData files, both QC-filtered to the same cells/genes and both
        carrying the same clustering/annotation/UMAP in .obs/.obsm -- they
        only differ in what .X (and the gene set) holds:
          -o           : .X is RAW counts, full QC-surviving gene set.
                         GRNinference.py and KeyTFidentification.py read this
                         one -- they run their own normalize_total + log1p
                         and need every gene, not just the HVGs.
          --output-hvg : .X is log1p-normalized + HVG-subset + scaled, with
                         PCA/neighbors/UMAP already computed -- this is
                         scDock2_gpu.py's own, untouched output.
                         processDataAddGRN.py reads this one so it can reuse
                         module1's log1p/HVG/PCA instead of recomputing them.
        LIANA cell-cell communication results and the rest of module1's
        artifacts land alongside -o as well (see step 4 below); module2/3
        don't consume them.

This module is a thin wrapper, not an implementation: the actual pipeline
is `scDock2_gpu.py` (rapids-singlecell — QC -> normalize ->
PCA -> Leiden -> scType annotation -> LIANA), which needs a RAPIDS
environment that cannot coexist with module2's regvelo/scvi-tools/torch
pins in one Python (see ../../environment.yml's header) and so runs in
its own container instead, defined by ../../docker-compose.gpu.yaml.

What this wrapper does, so the caller never has to think about any of
that:
  1. starts the GPU container if it isn't already running (a no-op, not a
     rebuild, if it's already up — see docker-compose.gpu.yaml)
  2. stages -i (when given) and a resolved copy of --config under a
     directory the container can see (docker-compose.gpu.yaml only mounts
     this repo, ./data and ./runs — not arbitrary host paths)
  3. runs scDock2_gpu.py inside the container via `docker compose exec`
  4. moves the resulting annotated .h5ad to -o, and copies everything
     else the run produced (markers, scType scores, LIANA tables/figures,
     docking_protein_list.csv, ...) next to -o for inspection

Set SCDOCK_MODULE1_CONDA_ENV to run scDock2_gpu.py natively via `conda run` instead of
steps 1 and 3 above -- for hosts with no Docker (e.g. a Slurm/Pyxis job) where that
conda env already has the GPU stack installed directly. See NATIVE_CONDA_ENV below.

-i is optional: omit it (e.g. running module1 standalone, or as the first
module in run_pipeline.py's --module selection, with no module0 output to
hand it) and Load_QC_input_files/Load_QC_input_type are read from --config
instead — see configs/module1_config.yaml. Nothing stages that path into
the container in that case, so it's translated in place instead (see
_resolve_config_input_path): write it the ordinary, host-relative way and
it just has to resolve under /work (this repo) or /data (mounted from
./data or $SCDOCK_DATA) for the container to see it.
Load_QC_input_type can then be any format scDock2_gpu.py itself reads --
"h5ad", "10x", "multi10x", "h5" or "txt" -- not just "h5ad": for the raw
10x-family formats, scDock2_gpu.py writes its own full-gene, pre-HVG
raw-counts snapshot (adata_raw_counts_full.h5ad) into output_dir, which this
wrapper reads back for the raw-counts recovery step described above instead
of re-reading the original 10x/h5/txt files itself.

Example:
    python run_module1.py -i module0_raw.h5ad -o module1_processed.h5ad \\
        --output-hvg module1_processed_hvg.h5ad \\
        --config configs/module1_config.yaml
"""

from __future__ import annotations

import argparse
import logging
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import yaml

logger = logging.getLogger(__name__)

REPO_ROOT = Path(__file__).resolve().parents[2]
COMPOSE_FILE = REPO_ROOT / "docker-compose.gpu.yaml"
# path *inside the container* -- docker-compose.gpu.yaml mounts REPO_ROOT at /work
GPU_SCRIPT_IN_CONTAINER = "/work/scripts/module1/scDock2_gpu.py"
# same script, host-visible path -- used instead of GPU_SCRIPT_IN_CONTAINER when
# NATIVE_CONDA_ENV is set (see below).
GPU_SCRIPT_NATIVE = REPO_ROOT / "scripts/module1/scDock2_gpu.py"
PRODUCED_H5AD_NAME = "adata_annotated_sctype.h5ad"  # filename scDock2_gpu.py always writes to output_dir

# When set, module1's GPU backend runs scDock2_gpu.py directly via `conda run -n
# $SCDOCK_MODULE1_CONDA_ENV` instead of `docker compose exec ... backend` -- for hosts
# where Docker isn't available (e.g. a Slurm job already running inside its own
# Pyxis/enroot container) but a conda env with the GPU stack (rapids-singlecell, the
# pinned torch/scvi-tools, etc. -- see docker-compose.gpu.yaml's EXTRA_PIP_PACKAGES) has
# been installed into it directly. Paths are then used as-is (no /work or /data
# translation), since that env already sees the same filesystem this process does.
NATIVE_CONDA_ENV = os.environ.get("SCDOCK_MODULE1_CONDA_ENV")


def _run(cmd: list[str], **kwargs) -> None:
    logger.debug("+ %s", " ".join(cmd))
    subprocess.run(cmd, check=True, cwd=REPO_ROOT, **kwargs)


# rapidsai/notebooks reports the container "healthy" (what `up -d --wait` waits for) as
# soon as it starts -- EXTRA_PIP_PACKAGES then installs in the background, independently of
# that healthcheck. "The container is up" and "the container can run scDock2_gpu.py" are
# therefore different conditions, and only the second one is polled here.
_GPU_ENV_READY_CHECK = "import scanpy, rapids_singlecell, liana, torch, scvi"
_GPU_ENV_READY_TIMEOUT_S = 40 * 60
_GPU_ENV_READY_POLL_S = 15


def _wait_for_gpu_env_ready() -> None:
    logger.info("Waiting for EXTRA_PIP_PACKAGES to finish installing in the container...")
    deadline = time.monotonic() + _GPU_ENV_READY_TIMEOUT_S
    last_log = 0.0
    while True:
        result = subprocess.run(
            ["docker", "compose", "-f", str(COMPOSE_FILE), "exec", "-T", "backend",
             "python", "-c", _GPU_ENV_READY_CHECK],
            cwd=REPO_ROOT, capture_output=True, text=True,
        )
        if result.returncode == 0:
            logger.info("GPU container's Python environment is ready.")
            return
        now = time.monotonic()
        if now >= deadline:
            raise RuntimeError(
                f"GPU container still can't import scanpy/rapids_singlecell/liana/torch/scvi "
                f"after {_GPU_ENV_READY_TIMEOUT_S // 60} min. It may still be installing, or "
                f"the install failed -- check `docker compose -f {COMPOSE_FILE} logs backend`.\n"
                f"Last error:\n{result.stderr.strip()}"
            )
        if now - last_log > 60:  # don't spam the log every 15s for up to 40 minutes
            logger.info("...still waiting (%.0fs elapsed)", _GPU_ENV_READY_TIMEOUT_S - (deadline - now))
            last_log = now
        time.sleep(_GPU_ENV_READY_POLL_S)


def _host_to_container(path: Path) -> str:
    """Translate a path under REPO_ROOT to its path inside the GPU container.

    Only paths under REPO_ROOT are ever staged (see run_gpu_backend), so this
    never has to handle the ./data or ./runs mounts.
    """
    rel = path.resolve().relative_to(REPO_ROOT)
    return f"/work/{rel.as_posix()}"


def _container_to_host(container_path: str) -> Path:
    """Inverse of _host_to_container, also covering the read-only /data mount.

    Only used for a config-supplied Load_QC_input_files with Load_QC_input_type:
    "h5ad" (input_path is None and config_input_type == "h5ad" in run_gpu_backend) --
    the /work and /data mounts are the only two a config's input path can name and
    still be readable from the host. $SCDOCK_DATA is read from this process's own
    environment because docker-compose.gpu.yaml resolves it from the host env at
    `up` time too, i.e. the same env this process runs in.
    """
    if container_path.startswith("/work/"):
        return REPO_ROOT / container_path.removeprefix("/work/")
    if container_path.startswith("/data/"):
        data_dir = Path(os.environ.get("SCDOCK_DATA", REPO_ROOT / "data"))
        return data_dir / container_path.removeprefix("/data/")
    raise RuntimeError(
        f"Load_QC_input_files={container_path!r} isn't under /work or /data -- those are "
        "the only two paths docker-compose.gpu.yaml mounts into the GPU container, so "
        "nothing else is readable from there (or, for this recovery step, from the host)."
    )


def _resolve_config_input_path(raw: str) -> str:
    """Translate a config-supplied Load_QC_input_files into the container path
    scDock2_gpu.py actually needs to read, so the config can name it the ordinary,
    host-relative way (e.g. "./data/raw", matching the repo's own top-level data/ the
    same way -o/-i paths are given on the command line) instead of the container-internal
    "/work/..."/"/data/..." form.

    Already-container form passes through untouched, so an existing config that already
    writes "/work/..." or "/data/..." keeps working. Anything else is resolved as a host
    path -- relative paths against REPO_ROOT, matching this process's own cwd-independence
    elsewhere (see _run's cwd=REPO_ROOT) -- and must land under REPO_ROOT (-> /work/...) or
    under the SCDOCK_DATA directory (-> /data/...), the only two docker-compose.gpu.yaml
    mounts into the container; anything else isn't visible there and is refused up front
    rather than failing obscurely once scDock2_gpu.py tries to read it.
    """
    if raw.startswith(("/work/", "/data/")) or raw in ("/work", "/data"):
        return raw
    host_path = Path(raw).expanduser()
    if not host_path.is_absolute():
        host_path = REPO_ROOT / host_path
    host_path = host_path.resolve()
    try:
        return f"/work/{host_path.relative_to(REPO_ROOT).as_posix()}"
    except ValueError:
        pass
    data_dir = Path(os.environ.get("SCDOCK_DATA", REPO_ROOT / "data")).resolve()
    try:
        return f"/data/{host_path.relative_to(data_dir).as_posix()}"
    except ValueError:
        pass
    raise RuntimeError(
        f"Load_QC_input_files={raw!r} resolves to {host_path}, which is under neither "
        f"{REPO_ROOT} (the /work mount) nor {data_dir} (the /data mount, from "
        "$SCDOCK_DATA or ./data) -- docker-compose.gpu.yaml doesn't mount anything else "
        "into the GPU container, so scDock2_gpu.py could not read it from there. Move the "
        "data under one of those two, or point $SCDOCK_DATA at wherever it already lives."
    )


def run_gpu_backend(
    input_path: str | None, output_path: str, output_hvg_path: str,
    config_path: str | None, verbose: bool
) -> None:
    """Run scDock2_gpu.py inside the GPU container and land its output at output_path
    (raw counts) and output_hvg_path (log1p/HVG/PCA, scDock2_gpu.py's own output).

    input_path is optional: pass it (module1 running normally, chained after module0
    or standalone with a host-side .h5ad) and it gets staged in and forced onto the
    config as usual. Omit it -- e.g. run_pipeline.py running module1 as the first
    module in a --module selection, with no module0 output to hand it -- and
    Load_QC_input_files/Load_QC_input_type are read from --config instead. Nothing
    copies that path into the container in that case, so it's translated in place
    instead (_resolve_config_input_path): write it the ordinary, host-relative way
    and it just has to resolve under /work (this repo) or /data (mounted from ./data
    or $SCDOCK_DATA -- see docker-compose.gpu.yaml). Load_QC_input_type
    can be "h5ad", "10x", "multi10x", "h5" or "txt" here -- whatever scDock2_gpu.py
    itself reads; the raw-counts recovery below reads back scDock2_gpu.py's own
    adata_raw_counts_full.h5ad for the non-h5ad formats, rather than re-reading the
    original 10x/h5/txt files on the host.

    Set SCDOCK_MODULE1_CONDA_ENV to skip Docker entirely and run scDock2_gpu.py via
    `conda run -n $SCDOCK_MODULE1_CONDA_ENV` instead -- see NATIVE_CONDA_ENV above.
    """
    if NATIVE_CONDA_ENV is None and shutil.which("docker") is None:
        raise RuntimeError(
            "module1's GPU backend needs the `docker` CLI (with the compose plugin) on "
            "PATH. Install Docker, or set SCDOCK_MODULE1_CONDA_ENV to a conda env that "
            "already has the GPU stack installed natively, or see "
            "docker-compose.gpu.yaml's header for how this environment is meant to be run."
        )

    output_path = Path(output_path).expanduser().resolve()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_hvg_path = Path(output_hvg_path).expanduser().resolve()
    output_hvg_path.parent.mkdir(parents=True, exist_ok=True)

    if NATIVE_CONDA_ENV is not None:
        # Native env is installed ahead of time (not started per-run), so there's no
        # container to bring up and no EXTRA_PIP_PACKAGES install to wait out.
        logger.info(
            "SCDOCK_MODULE1_CONDA_ENV=%s set; running scDock2_gpu.py natively instead "
            "of via docker compose.", NATIVE_CONDA_ENV,
        )
    else:
        # 1) make sure the GPU service is up. Idempotent: if it's already running this is a
        #    few seconds, not a rebuild or a repeat of the ~5 min EXTRA_PIP_PACKAGES install
        #    (that install happens once per container start, not per `up`/`exec` call) --
        #    leaving the container running between pipeline runs is what avoids paying it
        #    every time.
        logger.info("Ensuring the GPU container is up (docker compose -f %s up -d --wait)...", COMPOSE_FILE)
        _run(["docker", "compose", "-f", str(COMPOSE_FILE), "up", "-d", "--wait"])
        # "healthy" (what --wait above waits for) fires before EXTRA_PIP_PACKAGES finishes
        # installing -- see _wait_for_gpu_env_ready's docstring-comment for why this is a
        # separate, necessary wait.
        _wait_for_gpu_env_ready()

    # 2) stage -i (when given) and a resolved config under REPO_ROOT, the one mount every
    #    path in this function needs to resolve inside the container (./data and ./runs
    #    are for the user's own data/output volumes, not for this handoff).
    staging = Path(tempfile.mkdtemp(dir=REPO_ROOT, prefix=".module1_gpu_run_"))
    try:
        staged_out = staging / "out"
        staged_out.mkdir()

        cfg: dict[str, Any] = {}
        if config_path:
            with open(config_path) as f:
                cfg = yaml.safe_load(f) or {}

        # Resolved below, once the input's format is known -- the raw-counts recovery in
        # step 4 reads this back to give module2 raw counts over the full, QC-surviving
        # gene set (not the log1p/HVG/scaled `.X` scDock2_gpu.py itself produces):
        #  - h5ad (from -i, or config-supplied): the host path of that .h5ad -- read
        #    directly, which also recovers module0's mature/nascent/ambiguous/spliced/
        #    unspliced layers when present.
        #  - 10x/multi10x/h5/txt (config-supplied only -- -i always names a module0
        #    .h5ad): resolved after the container run instead, to
        #    output_dir/adata_raw_counts_full.h5ad -- see recover_from_container_artifact
        #    below and scDock2_gpu.py's own write of that file.
        original_input_path: Path | None = None
        recover_from_container_artifact = False

        if input_path is not None:
            staged_input = staging / "input.h5ad"
            shutil.copy2(input_path, staged_input)
            # These are the only keys run_module1.py's contract (-i/-o) actually decides
            # when -i is passed; everything else in the config is the caller's to tune.
            # Anything the config file set for them is silently overridden, not merged --
            # module0's output has to be what gets analyzed when -i names it, regardless
            # of what a config copied from a previous run happens to still say.
            cfg["Load_QC_input_files"] = (
                str(staged_input) if NATIVE_CONDA_ENV is not None else _host_to_container(staged_input)
            )
            cfg["Load_QC_input_type"] = "h5ad"
            original_input_path = staged_input
        else:
            if not cfg.get("Load_QC_input_files"):
                raise RuntimeError(
                    "module1 has no input: pass -i/--input, or set Load_QC_input_files (and "
                    "Load_QC_input_type) in --config to a path already visible inside the "
                    "GPU container -- under /work (this repo) or /data (mounted from ./data "
                    "or $SCDOCK_DATA, see docker-compose.gpu.yaml). The latter is what "
                    "run_pipeline.py needs when module1 is the first module run in a "
                    "--module selection, with no module0 output to hand it."
                )
            cfg["Load_QC_input_files"] = (
                str(cfg["Load_QC_input_files"]) if NATIVE_CONDA_ENV is not None
                else _resolve_config_input_path(str(cfg["Load_QC_input_files"]))
            )
            if "Load_QC_input_type" not in cfg:
                raise RuntimeError(
                    "module1's config-supplied Load_QC_input_files is set, but "
                    "Load_QC_input_type is missing -- set it explicitly to one of "
                    "'h5ad', '10x', 'multi10x', 'h5' or 'txt' (see configs/module1_config.yaml)."
                )
            config_input_type = cfg["Load_QC_input_type"]
            if config_input_type not in ("h5ad", "10x", "multi10x", "h5", "txt"):
                raise RuntimeError(
                    "module1's config-supplied Load_QC_input_type must be one of 'h5ad', "
                    f"'10x', 'multi10x', 'h5' or 'txt' (got {config_input_type!r}) -- these "
                    "are the formats scDock2_gpu.py itself reads."
                )
            if config_input_type == "h5ad":
                original_input_path = (
                    Path(cfg["Load_QC_input_files"]) if NATIVE_CONDA_ENV is not None
                    else _container_to_host(cfg["Load_QC_input_files"])
                )
            else:
                # multi10x/10x is a directory of per-sample subdirectories and h5/txt is one
                # file per sample -- none is a single AnnData run_module1.py could re-read on
                # the host the way it does for h5ad, and none carries module0's
                # mature/nascent/ambiguous/spliced/unspliced layers to begin with (only an
                # h5ad coming out of module0 does). So raw-counts recovery instead reads back
                # adata_raw_counts_full.h5ad once the container run below has produced it.
                recover_from_container_artifact = True
        # -o always wins over whatever a copied-over config says, regardless of -i.
        cfg["output_dir"] = (
            str(staged_out) if NATIVE_CONDA_ENV is not None else _host_to_container(staged_out)
        )
        if verbose:
            cfg.setdefault("Load_QC_verbose", 3)

        staged_config = staging / "config.resolved.yaml"
        with open(staged_config, "w") as f:
            yaml.safe_dump(cfg, f, sort_keys=False, allow_unicode=True)

        # 3) run scDock2_gpu.py, either natively in $SCDOCK_MODULE1_CONDA_ENV or inside
        #    the already-running GPU container.
        if NATIVE_CONDA_ENV is not None:
            logger.info("Running scDock2_gpu.py in conda env %s...", NATIVE_CONDA_ENV)
            _run(
                [
                    "conda", "run", "--no-capture-output", "-n", NATIVE_CONDA_ENV,
                    "python", "-u", str(GPU_SCRIPT_NATIVE),
                ],
                env={**os.environ, "SCDOCK_CONFIG": str(staged_config)},
            )
        else:
            logger.info("Running scDock2_gpu.py in the GPU container...")
            _run([
                "docker", "compose", "-f", str(COMPOSE_FILE), "exec", "-T",
                "-e", f"SCDOCK_CONFIG={_host_to_container(staged_config)}",
                "backend", "python", "-u", GPU_SCRIPT_IN_CONTAINER,
            ])

        if recover_from_container_artifact:
            original_input_path = staged_out / "adata_raw_counts_full.h5ad"
            if not original_input_path.exists():
                raise RuntimeError(
                    f"scDock2_gpu.py finished but {original_input_path.name} is missing "
                    f"from its output_dir -- expected for a non-h5ad Load_QC_input_type "
                    f"(check Output_save_h5ad in the config; it must be true, same as for "
                    f"{PRODUCED_H5AD_NAME})."
                )

        # 4) hand module2 the two files it actually reads back to the caller.
        produced = staged_out / PRODUCED_H5AD_NAME
        if not produced.exists():
            raise RuntimeError(
                f"scDock2_gpu.py finished but {PRODUCED_H5AD_NAME} is missing from its "
                f"output_dir -- check Output_save_h5ad in the config (it must be true; "
                f"module1's contract with module2 is two .h5ad files, at -o and "
                f"--output-hvg)."
            )
        # processDataAddGRN.py wants the opposite contract from GRNinference.py/
        # KeyTFidentification.py (see below): it wants .X already log1p-normalized,
        # HVG-subset and scaled, with PCA/neighbors/UMAP done, so it can reuse module1's
        # work instead of redoing it. `produced` -- scDock2_gpu.py's own, untouched
        # output -- is exactly that, so it's copied out here as its own first-class
        # artifact (rather than only surviving inside extras_dir below, which nothing
        # downstream is meant to read from).
        shutil.copy2(produced, output_hvg_path)

        # module2's GRNinference.py and KeyTFidentification.py both read -o's `.X` and
        # unconditionally run their own normalize_total + log1p on it -- the same contract
        # the pre-GPU module1 had, so `.X` has to be RAW counts, not something already
        # normalized. (processDataAddGRN.py reads output_hvg_path instead -- see above --
        # precisely because it wants the opposite.) By the time scDock2_gpu.py writes this
        # file, its own `.X` has been through normalize_total+log1p, subset to the
        # configured number of HVGs (3000 by default) and z-scored (`sc.pp.scale`) --
        # log-normalized, not raw, and `.raw` (which
        # is untouched by the HVG-subset+scale) is *also* log-normalized, just over every
        # gene instead of only the HVGs (`adata.raw = adata` is taken right after
        # normalize+log1p, before the HVG subset -- see scDock2_gpu.py). Handing either one
        # to GRNinference.py double-transforms the data: harmless-looking ("adata.X seems
        # to be already log-transformed") but a real second log1p on top of the first.
        #
        # module0's own `.X` (mature+nascent+ambiguous, `Load_QC`'s `sum: total`) is the
        # actual raw count matrix, still sitting untouched in `original_input_path` (staged
        # in step 2, or the config-supplied file read back from the host) -- `.raw`'s
        # var/obs give the right (QC-surviving) shape to slice it down to.
        import anndata as ad

        annotated = ad.read_h5ad(produced)
        if annotated.raw is not None:
            final = annotated.raw.to_adata()  # right shape (QC-surviving cells/genes); .X overwritten below
            final.obs = annotated.obs
            final.obsm = annotated.obsm
            final.uns = annotated.uns

            original = ad.read_h5ad(original_input_path)
            original = original[final.obs_names, final.var_names]
            final.X = original.X
            # RegVelo/scVelo also need the mature/nascent (spliced/unspliced) raw counts,
            # which don't survive the reshape above any more than `.X` did: `adata.raw` is
            # an AnnData.Raw, which structurally has no `.layers` at all, and
            # scDock2_gpu.py's own `.layers` get sliced down to the HVGs along with its
            # `.X`. `original` already has them at the right shape from the line above.
            for layer_name in ("mature", "nascent", "ambiguous", "spliced", "unspliced"):
                if layer_name in original.layers:
                    final.layers[layer_name] = original.layers[layer_name]
            # These `uns` keys describe the HVG-subset+scaled `.X` scDock2_gpu.py computed
            # them from, not the full-gene raw counts `.X` was just replaced with --
            # `log1p` in particular is a marker scanpy's own `sc.pp.log1p` checks for
            # ("adata.X seems to be already log-transformed") regardless of what `.X`
            # actually contains, so leaving it in place makes GRNinference.py's (correct,
            # one-time) log1p call print a false double-transform warning on data that was
            # never transformed here at all.
            for stale_key in ("log1p", "hvg", "pca", "neighbors", "umap"):
                final.uns.pop(stale_key, None)
            final.write_h5ad(output_path)
        else:
            shutil.move(str(produced), str(output_path))

        # ... and keep the rest (markers.csv, sctype_scores.csv, LIANA tables/figures,
        # docking_protein_list.csv/.txt, config_resolved.yaml, ...) next to it, since
        # module2/3 don't read them but they're real output, not scratch. (This also
        # copies a second, redundant copy of PRODUCED_H5AD_NAME in here alongside its
        # official copy at output_hvg_path -- harmless, left as-is rather than special-
        # cased out.)
        extras_dir = output_path.parent / f"{output_path.stem}_gpu_extras"
        if extras_dir.exists():
            shutil.rmtree(extras_dir)
        shutil.copytree(staged_out, extras_dir)
        logger.info("Extra module1 artifacts (annotation, LIANA, ...) -> %s", extras_dir)
    finally:
        shutil.rmtree(staging, ignore_errors=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="module1: single-cell analysis (QC -> normalize -> cluster -> "
        "scType annotation -> LIANA), run via the GPU container."
    )
    parser.add_argument(
        "-i", "--input",
        help="Path to input .h5ad (module0's output). Optional: omit it to read "
        "Load_QC_input_files (and Load_QC_input_type) from --config instead -- see "
        "configs/module1_config.yaml -- e.g. when module1 is run standalone or as the "
        "first module in run_pipeline.py's --module selection.",
    )
    parser.add_argument("-o", "--output", required=True,
                         help="Path to write the QC-filtered, RAW-count .h5ad to -- "
                              "module2's GRNinference.py/KeyTFidentification.py input.")
    parser.add_argument(
        "--output-hvg",
        help="Path to write scDock2_gpu.py's own output to (log1p-normalized, HVG-subset, "
        "scaled .X with PCA/neighbors/UMAP already computed) -- module2's "
        "processDataAddGRN.py input. Default: alongside -o, named '<stem>_hvg.h5ad'.",
    )
    parser.add_argument(
        "--config",
        help="Path to module1's config YAML (scDock2_gpu.py's own flat-key schema, see "
        "configs/module1_config.yaml). Omit to run its built-in defaults "
        "(mouse/kidney).",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable debug-level logging.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )

    output_hvg = args.output_hvg or str(
        Path(args.output).expanduser().with_name(f"{Path(args.output).stem}_hvg.h5ad")
    )
    try:
        run_gpu_backend(args.input, args.output, output_hvg, args.config, args.verbose)
    except subprocess.CalledProcessError as e:
        logger.error("module1 (GPU) failed: %s exited with %d", " ".join(e.cmd), e.returncode)
        sys.exit(e.returncode)
    except RuntimeError as e:
        logger.error("%s", e)
        sys.exit(1)

    logger.info("module1 done. Wrote %s (raw counts) and %s (log1p/HVG/PCA)", args.output, output_hvg)


if __name__ == "__main__":
    main()
