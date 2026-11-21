#!/usr/bin/env python
"""module3: launch DiffDock NIM and run the scDock2 docking pipeline.

Pipeline (see
https://docs.nvidia.com/nim/bionemo/diffdock/latest/getting-started.html#launch-diffdock-nim
for the DiffDock NIM container itself):
    receptor download -> DiffDock NIM batch docking -> top-pose extraction ->
    Uni-Dock local refinement

This is a thin wrapper, not the implementation: the actual pipeline steps live in
m3main_script/ (receptor_download.py, diffdock_nim_runner.py, extract_pose.py,
unidock_runner.py), orchestrated by m3main_script/run_m3.py, which needs a running
DiffDock NIM container on the GPU. What this wrapper does, so the caller never has to
set that container up by hand:

  1. `docker login nvcr.io` using NGC_API_KEY (from --config, or the NGC_API_KEY
     environment variable -- get a key at https://build.nvidia.com/settings/api-keys)
  2. starts the DiffDock NIM container if it isn't already running (a no-op, not a
     restart, if it's already up -- avoids paying model-load time on every run)
  3. waits for the container's /v1/health/ready to report ready
  4. runs `m3main_script/run_m3.py --project PROJECT_FOLDER --drug-folder DRUG_FOLDER`
  5. stops the DiffDock NIM container, releasing its GPU VRAM -- unless
     --keep-container is passed (e.g. you're about to run module3 again soon and want
     to skip paying its model-load time twice). This runs even if run_m3.py fails.

Set SCDOCK_MODULE3_EXTERNAL_NIM to skip all of Docker's part (steps 1, 2 and 5) --
for hosts with no Docker (e.g. a Slurm/Pyxis job) where a DiffDock NIM instance is
already running externally, started some other way (e.g. its own Pyxis/Slurm job).
The external NIM is reached at SCDOCK_DIFFDOCK_NIM_BASE_URL (default
http://localhost:8000), used for both the readiness check here and run_m3.py's DiffDock
requests -- point it at another port when 8000 may collide with another user's service
on a shared node.

Only change SCDOCK_DIFFDOCK_NIM_BASE_URL together with SCDOCK_MODULE3_EXTERNAL_NIM: in
Docker mode this wrapper always publishes its own container on port 8000, so a different
URL would make step 3 poll the wrong address until READY_TIMEOUT_S expires.

PROJECT_FOLDER/DRUG_FOLDER come from --config by default; --project/--drug-folder
override them on the command line. See m3main_script/run_m3.py --help for
what they need to contain: PROJECT_FOLDER/protein_list.txt (one gene
symbol per line) and DRUG_FOLDER/*.sdf.

Example:
    python run_module3.py --config configs/module3_config.yaml
"""

from __future__ import annotations

import argparse
import logging
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import requests
import yaml

logger = logging.getLogger(__name__)

SCRIPT_DIR = Path(__file__).resolve().parent
RUN_M3 = SCRIPT_DIR / "m3main_script" / "run_m3.py"

# DiffDock NIM container settings -- fixed to match the launch command documented in
# NVIDIA's own "Launch DiffDock NIM" instructions. Only
# NGC_API_KEY/PROJECT_FOLDER/DRUG_FOLDER are meant to vary run-to-run (see --config).
DOCKER_IMAGE = "nvcr.io/nim/mit/diffdock:2.3.0"
CONTAINER_NAME = "diffdock-nim"
HOST_PORT = 8000
GPU_DEVICE = "0"
SHM_SIZE = "2G"
# Read the same env var as run_m3.py so health check and DiffDock requests
# both target the same NIM instance (e.g. port 8010 on a shared Slurm node).
_DIFFDOCK_NIM_BASE_URL = os.environ.get("SCDOCK_DIFFDOCK_NIM_BASE_URL", f"http://localhost:{HOST_PORT}")
READY_URL = f"{_DIFFDOCK_NIM_BASE_URL}/v1/health/ready"
READY_TIMEOUT_S = 30 * 60
READY_POLL_S = 10

# When set (any non-empty value), module3 assumes a DiffDock NIM instance is already
# running externally -- e.g. its own Pyxis/Slurm job on this same node -- and skips
# docker_login/start_diffdock_nim/stop_diffdock_nim entirely. Only wait_for_ready() and
# run_m3() still run. See the module docstring for the same-node requirement this implies.
EXTERNAL_NIM = os.environ.get("SCDOCK_MODULE3_EXTERNAL_NIM")


def is_placeholder_key(key: Any) -> bool:
    """True for an NGC API key left as a docs placeholder, e.g. "<your key>" or
    "<Your API Key>". In --config it's treated the same as unset, so a leftover
    placeholder doesn't shadow the NGC_API_KEY environment variable (see main()).
    run_pipeline.py has the same check."""
    key = str(key or "").strip()
    return key.startswith("<") and key.endswith(">")


def _run(cmd: list[str], **kwargs: Any) -> subprocess.CompletedProcess:
    logger.debug("+ %s", " ".join(cmd))
    return subprocess.run(cmd, **kwargs)


def docker_login(ngc_api_key: str) -> None:
    """`docker login nvcr.io --username='$oauthtoken' --password=$NGC_API_KEY`,
    but fed via stdin (--password-stdin) instead of argv, so the key never shows up
    in `ps`/shell history/docker's own command-line logging."""
    logger.info("Logging in to nvcr.io...")
    result = _run(
        ["docker", "login", "nvcr.io", "--username=$oauthtoken", "--password-stdin"],
        input=ngc_api_key, text=True, capture_output=True,
    )
    if result.returncode != 0:
        raise RuntimeError(f"docker login nvcr.io failed:\n{result.stderr.strip()}")
    logger.info("docker login OK")


def container_running(name: str) -> bool:
    result = _run(
        ["docker", "ps", "--filter", f"name=^{name}$", "--filter", "status=running", "-q"],
        capture_output=True, text=True, check=True,
    )
    return bool(result.stdout.strip())


def container_exists(name: str) -> bool:
    result = _run(
        ["docker", "ps", "-a", "--filter", f"name=^{name}$", "-q"],
        capture_output=True, text=True, check=True,
    )
    return bool(result.stdout.strip())


def start_diffdock_nim(ngc_api_key: str) -> None:
    """Start the DiffDock NIM container in the background if it isn't already
    running. Equivalent to:

        docker run --rm -it --name diffdock-nim \\
            --runtime=nvidia -e NVIDIA_VISIBLE_DEVICES=0 \\
            --shm-size=2G --ulimit memlock=-1 --ulimit stack=67108864 \\
            -e NGC_API_KEY=$NGC_API_KEY -p 8000:8000 nvcr.io/nim/mit/diffdock:2.3.0

    run detached (-d instead of -it) so this script can wait for readiness and then
    move on to run_m3.py, instead of blocking on an attached foreground container.
    """
    if container_running(CONTAINER_NAME):
        logger.info("DiffDock NIM container %r already running.", CONTAINER_NAME)
        return

    if container_exists(CONTAINER_NAME):
        # --rm normally removes it on exit; this only matters if a previous run
        # crashed without cleaning up. Remove it so --name below doesn't conflict.
        logger.info("Removing stale container %r...", CONTAINER_NAME)
        _run(["docker", "rm", "-f", CONTAINER_NAME], check=True, capture_output=True)

    logger.info("Starting DiffDock NIM container %r (%s) on port %d...",
                CONTAINER_NAME, DOCKER_IMAGE, HOST_PORT)
    _run(
        [
            "docker", "run", "-d", "--rm",
            "--name", CONTAINER_NAME,
            "--runtime=nvidia",
            "-e", f"NVIDIA_VISIBLE_DEVICES={GPU_DEVICE}",
            "--shm-size", SHM_SIZE,
            "--ulimit", "memlock=-1",
            "--ulimit", "stack=67108864",
            # Name only: docker copies the value from its own environment (env= below),
            # so the key stays out of argv, `ps` and the logged command line.
            "-e", "NGC_API_KEY",
            "-p", f"{HOST_PORT}:8000",
            DOCKER_IMAGE,
        ],
        check=True,
        env={**os.environ, "NGC_API_KEY": ngc_api_key},
    )


def stop_diffdock_nim() -> None:
    """Stop the DiffDock NIM container, releasing its GPU VRAM. It was started with
    --rm, so stopping it also removes it. No-op if it isn't running (e.g. it never
    started, or was already stopped)."""
    if not container_running(CONTAINER_NAME):
        return
    logger.info("Stopping DiffDock NIM container %r to release its GPU VRAM...", CONTAINER_NAME)
    result = _run(["docker", "stop", CONTAINER_NAME], capture_output=True, text=True)
    if result.returncode != 0:
        logger.warning(
            "Failed to stop DiffDock NIM container %r: %s", CONTAINER_NAME, result.stderr.strip()
        )


def wait_for_ready(timeout_s: float = READY_TIMEOUT_S) -> None:
    logger.info("Waiting for DiffDock NIM to become ready (%s)...", READY_URL)
    deadline = time.monotonic() + timeout_s
    last_log = 0.0

    while True:
        try:
            response = requests.get(READY_URL, timeout=10)
            if response.ok:
                try:
                    ready = response.json()
                except ValueError:
                    ready = response.text.strip().lower()
                if ready in (True, "true"):
                    logger.info("DiffDock NIM is ready.")
                    return
        except requests.RequestException:
            pass

        now = time.monotonic()
        if now >= deadline:
            raise RuntimeError(
                f"DiffDock NIM did not become ready within {timeout_s:.0f}s. It may "
                f"still be loading the model, or startup failed -- check "
                f"`docker logs {CONTAINER_NAME}`."
            )
        if now - last_log > 60:
            logger.info("...still waiting (%.0fs elapsed)", timeout_s - (deadline - now))
            last_log = now
        time.sleep(READY_POLL_S)


def run_m3(project_folder: str, drug_folder: str) -> None:
    logger.info(
        "Running module3 pipeline (receptor download -> DiffDock -> pose "
        "extraction -> Uni-Dock)..."
    )
    result = subprocess.run(
        [sys.executable, str(RUN_M3), "--project", project_folder, "--drug-folder", drug_folder],
    )
    if result.returncode != 0:
        raise RuntimeError(f"run_m3.py failed with exit code {result.returncode}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="module3: launch DiffDock NIM and run the scDock2 docking pipeline "
        "(receptor download -> DiffDock NIM -> pose extraction -> Uni-Dock refinement)."
    )
    parser.add_argument(
        "--config", required=True,
        help="Path to module3's config YAML (NGC_API_KEY, PROJECT_FOLDER, DRUG_FOLDER; "
        "see configs/module3_config.yaml).",
    )
    parser.add_argument("--project", help="Override PROJECT_FOLDER from --config.")
    parser.add_argument("--drug-folder", help="Override DRUG_FOLDER from --config.")
    parser.add_argument(
        "--keep-container", action="store_true",
        help="Leave the DiffDock NIM container running after this script finishes, "
        "instead of stopping it (the default). Its VRAM stays occupied until you stop "
        "it yourself -- only pass this if you're about to run module3 again soon and "
        "want to skip paying its model-load time twice. Leaving it running risks "
        "GPU OOM in later module1/module2 GPU work (or another module3 run) on a "
        "single-GPU machine.",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable debug-level logging.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )

    if EXTERNAL_NIM is None and shutil.which("docker") is None:
        logger.error(
            "module3 needs the `docker` CLI on PATH to run the DiffDock NIM container. "
            "Set SCDOCK_MODULE3_EXTERNAL_NIM if a DiffDock NIM instance is already "
            "running externally (e.g. its own Pyxis/Slurm job on this node)."
        )
        sys.exit(1)

    with open(args.config) as f:
        config: dict = yaml.safe_load(f) or {}

    ngc_api_key = None
    if EXTERNAL_NIM is None:
        config_ngc_api_key = config.get("NGC_API_KEY")
        if is_placeholder_key(config_ngc_api_key):
            logger.warning(
                "NGC_API_KEY in --config is still the placeholder %r -- treating it as "
                "unset and falling back to the NGC_API_KEY environment variable instead.",
                config_ngc_api_key,
            )
            config_ngc_api_key = None
        ngc_api_key = config_ngc_api_key or os.environ.get("NGC_API_KEY")
        if is_placeholder_key(ngc_api_key):
            logger.error(
                "The NGC_API_KEY environment variable is still the placeholder %r. "
                "Replace it with your own key from https://build.nvidia.com/settings/api-keys",
                ngc_api_key,
            )
            sys.exit(1)
        if not ngc_api_key:
            logger.error(
                "No NGC API key: set NGC_API_KEY in --config, or export it as an "
                "environment variable before running "
                "(https://build.nvidia.com/settings/api-keys)."
            )
            sys.exit(1)

    project_folder = args.project or config.get("PROJECT_FOLDER")
    if not project_folder:
        logger.error("No PROJECT_FOLDER: pass --project, or set PROJECT_FOLDER in --config.")
        sys.exit(1)

    drug_folder = args.drug_folder or config.get("DRUG_FOLDER")
    if not drug_folder:
        logger.error("No DRUG_FOLDER: pass --drug-folder, or set DRUG_FOLDER in --config.")
        sys.exit(1)

    try:
        if EXTERNAL_NIM is None:
            docker_login(ngc_api_key)
            start_diffdock_nim(ngc_api_key)
        else:
            logger.info(
                "SCDOCK_MODULE3_EXTERNAL_NIM set; assuming a DiffDock NIM instance is "
                "already running externally on this node instead of starting one via docker."
            )
        wait_for_ready()
        run_m3(project_folder, drug_folder)
    except (RuntimeError, subprocess.CalledProcessError) as e:
        logger.error("%s", e)
        sys.exit(1)
    finally:
        if EXTERNAL_NIM is None and not args.keep_container:
            stop_diffdock_nim()

    logger.info("module3 done.")


if __name__ == "__main__":
    main()
