"""Run module0 alone (fastq -> spliced/unspliced-quantified AnnData) and
inspect the result — bypasses scdock2.pipeline entirely, calls module0's
public entry point (`quantifyRNA`) directly.

Uses the repo's own `configs/example_config.yaml` as-is (its `module0`
paths already match this README's download locations) instead of a
separate ad hoc config, so there is exactly one config to keep in sync
with. See README.md for the full setup (env, reference/fastq download)
this script assumes.

Run from the repo root, so example_config.yaml's relative
`tmp_dir: ./tmp_kb_ref_20260728` lands under ~/scDock2/ — same as how
`python -m scdock2.cli --config configs/example_config.yaml` is normally
invoked:

    cd ~/scDock2
    python run_module0.py
"""

from __future__ import annotations

import logging
from pathlib import Path

from scdock2.config import Config
from scdock2.module0_RNAquantification import quantifyRNA

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)

CONFIG_PATH = Path.home() / "scDock2" / "scDock2" / "configs" / "example_config.yaml"

# example_config.yaml's kb_count.threads/memory (12 / 64G) assume a fairly
# beefy machine. Overridden here (rather than editing the tracked config
# file) since we don't know this machine's specs — check `nproc`/`free -h`
# and raise these (or delete the override to fall back to the config's
# values) once you know what the machine can handle.
KB_COUNT_OVERRIDES = {"threads": 6, "memory": "64G"}


def main() -> None:
    config = Config.from_yaml(CONFIG_PATH)
    config.module0["kb_count"].update(KB_COUNT_OVERRIDES)

    adata = quantifyRNA(config.module0)

    print("\n" + "=" * 80)
    print("module0 output")
    print("=" * 80)
    print(adata)
    print("\nobs columns :", list(adata.obs.columns))
    print("layers      :", list(adata.layers.keys()))
    print("\nadata.obs.head():")
    print(adata.obs.head())

    config.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = config.output_dir / "module0_raw.h5ad"
    adata.write_h5ad(out_path)
    print(f"\nSaved to {out_path}")


if __name__ == "__main__":
    main()
