"""module2 core logic: the real GRN inference (flashSCENIC) + RegVelo pipeline.

A thin wrapper around this package's `run_pipeline.run_full_pipeline`,
which chains four scripts, each run as its own subprocess (deliberately:
flashscenic / regvelo / scvi pull in heavy, partially conflicting stacks,
so they're never imported into this process — see `run_pipeline.py`):

  1. `GRNinference.py`         — flashSCENIC GRN inference -> a prior GRN
     (regulon adjacency) parquet file.
  2. `processDataAddGRN.py`    — QC/normalize/cluster + attach the prior GRN
     to `adata.uns["skeleton"]`, flagging TF/velocity genes.
  3. `RegVelo_analysis.py`     — train a REGVELOVI model (GPU) and produce
     GRN-informed RNA velocity + latent time.
  4. `KeyTFidentification.py`  — rank the prior GRN's TFs by out_degree /
     degree / average expression -> the candidate target-gene list
     module3 needs.

`identify_candidate_targets` just loads step 4's output table as-is (no
extra reshaping/filtering here — KeyTFidentification.py already did the
TF-only filtering and out_degree sort).
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import pandas as pd

from .run_pipeline import run_full_pipeline

logger = logging.getLogger(__name__)


def _p(path: str | Path) -> Path:
    """Expand `~`/env vars in a config path (same reasoning as module0_xxx._p:
    commands are built as argv lists, so `~/...` needs expanding ourselves).
    """
    return Path(str(path)).expanduser()


def identify_candidate_targets(key_tf_table_path: str | Path) -> list[dict[str, Any]]:
    """Load KeyTFidentification.py's output table as module3's candidate list.

    One dict per TF, same columns as `key_TF_table.csv`
    (`gene_name`, `out_degree`, `degrees`, `average_expression`).
    """
    return pd.read_csv(key_tf_table_path).to_dict(orient="records")


def run(adata: Any, config: dict[str, Any]) -> list[dict[str, Any]]:
    """Module2 entry point called by `pipeline.py`.

    Parameters
    ----------
    adata  : output of module1.run() — QC'd, clustered AnnData.
    config : the `module2` section of the pipeline config: `output_dir`
             (merged in by `pipeline.py`) and `grn` (`tf_list_path`,
             `feathers_path`, `motif_path`, `species`, `processing`,
             `class_key` — the `adata.obs` column RegVelo_analysis.py
             colors its class-level velocity plot by, default
             `"CellClass"`) — see `configs/default_config.yaml`.

    Returns
    -------
    A ranked candidate target-gene list for module3 — one dict per TF, in
    `identify_candidate_targets`'s column shape. The full RegVelo output
    `.h5ad` is written to disk as a side effect either way.
    """
    output_dir = _p(config["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)

    scratch_adata_path = output_dir / "00_input.h5ad"
    adata.write_h5ad(scratch_adata_path)

    grn_cfg = config["grn"]
    result = run_full_pipeline(
        adata=str(scratch_adata_path),
        tf_list_path=str(_p(grn_cfg["tf_list_path"])),
        feathers_path=[str(_p(p)) for p in grn_cfg["feathers_path"]],
        motif_path=str(_p(grn_cfg["motif_path"])),
        species=grn_cfg["species"],
        output_dir=str(output_dir),
        processing=grn_cfg.get("processing", True),
        class_key=grn_cfg.get("class_key", "CellClass"),
        top_n_tfs=grn_cfg.get("top_n_tfs"),
    )

    candidates = identify_candidate_targets(result["key_tf_table"])
    logger.info(
        "module2 identified %d candidate TFs (from %s)",
        len(candidates),
        result["key_tf_table"],
    )
    return candidates
