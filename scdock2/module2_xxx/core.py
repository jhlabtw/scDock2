"""module2 core logic: the real GRN inference (flashSCENIC) + RegVelo pipeline.

A thin wrapper around this package's `run_pipeline.run_full_pipeline`,
which chains three scripts, each run as its own subprocess (deliberately:
flashscenic / regvelo / scvi pull in heavy, partially conflicting stacks,
so they're never imported into this process — see `run_pipeline.py`):

  1. `GRNinference.py`      — flashSCENIC GRN inference -> a prior GRN
     (regulon adjacency) parquet file.
  2. `processDataAddGRN.py` — QC/normalize/cluster + attach the prior GRN
     to `adata.uns["skeleton"]`, flagging TF/velocity genes.
  3. `RegVelo_analysis.py`  — train a REGVELOVI model (GPU) and produce
     GRN-informed RNA velocity + latent time.

`identify_candidate_targets` is the seam still left to fill in: ranking
TFs into the candidate target-gene list module3 needs, via an in-silico
knock-out screen over the trained REGVELOVI model — what
`RegVelo_analysis.py`'s own printed next-step hint calls "KeyTFinference".
Until that script exists, `run()` logs a warning and returns an empty
list rather than blocking module0/1's work from running end to end.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import anndata as ad

from .run_pipeline import run_full_pipeline

logger = logging.getLogger(__name__)


def _p(path: str | Path) -> Path:
    """Expand `~`/env vars in a config path (same reasoning as module0_xxx._p:
    commands are built as argv lists, so `~/...` needs expanding ourselves).
    """
    return Path(str(path)).expanduser()


def identify_candidate_targets(adata: Any, config: dict[str, Any]) -> list[dict[str, Any]]:
    """Rank TFs into a candidate target-gene list for module3.

    Not implemented yet — the intended approach is an in-silico knock-out
    screen over the trained REGVELOVI model (see module docstring), not a
    heuristic over static output columns like `adata.var["TF"]`.
    """
    raise NotImplementedError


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
    A ranked candidate target-gene list for module3. Currently always
    `[]` until `identify_candidate_targets` is implemented (see above) —
    the full RegVelo output `.h5ad` is still written to disk either way.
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
    )

    final_adata = ad.read_h5ad(result["output_adata"])

    try:
        return identify_candidate_targets(final_adata, config)
    except NotImplementedError:
        logger.warning(
            "module2.identify_candidate_targets is not implemented yet; "
            "module3 will receive an empty candidate list. Full RegVelo "
            "output was written to %s.",
            result["output_adata"],
        )
        return []
