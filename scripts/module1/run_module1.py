#!/usr/bin/env python
"""module1: single-cell analysis on module0's raw AnnData.

Input : the raw, concatenated AnnData `run_module0.py` produces
        (spliced/unspliced layers, un-QC'd).
Output: a QC-filtered, normalized AnnData with PCA/neighbors/leiden
        cluster assignments — this is what module2 (`run_module2.py`)
        runs GRN inference + RNA velocity on.

Standard scanpy pipeline, split into one function per step so each piece
can be unit tested / swapped independently (e.g. a different HVG method
or clustering resolution).

Example:
    python run_module1.py -i module0_raw.h5ad -o module1_processed.h5ad \\
        --config configs/module1_config.yaml
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Any

import scanpy as sc
import yaml

logger = logging.getLogger(__name__)


def quality_control(adata: Any, *, min_genes: int = 200, min_cells: int = 3) -> Any:
    """Filter out low-quality cells/genes. Adjust thresholds per-dataset."""
    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_genes(adata, min_cells=min_cells)
    return adata


def normalize(adata: Any) -> Any:
    """Normalize + log-transform expression (total-count normalize, log1p)."""
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    return adata


def select_highly_variable_genes(adata: Any, *, n_top_genes: int = 2000) -> Any:
    """Flag HVGs (`adata.var["highly_variable"]`) used for PCA."""
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes)
    return adata


def compute_pca(adata: Any, *, n_comps: int = 50) -> Any:
    sc.pp.pca(adata, n_comps=n_comps, use_highly_variable=True)
    return adata


def compute_neighbors(adata: Any, *, n_neighbors: int = 15) -> Any:
    sc.pp.neighbors(adata, n_neighbors=n_neighbors)
    return adata


def cluster(adata: Any, *, resolution: float = 1.0) -> Any:
    """Leiden clustering on the neighbor graph. Requires `compute_neighbors` first."""
    sc.tl.leiden(adata, resolution=resolution)
    return adata


def run(adata: Any, config: dict[str, Any]) -> Any:
    """module1's entry point.

    Parameters
    ----------
    adata  : output of `run_module0.py` — raw, concatenated AnnData.
    config : `qc` / `hvg` / `pca` / `neighbors` / `cluster` sub-dicts (all
             optional — each step falls back to its own defaults above).

    Returns
    -------
    A QC-filtered, normalized, PCA/neighbor/leiden-clustered AnnData.
    """
    adata = quality_control(adata, **config.get("qc", {}))
    adata = normalize(adata)
    adata = select_highly_variable_genes(adata, **config.get("hvg", {}))
    adata = compute_pca(adata, **config.get("pca", {}))
    adata = compute_neighbors(adata, **config.get("neighbors", {}))
    adata = cluster(adata, **config.get("cluster", {}))
    return adata


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="module1: single-cell analysis (QC -> normalize -> HVG -> PCA -> cluster)."
    )
    parser.add_argument("-i", "--input", required=True, help="Path to input .h5ad (module0's output).")
    parser.add_argument("-o", "--output", required=True, help="Path to write the processed .h5ad to.")
    parser.add_argument(
        "--config",
        help="Path to module1's config YAML (`qc`/`hvg`/`pca`/`neighbors`/`cluster` "
        "sub-dicts, see configs/module1_config.yaml). Each step's own defaults are "
        "used for anything omitted.",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable debug-level logging.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )

    config: dict = {}
    if args.config:
        with open(args.config) as f:
            config = yaml.safe_load(f) or {}

    adata = sc.read_h5ad(args.input)
    adata = run(adata, config)

    output_path = Path(args.output).expanduser()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(output_path)
    logger.info(
        "module1 done. Wrote %s (%d cells x %d genes, %d leiden clusters)",
        output_path, adata.n_obs, adata.n_vars, adata.obs["leiden"].nunique(),
    )


if __name__ == "__main__":
    main()
