"""module1 core logic: single-cell analysis on module0's raw AnnData.

Input : the raw, concatenated AnnData from module0 (spliced/unspliced
        layers, un-QC'd).
Output: a QC-filtered, normalized AnnData with PCA/neighbors/leiden
        cluster assignments — this is what module2 runs GRN inference +
        RNA velocity on.

Standard scanpy pipeline, split into one function per step so each piece
can be unit tested / swapped independently (e.g. a different HVG method
or clustering resolution).
"""

from __future__ import annotations

from typing import Any

import scanpy as sc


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
    """Module1 entry point called by `pipeline.py`.

    Parameters
    ----------
    adata  : output of module0.run() — raw, concatenated AnnData.
    config : the `module1` section of the pipeline config: `qc`, `hvg`,
             `pca`, `neighbors`, `cluster` sub-dicts.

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
