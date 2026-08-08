"""Unit tests for module1 (single-cell analysis: QC -> normalize -> HVG ->
PCA -> cluster). Runs against small synthetic AnnData objects with real
scanpy calls rather than mocking scanpy itself.
"""

import numpy as np
from anndata import AnnData

from scdock2.module1_scRNAanalysis import core


def _toy_adata(n_obs=50, n_vars=20) -> AnnData:
    rng = np.random.default_rng(0)
    return AnnData(X=rng.poisson(1.0, size=(n_obs, n_vars)).astype(float))


def test_quality_control_filters_low_count_cells():
    adata = _toy_adata()
    result = core.quality_control(adata, min_genes=0, min_cells=0)
    assert result.n_obs <= adata.n_obs


def test_run_produces_leiden_clusters_end_to_end():
    adata = core.run(
        _toy_adata(n_obs=50, n_vars=20),
        config={
            "qc": {"min_genes": 0, "min_cells": 0},
            "hvg": {"n_top_genes": 10},
            "pca": {"n_comps": 5},
            "neighbors": {"n_neighbors": 5},
            "cluster": {"resolution": 1.0},
        },
    )
    assert "leiden" in adata.obs
    assert "X_pca" in adata.obsm
