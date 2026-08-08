import argparse
import os

import numpy as np
import pandas as pd
import regvelo as rgv
import scanpy as sc
import scvelo as scv


def parse_args():
    parser = argparse.ArgumentParser(description="Data processing and add prior GRN to data")
    parser.add_argument("--adata", required=True, help="Path to input .h5ad file")
    parser.add_argument("--grn", required=True, help="Path to prior GRN .parquet file")
    parser.add_argument("--output_dir", required=True, help="Directory to write output files to")
    parser.add_argument(
        "--processing",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Run the full QC/normalization pipeline (default). "
        "Use --no-processing if adata is already preprocessed and you want to "
        "keep all genes (no filtering) when adding the prior GRN.",
    )
    return parser.parse_args()


def ensure_spliced_unspliced(adata):
    """Rename mature/nascent(/ambiguous) layers to spliced/unspliced if needed."""
    if "spliced" in adata.layers and "unspliced" in adata.layers:
        return adata

    if "mature" in adata.layers and "nascent" in adata.layers:
        if "ambiguous" in adata.layers:
            adata.layers["spliced"] = adata.layers["mature"] + adata.layers["ambiguous"]
            del adata.layers["ambiguous"]
        else:
            adata.layers["spliced"] = adata.layers["mature"].copy()
        adata.layers["unspliced"] = adata.layers["nascent"].copy()

        del adata.layers["mature"]
        del adata.layers["nascent"]
    else:
        raise ValueError(
            "adata.layers must contain either ('spliced', 'unspliced') or "
            "('mature', 'nascent') to proceed."
        )

    return adata


def run_processing(adata, output_dir):
    # Filter low expressed genes and cells
    sc.pp.filter_genes(adata, min_cells=10)
    sc.pp.filter_cells(adata, min_genes=200)
    adata.var["Gene"] = adata.var_names
    adata.obs["CellID"] = adata.obs_names

    # Remain splcied to adata.X
    adata.X = adata.layers["spliced"].copy()
    sc.pp.calculate_qc_metrics(adata, inplace=True)

    scv.pp.filter_genes(adata, min_shared_counts=20)

    # Re-filter cells that ended up with zero counts among the remaining
    # genes; otherwise normalize_per_cell divides by zero and produces
    # inf values that break highly_variable_genes downstream.
    sc.pp.filter_cells(adata, min_counts=1)

    # Normalize the adata.X, spliced/Unspliced
    scv.pp.normalize_per_cell(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=3000)
    adata = adata[:, adata.var["highly_variable"]].copy()

    # Reuse an existing embedding (e.g. from a pre-processed reference atlas)
    # if one is already present, instead of recomputing PCA from scratch on
    # the HVG-filtered spliced counts.
    n_pcs = 30
    if "X_pca" not in adata.obsm or adata.obsm["X_pca"].shape[1] < n_pcs:
        sc.tl.pca(adata)
    sc.pp.neighbors(adata, n_pcs=n_pcs, n_neighbors=50)
    sc.tl.leiden(adata, resolution=1)
    sc.tl.umap(adata)
    scv.pp.moments(adata, n_pcs=None, n_neighbors=None)

    scv.pl.scatter(
        adata,
        basis="umap",
        title="",
        color=["leiden"],
        legend_loc="on data",
        save=os.path.join(output_dir, "umap_leiden.png"),
        show=False,
    )

    return adata


def add_prior_grn(adata, grn_path, processing):
    GRN = pd.read_parquet(grn_path, engine="fastparquet")

    if not processing:
        # Keep all genes; don't filter anything out.
        adata = rgv.pp.set_prior_grn(adata, GRN.T, keep_dim=True)

        velocity_genes = rgv.pp.preprocess_data(adata.copy()).var_names.tolist()
        TF = adata.var_names[adata.uns["skeleton"].sum(1) != 0]

        adata = rgv.pp.preprocess_data(adata, filter_on_r2=False)

        adata.var["velocity_genes"] = adata.var_names.isin(velocity_genes)
        adata.var["TF"] = adata.var_names.isin(TF)

        return adata

    # 對齊 adata 和 GRN 裡面的 gene，刪掉一些不重要的基因
    adata = rgv.pp.set_prior_grn(adata, GRN.T)

    # 留下最有 velocity information 的 gene
    velocity_genes = rgv.pp.preprocess_data(adata.copy()).var_names.tolist()

    # select TFs that regulate at least one gene
    TF = adata.var_names[adata.uns["skeleton"].sum(1) != 0]
    var_mask = np.union1d(TF, velocity_genes)

    adata = adata[:, var_mask].copy()

    # update skeleton matrix
    adata.uns["skeleton"] = adata.uns["skeleton"].loc[adata.var_names.tolist(), adata.var_names.tolist()]

    adata = rgv.pp.filter_genes(adata)

    # perform min-max scaling
    adata = rgv.pp.preprocess_data(adata, filter_on_r2=False)

    adata.var["velocity_genes"] = adata.var_names.isin(velocity_genes)
    adata.var["TF"] = adata.var_names.isin(TF)

    return adata


def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    adata = sc.read_h5ad(args.adata)
    adata = ensure_spliced_unspliced(adata)

    if args.processing:
        adata = run_processing(adata, args.output_dir)

    adata = add_prior_grn(adata, args.grn, args.processing)

    out_path = os.path.join(args.output_dir, "adata_processed_velo.h5ad")
    adata.write_h5ad(out_path)
    print(f"Saved processed adata to {out_path}")


if __name__ == "__main__":
    main()
