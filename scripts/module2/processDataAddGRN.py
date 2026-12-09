import argparse
import os

import numpy as np
import pandas as pd
import regvelo as rgv
import scanpy as sc
import scvelo as scv
import mygene # Transfer the gene Ensembl ID to gene symbol


def parse_args():
    parser = argparse.ArgumentParser(description="Data processing and add prior GRN to data")
    parser.add_argument("--adata", required=True, help="Path to input .h5ad file")
    parser.add_argument("--grn", required=True, help="Path to prior GRN .parquet file")
    parser.add_argument("--output_dir", required=True, help="Directory to write output files to")
    parser.add_argument("--species", required=True, choices=["human", "mouse"], help="Species of the dataset")
    parser.add_argument(
        "--processing",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Run the full QC/normalization pipeline (default). "
        "Use --no-processing if adata is already preprocessed and you want to "
        "keep all genes (no filtering) when adding the prior GRN.",
    )
    parser.add_argument(
        "--include-ambiguous",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="When the input has a separate 'ambiguous' layer, fold it into 'spliced' "
        "(mature + ambiguous) -- the conventional way to count them (default). Pass "
        "--no-include-ambiguous to keep 'spliced' as mature-only and leave 'ambiguous' "
        "as its own untouched layer.",
    )
    return parser.parse_args()

def convert_ensembl_to_symbol(adata, species="human"):
    """ Transfer the Ensembl ID to Gene Symbol in adata.var_names"""
    # 1. 拿掉 Ensembl ID 的版本號（例如把 'ENSG00000144644.14' 變成 'ENSG00000144644'）
    cleaned_ensg = [g.split(".")[0] for g in adata.var_names]

    # 2. 使用 mygene 查詢對應的 Gene Symbol
    mg = mygene.MyGeneInfo()
    queries = mg.querymany(
        cleaned_ensg, scopes="ensembl.gene", fields="symbol", species=species
    )

    # 3. 建立對照字典
    mapping = {}
    for q in queries:
        if "symbol" in q:
            mapping[q["query"]] = q["symbol"]

    # 4. 把對應成功的 Symbol 換上去，沒對應成功的保留原樣（或捨棄）
    new_gene_names = [mapping.get(eng, eng) for eng in cleaned_ensg]

    # 5. 檢查是否有重複的基因名（Symbol 常常會有重複，必須去重）
    adata.var_names = new_gene_names
    adata.var_names_make_unique()

    print("轉換完成！現在的基因名範例:", adata.var_names[:10])
    return adata


def ensure_spliced_unspliced(adata, include_ambiguous=True):
    """Rename mature/nascent(/ambiguous) layers to spliced/unspliced if needed.

    include_ambiguous: when a separate 'ambiguous' layer is present, fold it into
    'spliced' (mature + ambiguous) -- the conventional way to count them (default,
    matches prior behavior). Pass False to keep 'spliced' as mature-only and leave
    'ambiguous' as its own layer, untouched.
    """
    if "spliced" in adata.layers and "unspliced" in adata.layers:
        return adata

    if "mature" in adata.layers and "nascent" in adata.layers:
        if "ambiguous" in adata.layers and include_ambiguous:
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


def ensure_counts_layer(adata):
    """Copy raw counts from adata.X into adata.layers["counts"] when it's missing.

    KeyTFidentification.py's regulon_activity method normalizes
    layers["counts"] itself. module1 always writes that layer, but data that
    starts at module2 (e.g. a downloaded atlas) may only have raw counts in X.
    X is copied only when it holds non-negative whole numbers; a normalized or
    scaled X is left alone with a warning.
    """
    if "counts" in adata.layers:
        return
    # Check a sample: the stored values of a sparse X, or the first rows of a dense one.
    if hasattr(adata.X, "tocsr"):
        values = adata.X.tocsr()[:1000].data
    else:
        values = np.asarray(adata.X[:1000]).ravel()
    if values.size and (values.min() < 0 or not np.allclose(values, np.round(values))):
        print("WARNING: adata has no 'counts' layer and adata.X is not raw counts; "
              "KeyTFidentification.py --method regulon_activity will fail without it.")
        return
    adata.layers["counts"] = adata.X.copy()
    print("adata had no 'counts' layer; copied the raw counts in adata.X into it.")


def neighbor_graph_problem(adata):
    """Return why adata's neighbor graph can't be reused, or None if it can.

    Applies the same tests scVelo does before it uses a graph: velocity_graph()
    stops when any cell has no neighbors, and its neighbors_to_be_recomputed()
    rejects a graph whose largest neighbor count is more than 10x its smallest.
    A graph can fail these when it was computed outside this pipeline (e.g. a
    downloaded atlas's scVI graph) or when cells were dropped after it was built.
    """
    neighbors = adata.uns.get("neighbors")
    if not isinstance(neighbors, dict) or "params" not in neighbors:
        return "no neighbor graph"
    distances_key = neighbors.get("distances_key", "distances")
    connectivities_key = neighbors.get("connectivities_key", "connectivities")
    for key in (distances_key, connectivities_key):
        if key not in adata.obsp:
            return f"adata.obsp['{key}'] is missing"
    n_neighs = np.asarray((adata.obsp[distances_key] > 0).sum(axis=1)).ravel()
    if n_neighs.min() == 0:
        n_empty = int((n_neighs == 0).sum())
        return f"{n_empty} cells have no neighbors"
    if n_neighs.max() * 0.1 > n_neighs.min():
        return (f"neighbor counts per cell range from {n_neighs.min()} to "
                f"{n_neighs.max()}")
    return None


def ensure_valid_neighbors(adata):
    """Keep adata's neighbor graph when scVelo can use it, otherwise rebuild it.

    The rebuild keeps the representation the old graph was built on (module1's
    X_pca_harmony or X_scVI, say) when that embedding is still in adata.obsm,
    and its n_neighbors; otherwise it uses X_pca and 50 neighbors, the same as
    the from-scratch path.
    """
    problem = neighbor_graph_problem(adata)
    if problem is None:
        return
    params = adata.uns.get("neighbors", {}).get("params", {})
    use_rep = params.get("use_rep")
    if use_rep not in adata.obsm:
        use_rep = "X_pca"
    n_neighbors = int(params.get("n_neighbors", 50))
    print(f"Recomputing the neighbor graph ({problem}): "
          f"use_rep={use_rep}, n_neighbors={n_neighbors}.")
    sc.pp.neighbors(adata, use_rep=use_rep, n_neighbors=n_neighbors)


def run_processing(adata, output_dir):
    adata.var["Gene"] = adata.var_names
    adata.obs["CellID"] = adata.obs_names

    # Velocity-specific gene filtering (needs enough *shared* spliced+unspliced counts) --
    # independent of whatever adata.X currently holds, so this runs regardless of whether
    # X/HVG/PCA below get reused from module1 or computed from scratch.
    
    scv.pp.filter_genes(adata, min_shared_counts=20)
    

    # Re-filter cells that ended up with zero spliced counts among the remaining genes;
    # otherwise normalize_per_cell (below, or inside scv.pp.moments later) divides by zero
    # and produces inf values that break highly_variable_genes/moments downstream. Filtered
    # on the spliced layer directly, not adata.X -- when X is already module1's log1p/scaled
    # representation (see below), summing it wouldn't mean "counts" any more.
    _spliced_totals = np.asarray(adata.layers["spliced"].sum(axis=1)).ravel()
    adata = adata[_spliced_totals > 0].copy()
    scv.pp.normalize_per_cell(adata)

    # Reuse module1's log1p-normalized, HVG-selected X when this adata already carries it
    # (module1's --output-hvg / adata_annotated_sctype.h5ad: "highly_variable" set and a
    # scaled, HVG-only X) instead of redoing normalize/log1p/HVG-selection here. Falls back
    # to computing them from the spliced layer -- the old behavior -- when they're missing,
    # e.g. run standalone on data that never went through module1.
    if "highly_variable" not in adata.var.columns or not adata.var["highly_variable"].any():
        adata.X = adata.layers["spliced"].copy()
        sc.pp.log1p(adata)
        sc.pp.highly_variable_genes(adata, n_top_genes=3000)
        adata = adata[:, adata.var["highly_variable"]].copy()

    # Reuse an existing embedding (module1's PCA, or one from a pre-processed reference
    # atlas) if one is already present, instead of recomputing PCA from scratch on the
    # HVG-filtered spliced counts. n_pcs follows however many components that embedding
    # actually has, rather than a hardcoded number, so a reused PCA is used in full.
    if "X_pca" not in adata.obsm:
        sc.tl.pca(adata)
        n_pcs = adata.obsm["X_pca"].shape[1]
        sc.pp.neighbors(adata, n_pcs=n_pcs, n_neighbors=50)

    # A reused embedding can come with a neighbor graph that scVelo can't use:
    # one built outside this pipeline, or one that lost neighbors when cells
    # were filtered out above. Check it now so scv.pp.moments and
    # velocity_graph don't run on it.
    ensure_valid_neighbors(adata)

    # Keep module1's own cluster identity instead of overwriting it with a fresh
    # leiden run: module1's obs["leiden"] survives untouched through the filtering/
    # HVG-subset above (row-indexed, so it stays correctly aligned to whichever
    # cells/order remain), and reusing it is what keeps module1's and module2's
    # plots (and RegVelo_analysis.py's --class_key, which defaults to "leiden")
    # referring to the *same* clusters instead of two independently-computed ones.
    # Only recompute here if it's genuinely missing (e.g. adata never went through
    # module1's annotation step).
    if "leiden" not in adata.obs:
        print("adata.obs['leiden'] not found -- module1's clustering wasn't carried "
              "in with this adata; running a fresh leiden here instead.")
        sc.tl.leiden(adata, resolution=1)

    # Same reuse logic as leiden above: keep module1's own UMAP embedding when this
    # adata already carries one instead of recomputing it.
    if "X_umap" not in adata.obsm:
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
    if "ENSG" in adata.var_names[0]:
            adata = convert_ensembl_to_symbol(adata, species=args.species)
    adata = ensure_spliced_unspliced(adata, include_ambiguous=args.include_ambiguous)
    ensure_counts_layer(adata)

    if args.processing:
        adata = run_processing(adata, args.output_dir)

    adata = add_prior_grn(adata, args.grn, args.processing)

    out_path = os.path.join(args.output_dir, "adata_processed_velo.h5ad")
    adata.write_h5ad(out_path)
    print(f"Saved processed adata to {out_path}")


if __name__ == "__main__":
    main()
