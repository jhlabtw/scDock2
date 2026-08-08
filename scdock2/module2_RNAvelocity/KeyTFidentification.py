import argparse
import os

import networkx as nx
import numpy as np
import pandas as pd
import scanpy as sc


def parse_args():
    parser = argparse.ArgumentParser(description="Infer the Key Transcription Factors (TFs) from GRN.")
    parser.add_argument("--GRN", required=True, help="Path to input GRN parquet file")
    parser.add_argument("--adata", required=True, help="Path to input raw .h5ad file")
    parser.add_argument("--output_dir", required=True, help="Directory to write output files to")
    parser.add_argument(
        "--top_n", type=int, default=None,
        help="Only keep the top N TFs by out_degree (default: keep all identified TFs)",
    )
    return parser.parse_args()


def compute_average_expression(adata, genes):
    """Mean CPM + log1p expression of each gene across all cells, aligned to `genes`."""
    adata = adata.copy()  # keep the caller's raw adata untouched
    sc.pp.normalize_total(adata, target_sum=1e6)  # CPM
    sc.pp.log1p(adata)

    X = adata.X
    means = np.asarray(X.mean(axis=0)).ravel()  # works for dense and sparse X
    expr = pd.Series(means, index=adata.var_names)
    return expr.reindex(genes)


def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    adata = sc.read_h5ad(args.adata)
    GRN = pd.read_parquet(args.GRN)

    # GRN is a square TF x gene adjacency matrix (see processDataAddGRN.py):
    # only rows corresponding to real TFs have any outgoing edge, so a
    # non-zero row sum (= out_degree) is exactly how a gene qualifies as TF.
    out_degree = GRN.sum(axis=1)
    tf_genes = out_degree[out_degree > 0].index

    # Use a DiGraph so "degrees" (in+out) and "out_degree" stay distinct;
    # GRN is not symmetric (TF -> target), so the default undirected Graph
    # would silently mangle the edges.
    G = nx.from_pandas_adjacency(GRN, create_using=nx.DiGraph)
    degrees = pd.Series(dict(G.degree()))

    avg_expr = compute_average_expression(adata, GRN.index)
    missing = avg_expr[avg_expr.isna()].index.tolist()
    if missing:
        print(f"Warning: {len(missing)} GRN genes not found in adata, e.g. {missing[:5]}")

    table = pd.DataFrame({
        "gene_name": GRN.index,
        "out_degree": out_degree.reindex(GRN.index).values,
        "degrees": degrees.reindex(GRN.index).values,
        "average_expression": avg_expr.values,
    })

    table = table[table["gene_name"].isin(tf_genes)]
    table = table.sort_values("out_degree", ascending=False).reset_index(drop=True)

    if args.top_n is not None:
        table = table.head(args.top_n)

    out_path = os.path.join(args.output_dir, "key_TF_table.csv")
    table.to_csv(out_path, index=False)
    print(f"Saved {len(table)} key TFs to {out_path}")


if __name__ == "__main__":
    main()
