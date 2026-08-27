"""Markers_Annotation stage: marker-list parsing and the scType overlap score.
"""

import numpy as np
import pandas as pd


def parse_genes(gene_str):
    if pd.isna(gene_str) or str(gene_str).strip() == '':
        return []
    return [g.strip().upper() for g in str(gene_str).split(',') if g.strip()]


def sctype_score(cluster_genes_upper, pos_genes, neg_genes):
    pos = set(pos_genes) & cluster_genes_upper
    neg = set(neg_genes) & cluster_genes_upper
    n = max(len(pos_genes) + len(neg_genes), 1)
    return (len(pos) - len(neg)) / np.sqrt(n)
