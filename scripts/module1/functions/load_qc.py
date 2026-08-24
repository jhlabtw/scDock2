"""Load_QC stage: the non-gene feature filter and the QC violin panels.

Split out of the single scdock_common.py on 2026-08-18. The file names mirror the
config-key prefixes (Load_QC_*) and the stage layout of scDock's own
Essential_files/functions/, so a setting and the code it drives are found together.
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .config import CFG
from .plotting import savefig, _scanpy_palette


def _filter_feature_types(adata, keep, label=""):
    """Drop non-gene features before any stage reads X. Returns adata, possibly a new view-copy."""
    tag = f"[{label}] " if label else ""
    if "feature_types" not in adata.var.columns:
        # No column to trust. Naming conventions are a hint, not grounds for deleting data,
        # so this warns and changes nothing.
        _sus = adata.var_names.str.startswith(("AB_", "ADT_", "HTO_", "prot_"))
        if bool(_sus.any()):
            print(f"    WARNING: {tag}var has no 'feature_types' column, but "
                  f"{int(_sus.sum())} feature names look like protein or hashing channels "
                  f"(e.g. {list(adata.var_names[_sus][:3])}). They are being treated as genes. "
                  f"See !2_results/2026-08-07_COVID647k_scale_and_batch/ section 6.")
        return adata

    _col = adata.var["feature_types"].astype(str)
    _levels = sorted(_col.unique())
    if keep is None:
        if len(_levels) > 1:
            print(f"    WARNING: {tag}var['feature_types'] has {len(_levels)} levels "
                  f"{_levels} and Load_QC_feature_types is null, so non-gene features are "
                  f"being treated as genes.")
        return adata

    _want = [keep] if isinstance(keep, str) else list(keep)
    _m = _col.isin(_want).values
    if not _m.any():
        raise ValueError(f"Load_QC_feature_types={_want} matched no features; "
                         f"var['feature_types'] levels are {_levels}")
    if bool(_m.all()):
        return adata
    _dropped = {lv: int((_col.values == lv).sum()) for lv in _levels if lv not in _want}
    print(f"    {tag}feature_types: keeping {int(_m.sum())} of {adata.n_vars} features "
          f"({', '.join(_want)}); dropped {_dropped}")
    return adata[:, _m].copy()


def plot_qc_violins(qc_df, out_dir, group_by="sample", cutoffs=None, tag="QC",
                    mito_ymax=100):
    """Violin plot of QC metrics (n_genes_by_counts / total_counts / pct_counts_mt).
    group_by = 'sample' or 'condition' (falls back to 'sample' if that column is absent). cutoffs =
    dict metric -> threshold line (or None for no lines). mito_ymax = upper limit of the
    Mito % panel (0..mito_ymax); use 100 for pre-QC (full range) and cutoff+10 for
    post-QC. Saves qc_violin_<tag>.png to out_dir. Graceful if seaborn is missing."""
    metrics = [m for m in ["n_genes_by_counts", "total_counts", "pct_counts_mt"]
               if m in qc_df.columns]
    group = group_by if (group_by in qc_df.columns and qc_df[group_by].nunique() > 1) \
        else ("sample" if "sample" in qc_df.columns else None)
    if group is None or not metrics:
        print("    [QC plot] required columns missing; skip QC violin"); return
    if len(qc_df) == 0 or qc_df[group].dropna().empty:
        print("    [QC plot] no cells to plot; skip QC violin"); return
    try:
        import seaborn as sns
    except ImportError:
        print("    [QC plot] seaborn not installed; skip QC violin (pip install seaborn)")
        return
    cutoffs = cutoffs or {}
    titles = {"n_genes_by_counts": "Genes per cell",
              "total_counts": "Total counts per cell", "pct_counts_mt": "Mito %"}
    logy = {"n_genes_by_counts": True, "total_counts": True, "pct_counts_mt": False}
    # scanpy colours a categorical by its category order, not by first appearance;
    # follow that or the two figures disagree on which sample is which colour
    order = (list(qc_df[group].cat.categories)
             if isinstance(qc_df[group].dtype, pd.CategoricalDtype)
             else sorted(pd.unique(qc_df[group]), key=str))
    order = [g for g in order if g in set(qc_df[group].dropna())]
    sns.set_theme(style="whitegrid", context="talk")
    fig, axes = plt.subplots(1, len(metrics), figsize=(max(11, len(order) * 1.1), 6),
                             squeeze=False)
    axes = axes[0]
    for ax, m in zip(axes, metrics):
        sns.violinplot(data=qc_df, x=group, y=m, order=order, hue=group,
                       hue_order=order, palette=_scanpy_palette(len(order)), legend=False,
                       inner="quart", density_norm="width", cut=0, linewidth=1.0, ax=ax)
        if cutoffs.get(m) is not None:
            ax.axhline(cutoffs[m], color="#333", ls="--", lw=1.2, zorder=5)
            ax.text(0.99, cutoffs[m], f" cutoff {cutoffs[m]:g}", color="#333",
                    va="bottom", ha="right", transform=ax.get_yaxis_transform(), fontsize=10)
        if logy.get(m):
            ax.set_yscale("log")
        elif m == "pct_counts_mt":
            ax.set_ylim(0, mito_ymax)      # mito %: 0..mito_ymax (100 pre-QC; cutoff+10 post-QC)
        else:
            ax.set_ylim(bottom=0)
        # log-scaled panels never touch y=0 and their gridlines are powers of ten
        # (e.g. 10^3, 10^4) rather than a linear ladder; label that explicitly so a
        # reader isn't left to infer it from the tick format alone.
        _title = titles.get(m, m) + (" (log scale)" if logy.get(m) else "")
        ax.set_title(_title, fontsize=14, fontweight="bold")
        _ylabel = m + (" (log)" if logy.get(m) else "")
        ax.set_xlabel(""); ax.set_ylabel(_ylabel, fontsize=11)
        ax.tick_params(axis="x", rotation=90, labelsize=8)
        sns.despine(ax=ax)
    fig.suptitle(f"QC metrics per {group} ({tag})", fontsize=16, fontweight="bold", y=1.02)
    fig.tight_layout()
    out = os.path.join(out_dir, f"qc_violin_{tag}.png")
    savefig(fig, out); plt.close(fig)
    print(f"    [QC plot] saved {out}")
