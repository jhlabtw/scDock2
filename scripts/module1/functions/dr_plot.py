"""DR_Plot stage: the UMAP/tSNE figure and its centroid labels.

Split out of the single scdock_common.py on 2026-08-18. The file names mirror the
config-key prefixes (DR_Plot_*) and the stage layout of scDock's own
Essential_files/functions/, so a setting and the code it drives are found together.
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import scanpy as sc

from .config import CFG
from .plotting import savefig


def add_centroid_labels(adata, ax, col=None, reduction='umap'):
    col = col or CFG.PLOT_GROUP_BY
    coords = adata.obsm[f'X_{reduction}']
    _bbox = dict(boxstyle='round,pad=0.25', fc='white', ec='0.5', alpha=0.7) if CFG.PLOT_LABEL_BOX else None
    for ct in adata.obs[col].unique():
        mask = (adata.obs[col] == ct).values
        cx, cy = coords[mask, 0].mean(), coords[mask, 1].mean()
        ax.text(cx, cy, ct, fontsize=CFG.LABEL_SIZE, fontweight='normal',
                color=CFG.PLOT_LABEL_COLOR, ha='center', va='center', bbox=_bbox,
                path_effects=[pe.withStroke(linewidth=2, foreground='white')])


def restore_axes(ax, xlabel='UMAP1', ylabel='UMAP2'):
    for spine in ax.spines.values():
        spine.set_visible(True)
    ax.tick_params(which='both',
                   bottom=True, left=True,
                   labelbottom=True, labelleft=True,
                   labelsize=8, length=3)
    ax.set_xlabel(xlabel, fontsize=10)
    ax.set_ylabel(ylabel, fontsize=10)


def plot_umap(adata, outpath, res_label, reduction='umap'):
    xlabel = 'tSNE1' if reduction == 'tsne' else 'UMAP1'
    ylabel = 'tSNE2' if reduction == 'tsne' else 'UMAP2'
    plot_fn = sc.pl.tsne if reduction == 'tsne' else sc.pl.umap
    fig, ax = plt.subplots(figsize=(CFG.FIG_WIDTH, CFG.FIG_HEIGHT))
    plot_fn(adata, color=CFG.PLOT_GROUP_BY,
            legend_loc='right margin', legend_fontsize=9,
            title=f'{CFG.PLOT_GROUP_BY} ({res_label})',
            size=CFG.PT_SIZE, alpha=CFG.ALPHA, frameon=True,
            ax=ax, show=False)
    # Force a single-column legend: scanpy's 'right margin' auto-wraps many
    # categories into 2 columns, which widens the margin and squashes the UMAP.
    _leg = ax.get_legend()
    if _leg is not None:
        _handles = list(getattr(_leg, "legend_handles", getattr(_leg, "legendHandles", [])))
        _labels = [t.get_text() for t in _leg.get_texts()]
        _leg.remove()
        ax.legend(_handles, _labels, loc='center left', bbox_to_anchor=(1.02, 0.5),
                  ncol=1, frameon=False, fontsize=9, markerscale=1.0,
                  handletextpad=0.4, labelspacing=0.35, borderaxespad=0.0)
    restore_axes(ax, xlabel=xlabel, ylabel=ylabel)
    if CFG.PLOT_LABEL:
        add_centroid_labels(adata, ax, col=CFG.PLOT_GROUP_BY, reduction=reduction)
    plt.tight_layout()
    savefig(fig, outpath, format='png')
    plt.close(fig)
    print(f"    Saved -> {outpath}")
