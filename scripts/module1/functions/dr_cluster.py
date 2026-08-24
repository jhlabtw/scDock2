"""DR_Cluster stage: the scree elbow and its two plots.

Split out of the single scdock_common.py on 2026-08-18. The file names mirror the
config-key prefixes (DR_Cluster_*) and the stage layout of scDock's own
Essential_files/functions/, so a setting and the code it drives are found together.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .plotting import savefig


def geometric_elbow(var_ratio):
    """Max perpendicular distance from line connecting first to last point."""
    n = len(var_ratio)
    x = np.arange(n, dtype=float)
    y = np.array(var_ratio, dtype=float)
    p1 = np.array([x[0], y[0]])
    p2 = np.array([x[-1], y[-1]])
    d = p2 - p1
    d_norm = d / np.linalg.norm(d)
    vecs = p1 - np.column_stack([x, y])
    dists = np.abs(d_norm[0] * vecs[:, 1] - d_norm[1] * vecs[:, 0])
    n_pcs = int(np.argmax(dists)) + 1
    # The scree elbow finds where variance stops dropping steeply, which sits far below
    # where biological signal ends. Measured on GSE131907 (208,501 cells): the elbow
    # returned 7, and at 7 PCs NK cells never form a majority cluster at ANY resolution
    # (max purity 28.7% even at 78 clusters) while at 30 PCs they do (73.6% at 39
    # clusters, every seed). Seurat's own tutorial notes PCs 12-13 define rare immune
    # subsets. Every logged run in this project elbowed to 7-11, i.e. below that. Also
    # note the elbow is not scale-invariant: the chord ends at the last computed PC, so
    # the answer depends on n_comps. Warn loudly rather than fail silently.
    if n_pcs < 20:
        print(f"    WARNING: geometric elbow chose n_pcs={n_pcs} (<20). The scree elbow "
              f"underestimates the dimensionality needed to resolve minor lineages; "
              f"scanpy's effective default is 50. Set DR_Cluster_dims explicitly. "
              f"Evidence: !2_results/2026-08-06_LUAD_full_GPUvsCPU_timing/")
    return n_pcs


def _elbow_fig(yvals, ylabel, title, path, pcs, cum, n_pcs, elbow_pc, manual):
    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    ax.plot(pcs, yvals, 'o-', markersize=3, color="#3D6FC7", linewidth=1.2)
    _used_cv = cum[min(n_pcs, len(cum)) - 1]
    ax.axvline(x=n_pcs, color="#C74E3D", linestyle='-', linewidth=1.6,
               label=f'used: PC{n_pcs} ({"manual" if manual else "auto elbow"}), '
                     f'cum. var {_used_cv:.1%}')
    if manual and elbow_pc != n_pcs:
        _elb_cv = cum[min(elbow_pc, len(cum)) - 1]
        ax.axvline(x=elbow_pc, color="#6b7280", linestyle='--', linewidth=1.3,
                   label=f'scree elbow would pick: PC{elbow_pc}, cum. var {_elb_cv:.1%}')
    ax.set_xlabel('PC'); ax.set_ylabel(ylabel)
    ax.set_title(title); ax.legend(fontsize=8, frameon=False)
    plt.tight_layout()
    savefig(fig, path)
    plt.close(fig)
    print(f"    Saved -> {path}")
