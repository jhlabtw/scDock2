#!/usr/bin/env python
"""Command-line RegVelo analysis pipeline.

Example:
    python RegVelo_analysis.py \\
        --input adata_processed_velo.h5ad \\
        --output_dir results/regvelo_run1
"""

import argparse
import os

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import cellrank as cr
import scanpy as sc
import scvelo as scv
import scvi
from regvelo import REGVELOVI

import regvelo as rgv

import torch

# Fixed pipeline settings
MODEL_NAME = "regvelo_model"
N_SAMPLES = 30
TRAIN_BATCH_SIZE = 5000
OUTPUT_BATCH_SIZE = 5000
CLUSTER_KEY = "leiden"
SEED = 0
FIGURE_DPI = 200  # velocity stream plots; the 80 dpi of set_figure_params is for the screen


def min_max_scaling(data):
    """Compute min and max values for each feature."""
    min_vals = np.min(data, axis=0)
    max_vals = np.max(data, axis=0)

    # Perform min-max scaling
    scaled_data = (data - min_vals) / (max_vals - min_vals)

    return scaled_data


def parse_args():
    parser = argparse.ArgumentParser(description="Run the RegVelo velocity + trajectory analysis pipeline.")
    parser.add_argument("--input",required=True,help="Path to the input h5ad file (e.g. adata_processed_velo.h5ad).",)
    parser.add_argument("--output_dir",required=True,help="Directory to write the trained model, output h5ad, and figures to.",)
    parser.add_argument("--class_key",default="CellClass",help="adata.obs column used to color the class-level velocity plot (default: %(default)s).",)
    return parser.parse_args()


def velocity_stream_plot(adata, key, path):
    """Velocity streamlines colored by `key`, each category named on its cells.

    scvelo's default label is large and bold, so with many categories or long
    names (cell types) the labels pile up and hide the arrows. Smaller,
    normal-weight labels with a white outline stay readable on top of the
    streamlines, and smaller, half-transparent cells keep the arrows visible.
    Labels that still overlap are pushed apart with adjustText, with a thin
    line back to where scvelo put them.
    """
    fig, ax = plt.subplots(figsize=(9, 7))
    scv.pl.velocity_embedding_stream(
        adata, basis="umap", color=key, title=key, ax=ax, show=False,
        legend_loc="on data", legend_fontsize=8, legend_fontweight="normal",
        legend_fontoutline=2, size=20, alpha=0.5,
        linewidth=0.8, arrow_size=1.0, density=1.5,
    )
    repel_labels(ax)
    fig.savefig(path, dpi=FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)


def repel_labels(ax):
    """Push apart the category labels scvelo wrote on the plot (ax.texts)."""
    texts = [t for t in ax.texts if t.get_text()]
    try:
        from adjustText import adjust_text
    except ImportError:  # optional: labels then stay where scvelo put them
        print("adjustText not installed; overlapping velocity plot labels are left as they are.")
        return
    if len(texts) > 1:
        adjust_text(
            texts, ax=ax, expand=(1.15, 1.3), ensure_inside_axes=True,
            arrowprops=dict(arrowstyle="-", color="0.35", lw=0.5),
        )


def main():
    args = parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    figures_dir = os.path.join(args.output_dir, "figures")
    os.makedirs(figures_dir, exist_ok=True)
    model_path = os.path.join(args.output_dir, MODEL_NAME)

    scvi.settings.seed = SEED
    scv.settings.verbosity = 3
    cr.settings.verbosity = 2
    plt.rcParams["svg.fonttype"] = "none"
    scv.settings.set_figure_params(
        "scvelo", dpi=80, transparent=True, fontsize=14, color_map="viridis"
    )

    adata = sc.read_h5ad(args.input)
    adata_baseline = adata

    sc.pl.umap(adata_baseline, color=CLUSTER_KEY, show=False)
    plt.savefig(os.path.join(figures_dir, "umap_cluster.png"), bbox_inches="tight")
    plt.close()

    TF = adata_baseline.var_names[adata_baseline.var["TF"]]

    #### Velocity pipeline
    W = adata_baseline.uns["skeleton"].copy()
    W = torch.tensor(np.array(W)).int()
    W = W.T

    # 設定模型 VAE 架構
    REGVELOVI.setup_anndata(adata_baseline, spliced_layer="Ms", unspliced_layer="Mu")
    vae = REGVELOVI(adata_baseline, W=W, regulators=TF)

    # 有用到 GPU
    vae.train(batch_size=min(adata.shape[0], TRAIN_BATCH_SIZE))
    vae.save(model_path)

    # 這一步有用到 GPU
    rgv.tl.set_output(
        adata_baseline, vae, n_samples=N_SAMPLES, batch_size=adata_baseline.n_obs
    )

    ## Trajectory
    vae_sr = REGVELOVI.load(model_path, adata)
    rgv.tl.set_output(
        adata, vae_sr, n_samples=N_SAMPLES, batch_size=OUTPUT_BATCH_SIZE
    )

    adata.obs["latent_time"] = min_max_scaling(adata.layers["fit_t"].mean(1))
    scv.settings.set_figure_params(
        "scvelo", dpi=80, transparent=True, fontsize=14, color_map="viridis"
    )

    sc.pl.umap(
        adata,
        title=["latent_time"],
        color=["latent_time"],
        legend_loc="on data",
        show=False,
    )
    plt.savefig(os.path.join(figures_dir, "umap_latent_time.png"), bbox_inches="tight")
    plt.close()

    scv.tl.velocity_graph(adata)

    velocity_stream_plot(
        adata, args.class_key,
        os.path.join(figures_dir, "velocity_embedding_stream_class.png"),
    )
    velocity_stream_plot(
        adata, CLUSTER_KEY,
        os.path.join(figures_dir, "velocity_embedding_stream_cluster.png"),
    )

    # latent_time stays min-max scaled to [0, 1] (set above); do not overwrite it here
    scv.pl.scatter(
        adata,
        basis="umap",
        title="",
        color=["latent_time"],
        legend_loc="on data",
        show=False,
    )
    plt.savefig(
        os.path.join(figures_dir, "scatter_latent_time.png"), bbox_inches="tight"
    )
    plt.close()

    output_h5ad = os.path.join(args.output_dir, "adata_regvelo_output.h5ad")
    adata.write_h5ad(output_h5ad)

    print(f"Model saved to: {model_path}")
    print(f"Figures saved to: {figures_dir}")
    print(f"Output AnnData saved to: {output_h5ad}")
    print(
        "To identify key TFs from this model's refined GRN, run:\n"
        f"  python KeyTFidentification.py --input {output_h5ad} --model {model_path} "
        f"--output_dir <output_dir>"
    )


if __name__ == "__main__":
    main()
