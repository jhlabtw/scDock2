"""
scDock — GPU pipeline (rapids-singlecell) + sc-type annotation + LIANA
  Clustering resolution is taken from DR_Cluster_resolution (or
  Run_Integration_resolution when integration is enabled).
Merged from: pipeline_cpu.py, pipeline_annotation_sctype.py
UMAP plotting helpers are defined in this file
Config-driven via config.yaml
"""

import sys, time, os, glob, json
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import yaml

# Everything backend-independent -- QC filtering, the scree elbow, scType scoring, the
# plots, and the whole LIANA post-processing layer -- lives in one module so the CPU, GPU
# and scVI pipelines cannot drift apart again. They had: see the note at the top of
# functions/__init__.py for what each copy had silently stopped agreeing on.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import functions as _common
from functions import (
    _filter_feature_types, geometric_elbow, _elbow_fig, parse_genes, sctype_score,
    add_centroid_labels, restore_axes, plot_umap, plot_qc_violins,
    _liana_one, _sig, _circle_counts, _heatmap_celltype, _circle,
    _diff_table, _comparison_bubble, _single_bubble, _reproducibility,
    select_top_comparison, select_top_single, write_docking_inputs,
)


# ── Load config ────────────────────────────────────────────────────────────────
# SCDOCK_CONFIG picks the config file: an absolute path is used as-is, a bare name is
# looked up next to this script and then in the cwd. Defaults to config.yaml.
_cfg_name = os.environ.get("SCDOCK_CONFIG", "config.yaml")
if os.path.isabs(_cfg_name):
    _cfg_path = _cfg_name
else:
    _here = os.path.join(os.path.dirname(os.path.abspath(__file__)), _cfg_name)
    _cfg_path = _here if os.path.exists(_here) else os.path.abspath(_cfg_name)
if not os.path.exists(_cfg_path):
    raise FileNotFoundError(
        f"config '{_cfg_name}' not found (looked next to the script and in {os.getcwd()}). "
        "Set SCDOCK_CONFIG to an existing file."
    )
print(f"    [cfg] using {_cfg_path}")
with open(_cfg_path) as f:
    cfg = _common.TrackedConfig(yaml.safe_load(f))

# ── Settings ──────────────────────────────────────────────────────────────────
OUT_DIR           = cfg.get("output_dir",                               "./output_v2")

DATA_DIR          = cfg.get("Load_QC_input_files",                      "./data/raw")
INPUT_TYPE        = cfg.get("Load_QC_input_type",                       "multi10x")
SPECIES           = cfg.get("Load_QC_species",                          "mouse")
MIN_GENES         = cfg.get("Load_QC_min_features",                     200)
MAX_GENES         = cfg.get("Load_QC_max_features",                     None)
MIN_CELLS         = cfg.get("Load_QC_min_cells",                        3)
MAX_MITO_PCT      = cfg.get("Load_QC_max_mito",                         0.1) * 100
METADATA_FILE     = cfg.get("Load_QC_metadata_file",                    None)
VERBOSE           = cfg.get("Load_QC_verbose",                          2)
MAX_SAMPLES       = cfg.get("Load_QC_max_samples",                      None)
SPECIFIC_SAMPLES  = cfg.get("Load_QC_specific_samples",                 None)
SAMPLE_KEY        = cfg.get("Load_QC_sample_key",                       None)   # h5ad input: obs column to use as "sample" (e.g. "Donor"); null = look for sample/Sample

# Public portal h5ads usually ship a processed X (log-normalised, often scaled) and keep the
# integer counts in a layer. Everything downstream here -- QC cutoffs, normalize_total, HVG,
# scType scores -- assumes X holds counts, so name the layer and it is promoted to X on load.
# E-MTAB-10026 is the case in point: its X ranges -7.98..8.20 (z-scored) while
# layers['raw'] is integer 1..17490. null = X already holds counts.
COUNTS_LAYER      = cfg.get("Load_QC_counts_layer",                     None)

# Writing the annotated h5ad is the single largest artefact a run produces (4.4 GB at 208k
# cells, ~10 GB at 647k). Benchmark and sweep runs only need the metrics and the obs table,
# so allow the write to be skipped. Default true keeps existing behaviour.
SAVE_H5AD         = bool(cfg.get("Output_save_h5ad",                     True))

# Raster resolution for every figure. 300 dpi was a module constant in the shared functions package, so the
# one setting that decides whether a PNG is publication-usable could not be changed per run.
PNG_DPI           = int(cfg.get("Output_png_dpi",                        300))

# 10x objects can carry non-gene features in the same matrix as the genes -- CITE-seq antibody
# capture, cell hashing, CRISPR guides -- distinguished only by var["feature_types"]. Every
# stage here assumes rows of X are transcripts, so those features would be normalised, made
# highly variable, projected and scored as if they were genes. Measured cost on E-MTAB-10026
# (192 antibody channels): 21.5% of each cell's counts, 95 of 2000 HVGs, and the largest single
# cause of a wrong batch-correction verdict -- about 4x the effect of every scVI hyperparameter
# combined. Note that switching to a better HVG method makes this WORSE, not better: seurat_v3
# on counts selected 140 antibody channels where seurat-on-lognorm took 89, because protein
# counts are genuinely high-variance. So the filter has to be explicit.
# Default "Gene Expression" is a no-op when var has no feature_types column, and a no-op when
# that column has only the one level. Set null to keep everything (a warning is printed if
# non-gene features are then present).
FEATURE_TYPES     = cfg.get("Load_QC_feature_types",                    "Gene Expression")



# Run QC + normalization on GPU as well, instead of only from PCA onward. Verified
# numerically identical on GSE131907 (208,501 cells): post-QC cells and genes identical,
# QC metrics max abs diff 0, HVG 2000/2000 Jaccard 1.0, values within 1e-6 (float32 noise).
# Saves ~5s of the 21s QC+normalization stage. The matrix stays resident on the GPU from
# QC onward (9.8 GB post-scale at 208k cells x 2000 HVGs). Only the single-h5ad QC path is
# GPU-accelerated; the per-sample 10x path stays on CPU (many small matrices, transfer
# overhead dominates). Normalization is GPU for both paths.
GPU_PREPROCESS    = bool(cfg.get("Load_QC_gpu_preprocessing",           True))
_adata_on_gpu     = False   # set by the QC block so stage 3 does not transfer twice

sc.settings.verbosity = int(VERBOSE)

NORM_METHOD       = cfg.get("Normalization_Scale_normalization_method", "LogNormalize")
SCALE_FACTOR      = cfg.get("Normalization_Scale_scale_factor",         1e4)
HVG_METHOD        = cfg.get("Normalization_Scale_hvg_method",           "vst")
N_HVG             = cfg.get("Normalization_Scale_nVariableFeatures",    2000)
SCALE_MAX         = cfg.get("Normalization_Scale_scale_max",            10)

SEED              = cfg.get("DR_Cluster_seed",                          42)
DIMS              = cfg.get("DR_Cluster_dims",                           50)
N_NEIGHBORS       = cfg.get("DR_Cluster_k_param",                       20)
RESOLUTION        = cfg.get("DR_Cluster_resolution",                    1.0)
CLUSTERING_METHOD = cfg.get("DR_Cluster_clustering_algorithm",          "leiden")
REDUCTION_METHOD  = cfg.get("DR_Cluster_reduction_method",              "umap")
# UMAP/tSNE hyperparameters. These were entirely library defaults, and the two backends do
# not share them: scanpy's umap inits from 'spectral' while rapids-singlecell's inits from
# 'auto', and scanpy's tsne learning_rate is 1000 against rapids' 200. null keeps each
# backend's own default (the historical behaviour); set a value to pin both pipelines to the
# same embedding parameters, which is what a CPU-vs-GPU figure comparison needs.
UMAP_MIN_DIST     = cfg.get("DR_Cluster_umap_min_dist",                 None)
UMAP_SPREAD       = cfg.get("DR_Cluster_umap_spread",                   None)
UMAP_N_COMPONENTS = cfg.get("DR_Cluster_umap_n_components",             None)
UMAP_INIT_POS     = cfg.get("DR_Cluster_umap_init_pos",                 None)
TSNE_PERPLEXITY   = cfg.get("DR_Cluster_tsne_perplexity",               None)
TSNE_LEARN_RATE   = cfg.get("DR_Cluster_tsne_learning_rate",            None)
_UMAP_KW = {k: v for k, v in (("min_dist", UMAP_MIN_DIST), ("spread", UMAP_SPREAD),
                              ("n_components", UMAP_N_COMPONENTS),
                              ("init_pos", UMAP_INIT_POS)) if v is not None}
_TSNE_KW = {k: v for k, v in (("perplexity", TSNE_PERPLEXITY),
                              ("learning_rate", TSNE_LEARN_RATE)) if v is not None}
LEIDEN_FLAVOR     = cfg.get("DR_Cluster_leiden_flavor",                 "igraph")
# backend-aware Leiden iterations: igraph/scanpy supports -1 (=until convergence);
# cuGraph/rapids needs a fixed positive count (does NOT accept -1).
_niter_cfg = cfg.get("DR_Cluster_leiden_n_iterations", {"scanpy": -1, "rapids": 100})
if isinstance(_niter_cfg, dict):
    LEIDEN_N_ITER_SCANPY = int(_niter_cfg.get("scanpy", -1))
    LEIDEN_N_ITER_RAPIDS = int(_niter_cfg.get("rapids", 100))
else:
    _n = int(_niter_cfg)
    LEIDEN_N_ITER_SCANPY = _n
    LEIDEN_N_ITER_RAPIDS = _n if _n >= 1 else 100   # rapids cannot take -1
LEIDEN_N_ITERATIONS = LEIDEN_N_ITER_SCANPY  # threaded to scanpy (CPU) leiden calls
LEIDEN_DIRECTED   = cfg.get("DR_Cluster_leiden_directed",               False)
LEIDEN_BACKEND    = cfg.get("DR_Cluster_leiden_backend",                "gpu")    # [strings] "gpu" = cuGraph rsc.tl.leiden (default), n_iterations from DR_Cluster_leiden_n_iterations.rapids; "cpu" = igraph on the GPU-built graph. REQUIRES RAPIDS >= 25.10 -- rapids-singlecell >=0.14.0 passes a `vertices` kwarg that cugraph 25.06 lacked (TypeError: from_cudf_edgelist() got an unexpected keyword argument), which is why this was forced to "cpu" on 2026-08-06. Fixed by the 25.10 container upgrade and verified 2026-08-07 on GSE131907 (208,501 cells, n_pcs=50): GPU 1.92s vs CPU igraph 57.83s on the same graph (30x), ARI 0.8418 between backends, GPU seed ARI 0.950-0.970, both 10/10 lineages. Set "cpu" if running on RAPIDS < 25.10. Note the backends differ methodologically: GPU uses a fixed n_iterations, CPU uses -1 (run to convergence).
# 2026-08-06: rapids-singlecell>=0.14.0 (needed for GPU Wilcoxon, see marker-detection block
# below) calls a cugraph Graph.from_cudf_edgelist(vertices=...) signature this container's
# cugraph (25.6.0a80, from the rapidsai/notebooks:25.06a-cuda12.8 base image) does not have.
# Both rsc.tl.leiden AND rsc.tl.louvain share this broken _create_graph() call, so there is
# currently no working GPU clustering path once rapids-singlecell is upgraded for Wilcoxon.
# "cpu" is the default until cugraph/cudf/cuml/rmm are upgraded together to match.

RUN_INTEGRATION   = cfg.get("Run_Integration_run_integration",          False)
INTEGRATION_METHOD = cfg.get("Run_Integration_method",                  "harmony")
INTEGRATION_GROUP  = cfg.get("Run_Integration_group_by",                "sample")
INTEGRATION_DIMS   = cfg.get("Run_Integration_dims",                    "auto")
INTEGRATION_RESOLUTION = cfg.get("Run_Integration_resolution",          "auto")
# harmonypy's own default (2.0) is applied when this is left unset, so omitting the key
# and passing None are the same run. Higher values correct harder, at the cost of mixing
# populations that genuinely differ between batches.
HARMONY_THETA = cfg.get("Run_Integration_harmony_theta",                None)
# The rest of harmonypy's convergence controls. Only theta was reachable, so a run that had
# not converged in harmonypy's default 10 iterations had no way to be given more, and a
# too-coarse nclust on a small dataset could not be lowered. null = harmonypy's own default.
HARMONY_MAX_ITER = cfg.get("Run_Integration_harmony_max_iter",          None)
HARMONY_NCLUST   = cfg.get("Run_Integration_harmony_nclust",            None)
_HARMONY_KW = {k: cast(v) for k, v, cast in (("theta", HARMONY_THETA, float),
                                             ("max_iter_harmony", HARMONY_MAX_ITER, int),
                                             ("nclust", HARMONY_NCLUST, int)) if v is not None}

TISSUE            = cfg.get("Markers_Annotation_tissue_type",           "Kidney")
TOP_DEG_N         = cfg.get("Markers_Annotation_top_n",                 150)
LOGFC_THRESHOLD   = cfg.get("Markers_Annotation_logfc_threshold",       0.2)
MIN_PCT           = cfg.get("Markers_Annotation_min_pct",               0.01)
TEST_USE          = cfg.get("Markers_Annotation_test_use",              "wilcox")
ONLY_POS          = cfg.get("Markers_Annotation_only_pos",              True)
LABEL_COLUMN      = cfg.get("Markers_Annotation_label_column",          "cell_type")
SCORING_METHOD    = cfg.get("Markers_Annotation_scoring_method",        "sctype")
if SCORING_METHOD not in ("sctype", "marker_overlap"):
    raise ValueError(
        f"Markers_Annotation_scoring_method='{SCORING_METHOD}' is not supported. Valid "
        f"values are 'sctype' and 'marker_overlap'."
    )

# scType labels a cluster with the highest-scoring candidate type. When the top two scores are
# close the label is effectively arbitrary, and nothing in the normal output shows it: an exact
# tie on E-MTAB-10026 sent 9,796 Plasmablasts out as "Memory B cells" purely on sort order, and
# a 0.0624 margin on kidney GSE218563 flipped 1,028 Pericytes to Mesangial cells when the PC
# count changed. Clusters whose winner beats the runner-up by less than this are reported in
# sctype_margins.csv and warned about on the console. Set 0 to silence the warning (the CSV is
# always written). Evidence: !2_results/2026-08-07_kidney_PC11_vs_PC50/ and
# !2_results/2026-08-08_lung_PC8_vs_PC50/ section 3.
MARGIN_WARN       = float(cfg.get("Markers_Annotation_margin_warn",     0.10))
# scType relabels a cluster "Unknown" when its winning score is below ncells/4 (Ianevski
# et al. 2022). That divisor was hardcoded in sctype_scoring.assign_labels and no config
# key reached it, so the one rule that can override a cluster's highest-scoring type was
# the only annotation setting outside this file. 0.25 reproduces the published rule.
UNKNOWN_RULE      = bool(cfg.get("Markers_Annotation_unknown_rule",     True))
UNKNOWN_FRACTION  = float(cfg.get("Markers_Annotation_unknown_fraction", 0.25))

PT_SIZE           = cfg.get("DR_Plot_pt_size",                          8)
FIG_WIDTH         = cfg.get("DR_Plot_width",                            8)
FIG_HEIGHT        = cfg.get("DR_Plot_height",                           6)
ALPHA             = cfg.get("DR_Plot_alpha",                            1.0)
LABEL_SIZE        = cfg.get("DR_Plot_label_size",                       7)
PLOT_GROUP_BY     = cfg.get("DR_Plot_group_by",                         None) or LABEL_COLUMN
PLOT_LABEL        = cfg.get("DR_Plot_label",                            True)
PLOT_LABEL_COLOR  = cfg.get("DR_Plot_label_color",                      "black")
PLOT_LABEL_BOX    = cfg.get("DR_Plot_label_box",                        False)

RUN_LIANA          = cfg.get("Run_LIANA_run_liana",                     True)   # always on; key removed from config
LIANA_RESOURCE     = cfg.get("Run_LIANA_resource",                      "mouseconsensus")
LIANA_GPU_PERMS    = bool(cfg.get("Run_LIANA_gpu_permutations",         True))  # GPU permutation cube; see the note at the LIANA stage
LIANA_GROUPBY      = cfg.get("Run_LIANA_groupby",                       None) or LABEL_COLUMN
LIANA_EXPR_PROP    = cfg.get("Run_LIANA_expr_prop",                     0.1)
LIANA_MIN_CELLS    = cfg.get("Run_LIANA_min_cells",                     10)
LIANA_N_PERMS      = cfg.get("Run_LIANA_n_perms",                       1000)
LIANA_MAG_THR      = cfg.get("Run_LIANA_magnitude_threshold",           0.05)
# null, i.e. filter on magnitude_rank alone, matching the LIANA+ default and what
# config.yaml has always documented. The code default was 0.05, so a config that omitted
# the key silently applied a second filter -- on the single-group path that cuts the
# significant set by about 64% (652 -> 235 interactions on the 2026-08-11 backfill).
# Decided 2026-08-17: magnitude 0.05, specificity null.
LIANA_SPEC_THR     = cfg.get("Run_LIANA_specificity_threshold",         None)
LIANA_TOP_N        = cfg.get("Run_LIANA_top_n",                         20)
LIANA_SOURCE       = cfg.get("Run_LIANA_source_labels",                 None)
# "auto" reproduces the two rules that were hardcoded: the multi-group panels cut at the
# 75th percentile of the pooled edge counts (so the busiest quarter of arrows survive and
# both panels keep the same cell types), and the single-group plot draws every pair with at
# least one significant interaction. An integer overrides both.
LIANA_CIRCLE_MIN   = cfg.get("Run_LIANA_circle_min_edge",               "auto")
_CIRCLE_AUTO       = str(LIANA_CIRCLE_MIN).lower() == "auto"
LIANA_TARGET       = cfg.get("Run_LIANA_target_labels",                 None)
LIANA_MULTIGROUP   = cfg.get("Run_LIANA_multigroup",                    True)
LIANA_GROUP_KEY    = cfg.get("Run_LIANA_group_key",                     "group")
LIANA_GROUPS       = cfg.get("Run_LIANA_groups",                        None)   # which values of group_key to compare; null = every value present
if isinstance(LIANA_GROUPS, str): LIANA_GROUPS = [LIANA_GROUPS]
LIANA_MG_MIN_CELLS = cfg.get("Run_LIANA_multigroup_min_cells",          10)
LIANA_MG_TOP_N     = cfg.get("Run_LIANA_multigroup_top_n",              None)
LIANA_COMPARISON   = cfg.get("Run_LIANA_comparison_type",           "absolute")   # "absolute" = both directions; "directional" = stronger in group 2 only
if LIANA_COMPARISON not in ("absolute", "directional"):
    raise ValueError(
        f'Run_LIANA_comparison_type must be "absolute" or "directional", got '
        f'{LIANA_COMPARISON!r}.'
    )
if "Run_LIANA_max_group" in cfg:
    raise ValueError(
        "Run_LIANA_max_group was replaced by Run_LIANA_comparison_type on 2026-08-20. "
        "Direction now comes from one place, the order of Run_LIANA_groups: the second "
        "entry is the group a directional comparison keeps. Set "
        'Run_LIANA_comparison_type: "directional" and put that group second, or '
        '"absolute" for both directions. Raising rather than ignoring the old key, '
        "because silently dropping it would change which pairs reach docking."
    )
if LIANA_COMPARISON == "directional" and LIANA_MULTIGROUP and (
        not isinstance(LIANA_GROUPS, (list, tuple)) or len(LIANA_GROUPS) != 2):
    raise ValueError(
        'Run_LIANA_comparison_type: "directional" needs Run_LIANA_groups to name exactly '
        f"two groups, in order, and it is {LIANA_GROUPS!r}. Directional keeps the pairs "
        "stronger in the SECOND one, so without the list the direction would come from "
        f"whatever order obs['{LIANA_GROUP_KEY}'] happens to be in, which is a property of "
        "how the input file was sorted. That was tolerable when direction only set a figure "
        "title; it now decides which proteins reach docking.\n"
        '  Run_LIANA_groups: ["Normal", "Tumor"]     # keeps the pairs stronger in Tumor\n'
        '  Run_LIANA_groups: ["Tumor", "Normal"]     # keeps the pairs stronger in Normal'
    )
LIANA_REPRO        = cfg.get("Run_LIANA_reproducibility",               False)  # single-group only: re-run LIANA per sample and count in how many samples each L-R is significant
LIANA_REPRO_KEY    = cfg.get("Run_LIANA_reproducibility_key",           None) or "sample"
LIANA_REPRO_MIN    = cfg.get("Run_LIANA_reproducibility_min_cells",     50)     # skip samples with fewer cells than this
# A scVI config handed to this pipeline is a silent no-op: every SCVI_ key and
# DR_Cluster_representation_method live on the scvi branch's pipeline, and
# warn_unknown_config_keys deliberately stays quiet about them so the two pipelines can
# share one config file. Quiet is right for a warning and wrong for the representation
# itself -- the run would cluster on plain PCA, finish normally, and look like a scVI
# result. Cost of finding that out the slow way: two arms re-run on 2026-08-13.
_REPRESENTATION = (cfg.get("DR_Cluster_representation_method", None) or "pca").lower()
if _REPRESENTATION not in ("pca", "scvi"):
    raise ValueError(
        f"DR_Cluster_representation_method='{_REPRESENTATION}' is not implemented. "
        f'Valid values are "pca" and "scvi".'
    )
if _REPRESENTATION == "scvi" and bool(cfg.get("Run_Integration_run_integration", False)):
    raise ValueError(
        'DR_Cluster_representation_method: "scvi" with Run_Integration_run_integration: '
        "true is a contradiction. Harmony corrects X_pca after the fact; scVI conditions "
        "the batch out while learning the space, and there is no X_pca for Harmony to "
        "correct. Use SCVI_batch_key to let scVI do it, or switch back to PCA."
    )

# Read only when they can matter. Every SCVI_ key is documented in config.yaml, so a PCA
# run that carries them is not warned about -- which is why the representation itself has
# to be the thing that decides, rather than the presence of the keys.
if _REPRESENTATION == "scvi":
    SCVI_KW = dict(
        SCVI_N_LATENT=int(cfg.get("SCVI_n_latent", 10)),
        SCVI_N_LAYERS=int(cfg.get("SCVI_n_layers", 1)),
        SCVI_N_HIDDEN=int(cfg.get("SCVI_n_hidden", 128)),
        SCVI_DROPOUT=float(cfg.get("SCVI_dropout_rate", 0.1)),
        SCVI_LIKELIHOOD=cfg.get("SCVI_gene_likelihood", "nb"),
        SCVI_MAX_EPOCHS=cfg.get("SCVI_max_epochs", None),
        SCVI_EARLY_STOP=bool(cfg.get("SCVI_early_stopping", True)),
        SCVI_BATCH_SIZE=int(cfg.get("SCVI_batch_size", 128)),
        SCVI_BATCH_KEY=cfg.get("SCVI_batch_key", None),
        SCVI_CAT_COVS=cfg.get("SCVI_categorical_covariate_keys", None),
        SCVI_CONT_COVS=cfg.get("SCVI_continuous_covariate_keys", None),
        SCVI_PROTECTED_KEYS=cfg.get("SCVI_protected_biological_keys",
                                    ["group", "condition", "strain"]),
        SCVI_SEED=int(cfg.get("SCVI_seed", SEED)),
        SCVI_USE_GPU=bool(cfg.get("SCVI_use_gpu", True)),
        SCVI_SAVE_MODEL=bool(cfg.get("SCVI_save_model", True)),
        SCVI_COMPUTE_PCA_BASELINE=bool(cfg.get("SCVI_compute_pca_baseline", False)),
    )
else:
    SCVI_KW = {}


# One handoff of the YAML into the shared module. Doing it here, right after every
# constant is read, keeps the shared helpers' call signatures identical to what they were
# when they lived in this file.
_common.warn_unknown_config_keys(cfg)

_common.configure(
    PLOT_GROUP_BY=PLOT_GROUP_BY, PLOT_LABEL=PLOT_LABEL, PLOT_LABEL_COLOR=PLOT_LABEL_COLOR,
    PLOT_LABEL_BOX=PLOT_LABEL_BOX, LABEL_SIZE=LABEL_SIZE, PT_SIZE=PT_SIZE, ALPHA=ALPHA,
    FIG_WIDTH=FIG_WIDTH, FIG_HEIGHT=FIG_HEIGHT,
    LIANA_RESOURCE=LIANA_RESOURCE, LIANA_GROUPBY=LIANA_GROUPBY,
    LIANA_EXPR_PROP=LIANA_EXPR_PROP, LIANA_MIN_CELLS=LIANA_MIN_CELLS,
    LIANA_N_PERMS=LIANA_N_PERMS, LIANA_MAG_THR=LIANA_MAG_THR,
    LIANA_SPEC_THR=LIANA_SPEC_THR, LIANA_SOURCE=LIANA_SOURCE, LIANA_TARGET=LIANA_TARGET,
    LIANA_CIRCLE_MIN_EDGE=(1 if _CIRCLE_AUTO else int(LIANA_CIRCLE_MIN)), PNG_DPI=PNG_DPI,
    **SCVI_KW,
    SEED=SEED, VERBOSE=VERBOSE,
)

DB_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sctype_marker_db.xlsx")

# Optional env overrides so one file can run several fixed-config variants without editing config.yaml
_env = os.environ
if _env.get("SCDOCK_CLUSTERING"):     CLUSTERING_METHOD = _env["SCDOCK_CLUSTERING"]
if _env.get("SCDOCK_RESOLUTION"):     RESOLUTION = float(_env["SCDOCK_RESOLUTION"])
if _env.get("SCDOCK_LEIDEN_BACKEND"): LEIDEN_BACKEND = _env["SCDOCK_LEIDEN_BACKEND"]
if _env.get("SCDOCK_OUT_DIR"):        OUT_DIR = _env["SCDOCK_OUT_DIR"]
print(f"    [cfg] method={CLUSTERING_METHOD} resolution={RESOLUTION} leiden_backend={LEIDEN_BACKEND} out={OUT_DIR}")



# Species and LIANA resource have to agree, and getting it wrong fails quietly rather
# than loudly: the ligand-receptor resource is matched on gene symbols, so a mouse
# resource against human symbols simply hits almost nothing and LIANA returns a
# near-empty table that reads as "no significant communication" instead of as a
# configuration error. Both defaults in config.yaml are mouse (inherited from the
# GSE218563 kidney data this was developed on), so a human dataset that only flips
# Load_QC_species is exactly the case this catches. "mouseconsensus" is LIANA's only
# mouse resource; every other resource name it ships (consensus, cellphonedb,
# cellchatdb, ...) is human, so the check tests that one name rather than an allowlist
# that would reject a legitimate non-consensus human resource.
_MOUSE_RESOURCES = {"mouseconsensus"}
if SPECIES not in ("mouse", "human"):
    raise ValueError(
        f"Load_QC_species='{SPECIES}' is not supported. Valid values are 'mouse' and 'human'."
    )
if RUN_LIANA:
    _res_is_mouse = LIANA_RESOURCE in _MOUSE_RESOURCES
    if (SPECIES == "mouse") != _res_is_mouse:
        _want = "mouseconsensus" if SPECIES == "mouse" else "consensus"
        raise ValueError(
            f"Load_QC_species='{SPECIES}' but Run_LIANA_resource='{LIANA_RESOURCE}' "
            f"({'mouse' if _res_is_mouse else 'human'}). LIANA matches its resource on "
            f"gene symbols, so this pairing returns an almost empty result without "
            f"raising. Set Run_LIANA_resource: \"{_want}\" (or another {SPECIES} "
            f"resource), or Run_LIANA_run_liana: false to skip stage 6."
        )

sc.settings.figdir = f"{OUT_DIR}/"
# scanpy writes its own UMAP PNGs and defaults to 150 dpi; match the rest of the
# figures so no panel on a report is softer than the ones beside it
sc.settings.set_figure_params(dpi_save=PNG_DPI)
os.makedirs(OUT_DIR, exist_ok=True)
# A handful of settings are post-processed after they are read: "auto" resolved, a
# per-backend mapping reduced to one branch, None replaced by a fallback. cfg.get() only
# saw the raw value, so the dump would still misreport those. Say what ran.
for _k, _v in {
    "Markers_Annotation_scoring_method": SCORING_METHOD,
    # the backend that actually ran, not the other one. LEIDEN_N_ITERATIONS is the
    # scanpy value and cuGraph takes its own, so recording the former on a GPU run
    # put -1 in the file while the clustering used 100.
    "DR_Cluster_leiden_n_iterations": (LEIDEN_N_ITER_RAPIDS if LEIDEN_BACKEND == "gpu"
                                       else LEIDEN_N_ITER_SCANPY),
    "DR_Cluster_representation_method": _REPRESENTATION,
    "DR_Plot_group_by": PLOT_GROUP_BY,
    "Run_LIANA_groupby": LIANA_GROUPBY,
    "Run_LIANA_reproducibility_key": LIANA_REPRO_KEY,
}.items():
    cfg.record(_k, _v)

with open(f"{OUT_DIR}/config_resolved.yaml", "w") as f:
    # Every value this run used, not a copy of the file it was given. A key left at its
    # default never appears in a copy, and configs here are routinely derived from a
    # previous run's dump -- so defaults were being laundered out one generation at a time,
    # and an archived run could not be replayed once a default changed underneath it.
    yaml.safe_dump(cfg.resolved(), f, sort_keys=False, allow_unicode=True)
timings = {}

# ── Helper functions ───────────────────────────────────────────────────────────








def run_graph_clustering(
    adata,
    method,
    resolution,
    seed=42,
    key_added="leiden",
    leiden_flavor="igraph",
    leiden_n_iterations=LEIDEN_N_ITER_SCANPY,   # CPU/scanpy path: from config (default -1 = run to convergence)
    leiden_directed=False,
):
    """Run the graph clustering method used by this pipeline.

    louvain -> GPU cuGraph Louvain (rsc.tl.louvain) on the GPU-built neighbor graph.
    cuGraph Louvain does NOT have the Leiden convergence/fragmentation bug, so this is
    the real GPU clustering path. Used for the final full-data clustering (one call)."""
    if method == "louvain":
        import rapids_singlecell as rsc  # GPU Louvain via cuGraph (no Leiden convergence bug)
        _lkey = key_added if key_added != "leiden" else "louvain"
        try:
            rsc.tl.louvain(adata, resolution=resolution, random_state=seed, key_added=_lkey)
        except TypeError:                       # older rsc signatures may lack random_state
            rsc.tl.louvain(adata, resolution=resolution, key_added=_lkey)
        if key_added == "leiden":
            adata.obs["leiden"] = adata.obs[_lkey].astype(str)
    elif method == "leiden":
        if LEIDEN_BACKEND == "gpu":
            import rapids_singlecell as rsc  # GPU Leiden via cuGraph (needs fixed n_iterations >=5; -1 unsupported)
            try:
                rsc.tl.leiden(adata, resolution=resolution, random_state=seed, key_added=key_added, n_iterations=LEIDEN_N_ITER_RAPIDS)
            except TypeError:               # older rsc signatures may lack random_state
                rsc.tl.leiden(adata, resolution=resolution, key_added=key_added, n_iterations=LEIDEN_N_ITER_RAPIDS)
        else:
            # CPU leiden on the GPU-built graph (cuGraph Leiden bug workaround)
            try:
                import cupyx.scipy.sparse as _cusp
                for _k in ("connectivities", "distances"):
                    _m = adata.obsp.get(_k)
                    if _m is not None and _cusp.issparse(_m):
                        adata.obsp[_k] = _m.get()
            except Exception:
                pass
            sc.tl.leiden(adata, resolution=resolution, random_state=seed,
                         key_added=key_added, flavor="igraph",
                         n_iterations=leiden_n_iterations, directed=leiden_directed)
    else:
        raise ValueError(
            f"Unsupported clustering method: {method}. Valid values are 'leiden' and 'louvain'."
        )
    return adata.obs[key_added].astype(str).to_numpy()


# ── QC violin plot (genes / counts / mito per group) ────────────────────────────


# ── 1. Load & QC ──────────────────────────────────────────────────────────────
t0 = time.time()
print("[1/6] Loading all samples...")
try:                       # log key package versions -> reproducible cross-machine timing
    # igraph and leidenalg are logged through the same optional path as everything else.
    # leidenalg is not a dependency of this pipeline -- clustering runs through scanpy's
    # flavor="igraph", which calls igraph's own community_leiden -- so importing it
    # eagerly here made the entire version log disappear on an environment that was
    # correctly installed but simply did not have it.
    _vers = f"scanpy={sc.__version__} anndata={ad.__version__} numpy={np.__version__}"
    for _lbl, _mod, _attr in [("igraph", "igraph", "__version__"),
                              ("leidenalg", "leidenalg", "version"),
                              ("rapids_singlecell", "rapids_singlecell", "__version__"),
                              ("liana", "liana", "__version__")]:
        try:
            _m = __import__(_mod)
            _vers += f" {_lbl}={getattr(_m, _attr, getattr(_m, '__version__', '?'))}"
        except Exception:
            pass
    print(f"    [env] {_vers}")
except Exception as _e:
    print(f"    [env] version log failed: {_e}")
_qc_pre = None            # per-cell QC metrics captured before the mito/gene cutoff
_qc_pre_list = []         # multi-sample path accumulates per-sample pre-cutoff obs

# Build input_items: list of (path, sample_name) based on input type
if INPUT_TYPE == "h5ad":
    # ── single pre-built AnnData: any h5ad whose X holds raw counts. The per-sample
    #    column is taken from Load_QC_sample_key, else "sample"/"Sample" if present. ──
    print(f"    Reading single h5ad: {DATA_DIR}")
    adata = sc.read_h5ad(DATA_DIR)
    adata.var_names_make_unique()
    # Drop any representation the input already carries. The pipeline recomputes all
    # of these, but a stale key is not inert: plots and use_rep lookups resolve by
    # name, so an X_pca left over from an earlier run at a different PC count -- or
    # an X_umap from a different resolution -- can be silently read instead of the
    # one this run produced. Cheaper to delete than to reason about.
    _stale_obsm = [k for k in ("X_pca", "X_umap", "X_tsne", "X_pca_harmony", "X_scVI",
                               "X_diffmap") if k in adata.obsm]
    _stale_obsp = [k for k in ("distances", "connectivities") if k in adata.obsp]
    _stale_uns  = [k for k in ("neighbors", "pca", "umap", "tsne", "leiden", "louvain",
                               "rank_genes_groups", "liana_res") if k in adata.uns]
    for _k in _stale_obsm:
        del adata.obsm[_k]
    for _k in _stale_obsp:
        del adata.obsp[_k]
    for _k in _stale_uns:
        del adata.uns[_k]
    if _stale_obsm or _stale_obsp or _stale_uns:
        print(f"    [Load_QC] dropped stale precomputed keys -- "
              f"obsm{_stale_obsm} obsp{_stale_obsp} uns{_stale_uns}")
    if COUNTS_LAYER:
        if COUNTS_LAYER not in adata.layers:
            raise KeyError(f"Load_QC_counts_layer='{COUNTS_LAYER}' not in layers; "
                           f"available: {list(adata.layers.keys())}")
        adata.X = adata.layers[COUNTS_LAYER]
        # The processed X was the only other copy of the matrix; dropping every layer keeps
        # peak memory at one matrix instead of two.
        for _ln in list(adata.layers.keys()):
            del adata.layers[_ln]
        _d = adata.X.data if hasattr(adata.X, "data") else np.asarray(adata.X).ravel()
        _head = _d[:2_000_000]
        _int = bool(np.all(_head == np.round(_head)))
        print(f"    [Load_QC] X <- layers['{COUNTS_LAYER}'] "
              f"(min {float(_head.min()):.4g}, max {float(_head.max()):.4g}, "
              f"integer={_int})")
        if not _int:
            print("    WARNING: the promoted layer is not integer-valued. QC cutoffs, "
                  "normalize_total and the scType scores all assume raw counts.")
        del _d, _head
    adata = _filter_feature_types(adata, FEATURE_TYPES)
    if SAMPLE_KEY:
        if SAMPLE_KEY not in adata.obs.columns:
            raise KeyError(f"Load_QC_sample_key='{SAMPLE_KEY}' not in obs; available: {list(adata.obs.columns)[:40]}")
        adata.obs["sample"] = adata.obs[SAMPLE_KEY].astype(str)
        print(f"    [Load_QC] sample <- obs['{SAMPLE_KEY}'] ({adata.obs['sample'].nunique()} samples)")
    elif "sample" not in adata.obs.columns and "Sample" in adata.obs.columns:
        adata.obs["sample"] = adata.obs["Sample"].astype(str)
    total_cells_before = adata.n_obs
    raw_genes_before = adata.n_vars
    mt_prefix = "mt-" if SPECIES == "mouse" else "MT-"
    if GPU_PREPROCESS:
        import rapids_singlecell as _rsc
        _rsc.get.anndata_to_GPU(adata); _adata_on_gpu = True
        _rsc.pp.filter_cells(adata, min_genes=MIN_GENES)
        _rsc.pp.filter_genes(adata, min_cells=MIN_CELLS)
        adata.var["mt"] = adata.var_names.str.startswith(mt_prefix)
        # rsc's signature has no percent_top / inplace; it always writes in place
        _rsc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], log1p=False)
        print("    [Load_QC] GPU preprocessing enabled (filter + qc_metrics on GPU)")
    else:
        sc.pp.filter_cells(adata, min_genes=MIN_GENES)
        sc.pp.filter_genes(adata, min_cells=MIN_CELLS)
        adata.var["mt"] = adata.var_names.str.startswith(mt_prefix)
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    _keep = (adata.obs["n_genes_by_counts"] > MIN_GENES) & (adata.obs["pct_counts_mt"] < MAX_MITO_PCT)
    if MAX_GENES is not None:
        _keep &= (adata.obs["n_genes_by_counts"] < MAX_GENES)
    _qc_pre = adata.obs[[c for c in ["sample", "condition", "n_genes_by_counts",
                                     "total_counts", "pct_counts_mt"]
                         if c in adata.obs.columns]].copy()
    adata = adata[_keep].copy()
    adata.var_names_make_unique(); adata.obs_names_make_unique()
    print("    [Load_QC] h5ad QC: cells %d -> %d ; genes %d -> %d" % (total_cells_before, adata.n_obs, raw_genes_before, adata.n_vars))
    timings["1_qc"] = time.time() - t0
else:
    if INPUT_TYPE == "10x":
        input_items = [(DATA_DIR, os.path.basename(DATA_DIR.rstrip("/")))]
    elif INPUT_TYPE == "multi10x":
        _dirs = sorted(glob.glob(f"{DATA_DIR}/*/"))
        if not _dirs:
            raise FileNotFoundError(f"No sample subdirectories found in {DATA_DIR}")
        if SPECIFIC_SAMPLES:
            _dirs = [s for s in _dirs if os.path.basename(s.rstrip("/")) in SPECIFIC_SAMPLES]
        elif MAX_SAMPLES:
            _dirs = _dirs[:MAX_SAMPLES]
        input_items = [(_d, os.path.basename(_d.rstrip("/"))) for _d in _dirs]
    elif INPUT_TYPE == "h5":
        _files = sorted(glob.glob(f"{DATA_DIR}/*.h5"))
        if not _files:
            raise FileNotFoundError(f"No .h5 files found in {DATA_DIR}")
        if SPECIFIC_SAMPLES:
            _files = [f for f in _files if os.path.splitext(os.path.basename(f))[0] in SPECIFIC_SAMPLES]
        elif MAX_SAMPLES:
            _files = _files[:MAX_SAMPLES]
        input_items = [(_f, os.path.splitext(os.path.basename(_f))[0]) for _f in _files]
    elif INPUT_TYPE == "txt":
        _files = sorted(glob.glob(f"{DATA_DIR}/*.txt"))
        if not _files:
            raise FileNotFoundError(f"No .txt files found in {DATA_DIR}")
        if SPECIFIC_SAMPLES:
            _files = [f for f in _files if os.path.splitext(os.path.basename(f))[0] in SPECIFIC_SAMPLES]
        elif MAX_SAMPLES:
            _files = _files[:MAX_SAMPLES]
        input_items = [(_f, os.path.splitext(os.path.basename(_f))[0]) for _f in _files]
    else:
        raise ValueError(f"Unsupported Load_QC_input_type: '{INPUT_TYPE}'. Valid: '10x', 'multi10x', 'h5', 'txt'")

    if not input_items:
        raise FileNotFoundError(f"No samples found in {DATA_DIR} for input_type='{INPUT_TYPE}'")
    print(f"    Running {len(input_items)} sample(s): {[name for _, name in input_items]}")

    mt_prefix = "mt-" if SPECIES == "mouse" else "MT-"
    adatas = []
    total_cells_before = 0
    raw_genes_before = None
    # Verified 2026-08-10 on the real GSE218563 kidney dataset (16 samples, 31,115 cells
    # post-QC), bit-exact equivalent -- same barcodes, same genes, max abs diff 0 on every
    # QC metric (n_genes_by_counts, total_counts, pct_counts_mt), checked per sample before
    # any clustering. Isolated per-sample micro-benchmark (compute only, GPU pre-warmed)
    # showed 3.39x; that number was optimistic -- it excluded file I/O and the one-time
    # CUDA/RMM init cost, which in a real single-shot run land inside this same stage.
    # End-to-end on the full pipeline, stage 1 goes 13.29s -> 10.63s (1.25x, ~20%), scanpy's
    # read_10x_mtx cache pre-warmed identically for both arms so the comparison is fair.
    # Still a strict win with no correctness cost -- enable freely.
    # See !2_results/2026-08-10_scVI_seedfloor_and_architecture/.
    if GPU_PREPROCESS:
        import rapids_singlecell as _rsc10x
    for path, sample_name in input_items:
        print(f"    Reading {sample_name}...")
        if INPUT_TYPE in ("10x", "multi10x"):
            a = sc.read_10x_mtx(path, var_names="gene_symbols", cache=True)
        elif INPUT_TYPE == "h5":
            a = sc.read_10x_h5(path)
        elif INPUT_TYPE == "txt":
            a = sc.read_text(path).T
        a.var_names_make_unique()
        a.obs["sample"] = sample_name
        a = _filter_feature_types(a, FEATURE_TYPES, sample_name)

        cells_before = a.n_obs
        genes_before = a.n_vars
        if raw_genes_before is None:
            raw_genes_before = genes_before
        total_cells_before += cells_before

        # min.features + min.cells（per sample 逐樣本篩選）
        if GPU_PREPROCESS:
            _rsc10x.get.anndata_to_GPU(a)
            _rsc10x.pp.filter_cells(a, min_genes=MIN_GENES)
            _rsc10x.pp.filter_genes(a, min_cells=MIN_CELLS)
            a.var["mt"] = a.var_names.str.startswith(mt_prefix)
            _rsc10x.pp.calculate_qc_metrics(a, qc_vars=["mt"], log1p=False)
            _rsc10x.get.anndata_to_CPU(a)
        else:
            sc.pp.filter_cells(a, min_genes=MIN_GENES)
            sc.pp.filter_genes(a, min_cells=MIN_CELLS)
            a.var["mt"] = a.var_names.str.startswith(mt_prefix)
            sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
        # subset()：min.cells 移除基因後，部分細胞基因數會掉到門檻以下，
        # 故再篩一次 nFeature + mito（對齊 scDock subset(nFeature_RNA > min.features & percent.mt < ...)）
        _keep = (a.obs["n_genes_by_counts"] > MIN_GENES) & (a.obs["pct_counts_mt"] < MAX_MITO_PCT)
        if MAX_GENES is not None:
            _keep &= (a.obs["n_genes_by_counts"] < MAX_GENES)
        _qc_pre_list.append(a.obs[[c for c in ["sample", "n_genes_by_counts",
                                               "total_counts", "pct_counts_mt"]
                                   if c in a.obs.columns]].copy())
        a = a[_keep].copy()

        a.obs_names = [f"{sample_name}_{bc}" for bc in a.obs_names]
        print(f"    [Load_QC] QC summary for dataset [{sample_name}]")
        print(f"    [Load_QC] Cells: {cells_before} → {a.n_obs}")
        print(f"    [Load_QC] Genes: {genes_before} → {a.n_vars}")
        adatas.append(a)

    # join="outer"：保留各樣本 per-sample 篩選後的基因聯集，不縮到交集
    adata = ad.concat(adatas, label="sample", keys=[name for _, name in input_items], join="outer")
    adata.var_names_make_unique()
    adata.obs_names_make_unique()

    if _qc_pre_list:
        _qc_pre = pd.concat(_qc_pre_list, ignore_index=False)

    print(f"    ── QC 總結 ──────────────────────────────────────────")
    print(f"    [Load_QC] Cells before QC : {total_cells_before}")
    print(f"    [Load_QC] Cells after  QC : {adata.n_obs}")
    print(f"    [Load_QC] Genes before QC : {raw_genes_before}")
    print(f"    [Load_QC] Genes after  QC : {adata.n_vars}")
    print(f"    ─────────────────────────────────────────────────────")
    timings["1_qc"] = time.time() - t0

# The metadata join used to sit inside the multi-sample branch, after ad.concat, so the
# h5ad path never reached it: Load_QC_metadata_file was accepted, no error was raised, and
# the columns simply did not appear. Doing it here covers every input type. Verified
# 2026-08-12 against an h5ad input, which is the case that was silently doing nothing.
if METADATA_FILE:
    if "sample" not in adata.obs.columns:
        raise KeyError(
            "Load_QC_metadata_file is set but obs has no 'sample' column to join on. "
            "For an h5ad input, name the per-sample column with Load_QC_sample_key."
        )
    meta = pd.read_csv(METADATA_FILE, index_col=0)
    _dupes = [c for c in meta.columns if c in adata.obs.columns]
    if _dupes:
        # A silent suffix (_x/_y) would leave downstream keys like Run_LIANA_group_key
        # pointing at whichever copy pandas happened to keep.
        print(f"    [Load_QC] metadata columns already in obs, overwriting: {_dupes}")
        adata.obs = adata.obs.drop(columns=_dupes)
    adata.obs = adata.obs.join(meta, on="sample", how="left")
    _unmatched = sorted(set(adata.obs.loc[adata.obs[meta.columns[0]].isna(), "sample"])) \
        if len(meta.columns) else []
    if _unmatched:
        print(f"    [Load_QC] WARNING: no metadata row for sample(s) {_unmatched}")
    print(f"    Metadata loaded: {METADATA_FILE} → columns added: {list(meta.columns)}")

# ── QC violins per sample, no cutoff lines: preQC (mito 0–100) + postQC (mito 0..cutoff+10) ──
if _qc_pre is not None:
    plot_qc_violins(_qc_pre, OUT_DIR, group_by="sample", tag="preQC", mito_ymax=100)
plot_qc_violins(adata.obs, OUT_DIR, group_by="sample", tag="postQC",
                mito_ymax=MAX_MITO_PCT + 10)

# ── 2. Normalization & Variable Genes ─────────────────────────────────────────
t1 = time.time()
# rapids-singlecell mirrors scanpy's pp names, so one namespace switch covers the whole
# stage rather than branching at every call.
if GPU_PREPROCESS:
    import rapids_singlecell as _rsc
    if not _adata_on_gpu:          # per-sample 10x path reaches here still on the host
        _rsc.get.anndata_to_GPU(adata); _adata_on_gpu = True
    _pp = _rsc.pp
    print("[2/6] Normalizing on GPU...")
else:
    _pp = sc.pp
    print("[2/6] Normalizing...")

adata.layers["counts"] = adata.X.copy()
if NORM_METHOD == "RC":
    _pp.normalize_total(adata, target_sum=SCALE_FACTOR)
else:
    if NORM_METHOD not in ("LogNormalize",):
        print(f"    Warning: '{NORM_METHOD}' is not supported. Falling back to LogNormalize.")
    _pp.normalize_total(adata, target_sum=SCALE_FACTOR)
    _pp.log1p(adata)
# HVG selection: each method maps to a distinct scanpy flavor, all taking n_top_genes.
# seurat_v3 (vst) needs raw counts (layer="counts"); seurat / cell_ranger run on the
# log-normalized X. Using n_top_genes for all three guarantees exactly N_HVG genes
# (cutoff-based selection could return 0 and crash the downstream PCA).
if HVG_METHOD == "vst":
    _pp.highly_variable_genes(adata, n_top_genes=N_HVG, flavor="seurat_v3", layer="counts")
elif HVG_METHOD == "mean.var.plot":
    _pp.highly_variable_genes(adata, n_top_genes=N_HVG, flavor="seurat")
elif HVG_METHOD == "dispersion":
    _pp.highly_variable_genes(adata, n_top_genes=N_HVG, flavor="cell_ranger")
else:
    print(f"    Warning: HVG method '{HVG_METHOD}' not supported; falling back to vst (seurat_v3).")
    _pp.highly_variable_genes(adata, n_top_genes=N_HVG, flavor="seurat_v3", layer="counts")
adata.raw = adata
adata = adata[:, adata.var["highly_variable"]].copy()
_pp.scale(adata, max_value=SCALE_MAX)
timings["2_norm"] = time.time() - t1

# ── 3. PCA → Auto Elbow → Neighbors → Clustering → UMAP ──────────────────────
t2 = time.time()
print("[3/6] PCA + auto elbow + clustering + UMAP...")

import rapids_singlecell as rsc
gpu_times = {}
if _adata_on_gpu:
    gpu_times["move_to_GPU"] = 0.0
    print("    [GPU] adata already on GPU from preprocessing")
else:
    _t = time.time(); rsc.get.anndata_to_GPU(adata); gpu_times["move_to_GPU"] = round(time.time() - _t, 2)
    print(f"    [GPU] adata -> GPU in {gpu_times['move_to_GPU']:.2f}s")
# PCA width. n_comps was hardcoded to 50, which silently capped DR_Cluster_dims: any
# value above 50 was accepted, printed back as "Manual n_pcs = N", and then failed or
# quietly ran on 50 components. Verified 2026-08-11 on COVID with dims=100: the log said
# n_pcs=100 while Harmony returned (646275, 50). Compute at least as many components as
# the run will use, and keep 50 as the floor so "auto" still has a curve to find an elbow on.
_N_COMPS = 50 if str(DIMS).lower() == "auto" else max(50, int(DIMS))

if _REPRESENTATION == "scvi":
    # scVI owns the card for the duration of training, so the matrix goes back to host
    # memory first. PCA is still computed when SCVI_compute_pca_baseline is set, which is
    # how a scVI arm and a PCA arm can share one QC and HVG pass.
    if _adata_on_gpu:
        rsc.get.anndata_to_CPU(adata); _adata_on_gpu = False
    _common.assert_raw_counts(adata, layer="counts")
    _common.validate_scvi_nuisance_keys(adata, OUT_DIR)
    _t = time.time()
    _common.run_scvi(adata, OUT_DIR, seed=SCVI_KW["SCVI_SEED"])
    gpu_times["scvi"] = round(time.time() - _t, 2)
    print(f"    [scVI] representation ready in {gpu_times['scvi']:.2f}s")
    if SCVI_KW["SCVI_COMPUTE_PCA_BASELINE"]:
        rsc.get.anndata_to_GPU(adata); _adata_on_gpu = True
        _t = time.time(); rsc.pp.pca(adata, n_comps=_N_COMPS, random_state=SEED)
        gpu_times["pca"] = round(time.time() - _t, 2)
        print(f"    [GPU] PCA baseline (cuML) in {gpu_times['pca']:.2f}s")
    if not _adata_on_gpu:
        rsc.get.anndata_to_GPU(adata); _adata_on_gpu = True
else:
    _t = time.time(); rsc.pp.pca(adata, n_comps=_N_COMPS, random_state=SEED); gpu_times["pca"] = round(time.time() - _t, 2)
    print(f"    [GPU] PCA (cuML) in {gpu_times['pca']:.2f}s")

# A scVI latent space has no scree curve to read: it is a trained ten-dimensional space,
# not an ordered decomposition, so there is no "how many components" question to answer and
# no elbow plot to draw. n_pcs stays None and neighbors uses X_scVI whole.
if _REPRESENTATION == "scvi" and "pca" not in adata.uns:
    n_pcs = None
    _elbow_pc = None
    print(f"    n_pcs skipped: clustering on X_scVI "
          f"({adata.obsm['X_scVI'].shape[1]} latent dimensions, used whole)")
else:
    _vr = adata.uns['pca']['variance_ratio']
    var_ratio = np.asarray(_vr.get() if hasattr(_vr, 'get') else _vr)  # cupy -> numpy for elbow + plots
    # The elbow is computed either way, even when it is not used. It costs nothing on an
    # array of 50 floats, and a scree plot whose only marked line is a number the user typed
    # tells the user nothing. Both lines go on the plot so the gap is visible: on COVID the
    # elbow lands on PC6 (16.3% of variance) against the 50 actually used (26.6%).
    _elbow_pc = geometric_elbow(var_ratio)
    if DIMS and DIMS != "auto":
        n_pcs = int(DIMS)
        print(f"    Manual n_pcs = {n_pcs}  (scree elbow would have chosen {_elbow_pc})")
    else:
        n_pcs = _elbow_pc
        print(f"    Auto elbow: n_pcs = {n_pcs}")

    pcs = range(1, len(var_ratio) + 1)
    _cum = np.cumsum(var_ratio)
    _manual = bool(DIMS and DIMS != "auto")

    _elbow_fig(var_ratio, 'Variance ratio', 'Elbow Plot', f"{OUT_DIR}/ElbowPlot.pdf",
               pcs, _cum, n_pcs, _elbow_pc, _manual)
    _elbow_fig(_cum, 'Cumulative variance ratio', 'Elbow Plot (Cumulative)',
               f"{OUT_DIR}/ElbowPlot_cumvar.pdf", pcs, _cum, n_pcs, _elbow_pc, _manual)

if RUN_INTEGRATION:
    # 維度與解析度須在 harmony 之前決定：harmony 只吃前 n_pcs 個 PC（對齊 scDock）。
    if INTEGRATION_DIMS and INTEGRATION_DIMS != "auto":
        n_pcs = int(INTEGRATION_DIMS)
    # resolution 比照 dims 支援 auto。原本這行是無條件覆蓋、預設 0.5，所以只要打開
    # Harmony，使用者在 DR_Cluster_resolution 設的值就被靜默丟掉。批次校正只是換一個
    # 座標系（X_pca -> X_pca_harmony），分群粗細是另一回事；兩者綁在同一個開關上，
    # 會讓 A/B 比較同時動到兩個變數（例如 PCA@1.0 vs Harmony@0.5），群數的差異因此
    # 無法歸因給 Harmony。auto = 沿用 DR_Cluster_resolution；顯式數值仍然生效，但會
    # 把覆蓋這件事印出來。
    if INTEGRATION_RESOLUTION is None or str(INTEGRATION_RESOLUTION).lower() == "auto":
        cluster_resolution = RESOLUTION
    else:
        cluster_resolution = float(INTEGRATION_RESOLUTION)
        if cluster_resolution != RESOLUTION:
            print(f"    [Run_Integration] NOTE: resolution {RESOLUTION} -> {cluster_resolution} "
                  f"(Run_Integration_resolution overrides DR_Cluster_resolution)")
    print(f"    [Run_Integration] method={INTEGRATION_METHOD}, group_by='{INTEGRATION_GROUP}', "
          f"n_pcs={n_pcs}, resolution={cluster_resolution}")
    if INTEGRATION_METHOD == "harmony":
        # 直接呼叫 harmonypy，避開 scanpy 包裝函式對 harmonypy 2.x 的轉置不相容問題。
        # 只把 elbow 選出的前 n_pcs 個 PC 丟給 harmony（對齊 scDock，不用全部 50 個）。
        # harmonypy 2.x：Z_corr 已是 (cells, PCs)；舊版為 (PCs, cells)，下方防呆會自動處理。
        import harmonypy
        _ho = harmonypy.run_harmony(
            adata.obsm["X_pca"][:, :n_pcs], adata.obs, [INTEGRATION_GROUP],
            random_state=SEED, verbose=(int(VERBOSE) >= 3), **_HARMONY_KW
        )
        _Z = np.asarray(_ho.Z_corr)
        if _Z.shape[0] != adata.n_obs and _Z.shape[1] == adata.n_obs:
            _Z = _Z.T
        adata.obsm["X_pca_harmony"] = _Z
        use_rep = "X_pca_harmony"
        print(f"    [Run_Integration] Harmony done -> X_pca_harmony {adata.obsm['X_pca_harmony'].shape}")
    else:
        print(f"    [Run_Integration] Warning: '{INTEGRATION_METHOD}' not supported in Python. Skipping integration.")
        use_rep = "X_pca"
else:
    use_rep = "X_scVI" if _REPRESENTATION == "scvi" else "X_pca"
    cluster_resolution = RESOLUTION

_t = time.time()
rsc.pp.neighbors(adata, n_pcs=n_pcs, n_neighbors=N_NEIGHBORS, use_rep=use_rep, random_state=SEED)
gpu_times["neighbors"] = round(time.time() - _t, 2)
print(f"    [GPU] neighbors (cuML) in {gpu_times['neighbors']:.2f}s")

print(f"    [Cluster] resolution={cluster_resolution}")

_t = time.time()
run_graph_clustering(
    adata,
    method=CLUSTERING_METHOD,
    resolution=cluster_resolution,
    seed=SEED,
    key_added="leiden",
    leiden_flavor=LEIDEN_FLAVOR,
    leiden_n_iterations=LEIDEN_N_ITERATIONS,
    leiden_directed=LEIDEN_DIRECTED,
)
gpu_times["leiden_final"] = round(time.time() - _t, 2)
print(f"    [GPU] final clustering ({CLUSTERING_METHOD}, cuGraph) in {gpu_times['leiden_final']:.2f}s")

_t = time.time()
if REDUCTION_METHOD == "tsne":
    rsc.tl.tsne(adata, random_state=SEED, **_TSNE_KW)
else:
    rsc.tl.umap(adata, random_state=SEED, **_UMAP_KW)
gpu_times["umap"] = round(time.time() - _t, 2)
print(f"    [GPU] UMAP (cuML) in {gpu_times['umap']:.2f}s")

_t = time.time(); rsc.get.anndata_to_CPU(adata); gpu_times["move_to_CPU"] = round(time.time() - _t, 2)
print(f"    [GPU] adata -> CPU (for markers/scType/LIANA) in {gpu_times['move_to_CPU']:.2f}s")

print(f"    Clusters found: {adata.obs['leiden'].nunique()}")
timings["3_dr"] = time.time() - t2
import json as _json
with open(f"{OUT_DIR}/gpu_step_timing.json", "w") as _f:
    _json.dump(gpu_times, _f, indent=2)
print(f"    [GPU] per-step timing -> {OUT_DIR}/gpu_step_timing.json | {gpu_times}")

# ── 4. Marker Genes ───────────────────────────────────────────────────────────
t3 = time.time()
print("[4/6] Finding marker genes...")

# One cluster leaves the differential-expression test without a comparison group.
# Verified 2026-08-11 on scanpy 1.11.1: rank_genes_groups_df() then returns no
# 'group' column at all (so the per-cluster lookup in the annotation stage raises
# KeyError), and every logfoldchanges value comes back NaN -- which the
# log-fold-change filter below silently turns into an empty marker table, giving
# every cell type a scType score of 0.0 and every cluster the label "Unknown".
# Both failures are configuration errors, not data properties, so stop here with
# something actionable instead of writing a result file that looks legitimate.
_n_clusters = adata.obs["leiden"].nunique()
if _n_clusters < 2:
    raise ValueError(
        f"Clustering produced {_n_clusters} cluster for {adata.n_obs:,} cells, so "
        f"marker detection and scType annotation are both undefined. Raise "
        f"DR_Cluster_resolution (currently {cluster_resolution}) and re-run."
    )

_test_map = {"wilcox": "wilcoxon", "t": "t-test", "logreg": "logreg"}  # config -> scanpy method names
_test_method = _test_map.get(TEST_USE, TEST_USE)
# wilcoxon and t-test(-overestim_var) route through GPU; logreg does not. Verified
# 2026-08-10 on GSE131907 lung (95,461 cells): t-test vs scanpy's CPU path -- per-cluster
# top-150 Jaccard 1.0000, score correlation 1.0000, max abs diff 5.3e-05 (float32 noise),
# 15.9x. logreg was tested too (12,000-cell stratified subsample, top 3,000 HVGs) and
# REJECTED: cuml.LogisticRegression's default solver did not converge
# even at its own default max_iter=1000 ("L-BFGS: max iterations reached"), and the
# resulting top-50 gene overlap against sklearn's CPU fit was only 0.89 mean / 0.61 worst
# cluster -- a real algorithmic disagreement, not a speed-vs-precision tradeoff worth
# accepting silently. logreg has zero uses across this project's history (every run, every
# config, always wilcox), so there is no cost to leaving it on the CPU path until someone
# needs it enough to tune convergence properly.
_GPU_RANK_METHODS = {"wilcoxon", "t-test", "t-test_overestim_var"}
if _test_method in _GPU_RANK_METHODS:
    _raw = adata.raw.to_adata()
    _raw.obs["leiden"] = adata.obs["leiden"].values
    rsc.get.anndata_to_GPU(_raw)
    # pts=True for the same reason as the CPU path: without it Markers_Annotation_min_pct
    # has no column to test and never fires. Both paths must set it or the filter
    # would apply on one pipeline and not the other.
    rsc.tl.rank_genes_groups(_raw, groupby="leiden", method=_test_method, pts=True)
    rsc.get.anndata_to_CPU(_raw)
    markers = sc.get.rank_genes_groups_df(_raw, group=None)
    del _raw
else:
    sc.tl.rank_genes_groups(adata, groupby="leiden", method=_test_method, use_raw=True)
    markers = sc.get.rank_genes_groups_df(adata, group=None)
markers["names_upper"] = markers["names"].str.upper()
if ONLY_POS:
    markers = markers[markers["logfoldchanges"] > 0]
markers = markers[markers["logfoldchanges"] > LOGFC_THRESHOLD]
if "pct_nz_group" in markers.columns:
    markers = markers[markers["pct_nz_group"] >= MIN_PCT]
markers.to_csv(f"{OUT_DIR}/markers.csv", index=False)
print(f"    Markers saved -> {OUT_DIR}/markers.csv")
timings["4_markers"] = time.time() - t3

# ── 5. sc-type Annotation ─────────────────────────────────────────────────────
t4 = time.time()
print("[5/6] Annotating cells with sc-type scoring...")

db = pd.read_excel(DB_PATH)
db_tissue = db[db['tissueType'].str.lower() == TISSUE.lower()].copy()
if db_tissue.empty:
    available = sorted(db['tissueType'].unique())
    raise ValueError(f"Tissue '{TISSUE}' not found in DB.\nAvailable: {available}")

db_tissue['pos_genes'] = db_tissue['geneSymbolmore1'].apply(parse_genes)
db_tissue['neg_genes'] = db_tissue['geneSymbolmore2'].apply(parse_genes)
print(f"    {len(db_tissue)} cell types loaded")

clusters = sorted(adata.obs['leiden'].unique(), key=lambda x: int(x))
cluster_labels = {}
score_records  = []
cluster_margins = {}   # per-cluster winner/runner-up gap; see MARGIN_WARN

# Two scorers, and they are genuinely different methods rather than variants.
#
# "sctype" is the algorithm from Ianevski et al. 2022: each marker is weighted by how
# few cell types list it, expression is z-scaled per gene, every cell is scored, and the
# cluster score is the sum over its cells. Because that sum grows with cluster size, the
# paper's Unknown rule -- score below ncells/4 -- means something.
#
# "marker_overlap" is what this pipeline used until 2026-08-12: set overlap between the
# cluster's top-N DEGs and each marker list, over sqrt(n_markers). It ignores expression
# level and marker specificity, and its scale does not depend on cell count, so the
# ncells/4 rule could not be carried over and had been weakened to "score > 0" -- which
# fired on 7 of 483 stored clusters. It is kept so older results can be reproduced.
#
# Measured on LUAD GSE131907 (208,501 cells, 40 clusters) against the authors' own
# labels: sctype is ahead on the two levels the marker DB can resolve (Cell_type ARI
# 0.8705 vs 0.8663, refined 0.8549 vs 0.8500) and behind by a hair on Cell_subtype ARI
# (0.4205 vs 0.4292) where AMI is level. The gains are small. What actually changed is
# calibration: Unknown fell from 4,672 cells to 1,280, and of the three clusters the two
# scorers label differently, sctype recovers a 933-cell cluster the authors call 97.6%
# Epithelial that marker_overlap gave up on, recovers a second one, and answers Unknown
# on the cluster the authors themselves call Undetermined, where marker_overlap asserted
# Myeloid. Measured 2026-08-12 on kidney GSE218563 and LUAD; that run directory is
# kept locally but is no longer in the repo.
if SCORING_METHOD == "sctype":
    from functions import sctype_scoring as _scorer
    _pos = {r["cellName"]: r["pos_genes"] for _, r in db_tissue.iterrows()}
    _neg = {r["cellName"]: r["neg_genes"] for _, r in db_tissue.iterrows()}
    _raw = adata.raw.to_adata()
    _sdf = _scorer.score_clusters(
        _raw.X, [g.upper() for g in _raw.var_names],
        adata.obs["leiden"].astype(str).values, _pos, _neg,
        backend="cupy")
    del _raw
    _lab = _scorer.assign_labels(_sdf, unknown_rule=UNKNOWN_RULE,
                                 unknown_fraction=UNKNOWN_FRACTION)
    score_records = _sdf.rename(columns={"cell_type": "cellName"})[
        ["cluster", "cellName", "score"]].to_dict("records")
    for _, r in _lab.iterrows():
        cl = str(r["cluster"])
        cluster_labels[cl] = r["winner"]
        cluster_margins[cl] = {
            "cluster": cl, "winner": r["winner"],
            "winner_score": round(float(r["winner_score"]), 4),
            "runner_up": r["runner_up"],
            "runner_up_score": (round(float(r["runner_up_score"]), 4)
                                if pd.notna(r["runner_up_score"]) else None),
            "margin": round(float(r["margin"]), 4) if pd.notna(r["margin"]) else None,
        }
    _n_unknown = int(sum(v == "Unknown" for v in cluster_labels.values()))
    print(f"    [scType] {len(cluster_labels)} clusters scored, {_n_unknown} below the "
          f"ncells/4 threshold and labelled Unknown")
else:
    for cl in clusters:
        top_set = set(
            markers[markers['group'] == cl]
            .nlargest(TOP_DEG_N, 'scores')['names_upper']
            .tolist()
        )
        scores = {}
        for _, row in db_tissue.iterrows():
            s = sctype_score(top_set, row['pos_genes'], row['neg_genes'])
            scores[row['cellName']] = s
            score_records.append({'cluster': cl, 'cellName': row['cellName'], 'score': s})
        best = max(scores, key=scores.get)
        cluster_labels[cl] = best if scores[best] > 0 else 'Unknown'
        # Runner-up kept so the margin can be reported; ranking is over the same `scores`
        # dict the winner came from, so this cannot disagree with the label.
        _ranked = sorted(scores.items(), key=lambda kv: kv[1], reverse=True)
        cluster_margins[cl] = {
            "cluster": cl,
            "winner": cluster_labels[cl],
            "winner_score": round(float(_ranked[0][1]), 4),
            "runner_up": _ranked[1][0] if len(_ranked) > 1 else None,
            "runner_up_score": round(float(_ranked[1][1]), 4) if len(_ranked) > 1 else None,
            "margin": round(float(_ranked[0][1] - _ranked[1][1]), 4) if len(_ranked) > 1 else None,
        }

adata.obs[LABEL_COLUMN] = adata.obs['leiden'].map(cluster_labels)
print("    Cell types assigned:")
print(adata.obs[LABEL_COLUMN].value_counts().to_string())

score_df = pd.DataFrame(score_records)
score_df.to_csv(f"{OUT_DIR}/sctype_scores.csv", index=False)
print(f"    Saved -> {OUT_DIR}/sctype_scores.csv")

# ── scType winner margins ────────────────────────────────────────────────────
_sizes = adata.obs['leiden'].value_counts()
_margin_rows = []
for _cl in clusters:
    _r = dict(cluster_margins[_cl])
    _r["n_cells"] = int(_sizes.get(_cl, 0))
    # The absolute gap is not comparable across scorers, or across datasets within one
    # scorer. marker_overlap tops out near sqrt(n_markers) and does not depend on cell
    # count; sctype sums over cells, so a 30,000-cell cluster scores in the thousands
    # where a 300-cell one scores in the tens. A gap of 9 is decisive in the second case
    # and noise in the first. The fraction of the winner's own score is the quantity that
    # means the same thing everywhere, so that is what the warning is thresholded on.
    _ws = _r.get("winner_score")
    _mg = _r.get("margin")
    _r["margin_rel"] = (round(float(_mg) / float(_ws), 4)
                        if _mg is not None and _ws not in (None, 0) else None)
    _margin_rows.append(_r)
margin_df = pd.DataFrame(_margin_rows).sort_values("margin_rel", na_position="last")
margin_df.to_csv(f"{OUT_DIR}/sctype_margins.csv", index=False)
print(f"    Saved -> {OUT_DIR}/sctype_margins.csv")

# Carry the margin per cell so downstream steps can filter on confidence. LIANA groups by
# LABEL_COLUMN, so a sender/receiver group built on an arbitrary label deserves a discount.
adata.obs[f"{LABEL_COLUMN}_margin"] = adata.obs['leiden'].map(
    {k: v["margin"] for k, v in cluster_margins.items()}).astype(float)
adata.obs[f"{LABEL_COLUMN}_runner_up"] = adata.obs['leiden'].map(
    {k: v["runner_up"] for k, v in cluster_margins.items()}).astype(str)

if MARGIN_WARN > 0:
    _low = margin_df[margin_df["margin_rel"].notna()
                     & (margin_df["margin_rel"] < MARGIN_WARN)]
    if len(_low):
        _n = int(_low["n_cells"].sum())
        print(f"    WARNING: {len(_low)} of {len(margin_df)} clusters have a winner margin "
              f"below {MARGIN_WARN:.0%} of the winning score ({_n:,} cells, "
              f"{100 * _n / adata.n_obs:.1f}% of the data). For these the label is "
              f"effectively a coin flip between two candidates:")
        for _, _r in _low.iterrows():
            print(f"      cluster {str(_r['cluster']):>3}  {_r['winner']} / {_r['runner_up']}"
                  f"  (margin {_r['margin']:.4g} = {_r['margin_rel']:.1%} of "
                  f"{_r['winner_score']:.4g}, {int(_r['n_cells']):,} cells)")
        print("    These are reported, not corrected -- the runner-up is often a biologically "
              "adjacent type and there is no automatic right answer. See sctype_margins.csv.")

res_label = f"res={cluster_resolution}"
plot_umap(adata, f"{OUT_DIR}/{REDUCTION_METHOD}_celltype_sctype.png", res_label, reduction=REDUCTION_METHOD)
plot_fn = sc.pl.tsne if REDUCTION_METHOD == "tsne" else sc.pl.umap
# PNG not PDF: an N-cell scatter is N vector path objects in a PDF (3.6x slower to
# render, 9x the file size, and nobody views these at vector zoom). Measured 2026-08-10
# on 95,461 cells: 3.01s/PDF vs 0.85s/PNG for one plot. See the note at the top of the
# annotation stage.
plot_fn(adata, color=["leiden"], title=f"{CLUSTERING_METHOD} clusters ({res_label})", save="_clusters.png", show=False)
plot_fn(adata, color=["sample"],  save="_samples.png",  show=False)
timings["5_annotation"] = time.time() - t4

# ── 6. LIANA ──────────────────────────────────────────────────────────────────
t5 = time.time()
# Run_LIANA_groups rebinds adata to the compared subset, and the timing record is
# written after that, so the size of the analysis has to be taken while it still
# means the analysis. Stages 1-5 always see every cell; stage 6 may not.
_N_CELLS_ANALYSED = int(adata.n_obs)
_N_SAMPLES_ANALYSED = int(adata.obs["sample"].nunique())
_N_CLUSTERS_FOUND = (int(adata.obs["leiden"].nunique())
                     if "leiden" in adata.obs else None)
# set by stage 6 when Run_LIANA_groups selects a subset to compare; stays None
# when LIANA is off or every group takes part
adata_liana = None

if RUN_LIANA:
    # LIANA needs at least two sender/receiver groups: its log2FC step averages over "the
    # rest", and with one group the rest is empty and scipy raises ZeroDivisionError deep
    # inside _calc_log2fc, hundreds of lines from the cause. One group is reachable in
    # normal use -- scType relabels every cluster "Unknown" when no score clears
    # Markers_Annotation_unknown_fraction, and a tissue_type whose markers do not match the
    # data does exactly that. Say so here instead.
    _n_liana_groups = int(adata.obs[LIANA_GROUPBY].nunique())
    if _n_liana_groups < 2:
        _only = sorted(map(str, adata.obs[LIANA_GROUPBY].unique()))
        raise ValueError(
            f"Run_LIANA_groupby='{LIANA_GROUPBY}' has only {_n_liana_groups} level "
            f"({_only}), and cell-cell communication needs at least two. "
            f"If it is all 'Unknown', the annotation found nothing: check "
            f"Markers_Annotation_tissue_type matches the data, or lower "
            f"Markers_Annotation_unknown_fraction (currently {UNKNOWN_FRACTION}). "
            f"Set Run_LIANA_run_liana: false to stop after annotation instead."
        )
    import liana as li

    # LIANA's permutation test rebuilds per-cluster means with a Python loop over clusters and
    # boolean-mask row selection, once per permutation. Measured on GSE131907 (208,501 cells,
    # n_perms=1000): 108.2s of the 124.8s stage. The GPU replacement expresses it as one
    # batched matmul, taking that to 4.2s (25.6x) with all non-permutation columns
    # bit-identical and the significant-interaction set unchanged (Jaccard 1.0 at both
    # magnitude_rank < 0.05 and < 0.01); cellphone_pvals shifts by at most 0.002, which is two
    # permutations flipping a >= comparison at float32 precision. Falls back to LIANA's own
    # implementation when cupy is absent or when agg_fun is CellChat's trimean, which is a
    # quantile and cannot be a matmul. Set Run_LIANA_gpu_permutations: false to disable.
    if LIANA_GPU_PERMS:
        try:
            from functions import liana_gpu_perms
            liana_gpu_perms.apply(verbose=True)
        except Exception as _e:
            print(f"    [liana-gpu] not applied ({type(_e).__name__}: {_e}); using LIANA as-is")











    _do_mg = (LIANA_MULTIGROUP and LIANA_GROUP_KEY in adata.obs.columns
              and adata.obs[LIANA_GROUP_KEY].nunique() >= 2)

    if _do_mg:
        _present = [g for g in adata.obs[LIANA_GROUP_KEY].dropna().unique().tolist()]
        # Run_LIANA_groups picks WHICH values of group_key take part. Without it the run
        # takes every value in the column, so a four-level column like the COVID Status
        # (Covid / Healthy / Non_covid / LPS) can never reach the two-group comparison --
        # it falls to the concatenate-only branch and silently produces no diff table.
        # The explicit list also fixes the direction of that diff: g1/g2 otherwise come
        # from unique(), i.e. from row order in the input file, so which group ends up as
        # the baseline is a property of how the data happens to be sorted.
        if LIANA_GROUPS:
            _missing = [g for g in LIANA_GROUPS if g not in _present]
            if _missing:
                raise ValueError(
                    f"Run_LIANA_groups={LIANA_GROUPS} but obs['{LIANA_GROUP_KEY}'] has no "
                    f"{_missing}. Values present: {sorted(map(str, _present))}."
                )
            if len(LIANA_GROUPS) < 2:
                raise ValueError(
                    f"Run_LIANA_groups needs at least two groups to compare, got {LIANA_GROUPS}. "
                    f"Use Run_LIANA_multigroup: false for a single-group run."
                )
            groups = list(LIANA_GROUPS)
            # a separate name on purpose. Rebinding adata here used to leak the subset
            # into everything written after stage 6: the saved h5ad held only the
            # compared groups, obs_annotated.csv.gz lost every other cell, and the
            # timing record reported the subset as the size of the run.
            adata_liana = adata[adata.obs[LIANA_GROUP_KEY].isin(groups)].copy()
            print(f"[6/6] LIANA multi-group: {LIANA_GROUP_KEY} = {groups} "
                  f"(selected from {sorted(map(str, _present))}, "
                  f"{adata_liana.n_obs:,} of {adata.n_obs:,} cells kept)")
        else:
            groups = _present
            adata_liana = adata
            print(f"[6/6] LIANA multi-group: {LIANA_GROUP_KEY} = {groups}")
        # 每種細胞類型在每組都要 >= multigroup_min_cells 才保留。adata_liana 已先縮到選中的組，
        # 所以未參賽的組不會把細胞類型擋掉（例如只在 LPS 缺席的類型，不該影響
        # Covid vs Healthy 的比較）。
        ct_counts = (adata_liana.obs.groupby([LIANA_GROUPBY, LIANA_GROUP_KEY])
                     .size().unstack(fill_value=0))
        ct_counts = ct_counts.reindex(columns=groups, fill_value=0)
        valid_ct = ct_counts[ct_counts.min(axis=1) >= LIANA_MG_MIN_CELLS].index.tolist()
        adata_mg = adata_liana[adata_liana.obs[LIANA_GROUPBY].isin(valid_ct)].copy()
        print(f"    cell types with >= {LIANA_MG_MIN_CELLS} cells in all groups: {len(valid_ct)}")
        results = {}
        for g in groups:
            print(f"    [{g}] rank_aggregate...")
            a = adata_mg[adata_mg.obs[LIANA_GROUP_KEY] == g].copy()
            results[g] = _liana_one(a); results[g]["group"] = g
            print(f"    [{g}] {len(results[g])} interactions")
            results[g].to_csv(f"{OUT_DIR}/liana_res_{g}.csv", index=False)
        df_all = pd.concat(results.values(), ignore_index=True)

        KEY = ["source", "target", "ligand_complex", "receptor_complex"]
        if len(groups) == 2:
            g1, g2 = groups[0], groups[1]
            merged = _diff_table(results[g1], results[g2], g1, g2, LIANA_COMPARISON)
            merged.to_csv(f"{OUT_DIR}/multiGroup_significant_LR.csv", index=False)
            _nb = int((merged["comparison"] == "both").sum())
            print(f"    [Run_LIANA] {len(merged)} interactions "
                  f"({_nb} measured in both groups, {len(merged) - _nb} single-group) "
                  f"-> multiGroup_significant_LR.csv")
            _mgN = 20 if LIANA_MG_TOP_N in (None, 0) else int(LIANA_MG_TOP_N)
            _comparison_bubble(results[g1], results[g2], g1, g2, None, LIANA_COMPARISON,
                               f"{OUT_DIR}/Bubble_comparison_{g1}vs{g2}_all.pdf")
            _comparison_bubble(results[g1], results[g2], g1, g2, _mgN, LIANA_COMPARISON,
                               f"{OUT_DIR}/Bubble_comparison_{g1}vs{g2}_top{_mgN}.pdf")
            # Same selection the top-N bubble draws, so the proteins handed to docking are
            # exactly the ones the figure shows -- not a second ranking computed elsewhere.
            _sel_mg = select_top_comparison(results[g1], results[g2], g1, g2,
                                            _mgN, LIANA_COMPARISON)[2]
            if len(_sel_mg):
                write_docking_inputs(_sel_mg, OUT_DIR, "multiGroup", _mgN, "absd", False)
        else:
            df_all.to_csv(f"{OUT_DIR}/multiGroup_significant_LR.csv", index=False)
            print(f"    [Run_LIANA] {len(groups)} groups (no pairwise diff) -> multiGroup_significant_LR.csv")

        # one layout and one colour scale for every condition, so the panels are
        # comparable side by side rather than each self-normalised
        _counts = {g: _circle_counts(results[g]) for g in groups}
        _nodes = sorted(set().union(*[set(c.index.get_level_values(0)) |
                                      set(c.index.get_level_values(1))
                                      for c in _counts.values() if len(c)]))
        _vmax = max([int(c.max()) for c in _counts.values() if len(c)], default=1)
        # busiest quarter of edges, but the cutoff is computed ONCE on the pooled
        # conditions: taking a per-group quantile made each panel keep a different
        # set of cell types, which is exactly what stopped the panels being comparable
        _pooled = pd.concat([c for c in _counts.values() if len(c)])
        _min_edge = ((int(_pooled.quantile(0.75)) if len(_pooled) else 1)
                     if _CIRCLE_AUTO else int(LIANA_CIRCLE_MIN))
        for g in groups:
            _circle(results[g], g, f"{OUT_DIR}/Circle_plot_{g}.pdf",
                    node_order=_nodes, vmax=_vmax, min_edge=_min_edge)
        print(f"    [Run_LIANA] heatmaps + circle plots saved "
              f"(shared layout, colour 0-{_vmax}, edges with >={_min_edge} significant interactions)")
    else:
        print("[6/6] LIANA single-group...")
        df = _liana_one(adata)
        df.to_csv(f"{OUT_DIR}/liana_results.csv", index=False)
        print(f"    [Run_LIANA] {len(df)} interactions -> {OUT_DIR}/liana_results.csv")
        sig = _sig(df)
        if LIANA_REPRO:
            sig = _reproducibility(adata, sig, LIANA_REPRO_KEY, LIANA_REPRO_MIN)
        sig.to_csv(f"{OUT_DIR}/singleGroup_significant_LR.csv", index=False)
        print(f"    [Run_LIANA] {len(sig)} significant interactions -> singleGroup_significant_LR.csv")
        _heatmap_celltype(sig if len(sig) else df, f"{OUT_DIR}/Signaling_strength_heatmap.pdf")
        _circle(sig if len(sig) else df, "all", f"{OUT_DIR}/Circle_plot_all.pdf")
        print(f"    [Run_LIANA] heatmap + circle plot saved")
        _sgN = 20 if LIANA_TOP_N in (None, 0) else int(LIANA_TOP_N)
        _single_bubble(df, None, f"{OUT_DIR}/Bubble_singleGroup_all.pdf")
        _single_bubble(df, _sgN, f"{OUT_DIR}/Bubble_singleGroup_top{_sgN}.pdf")
        _sel_sg = select_top_single(df, _sgN)[2]
        if len(_sel_sg):
            write_docking_inputs(_sel_sg, OUT_DIR, "singleGroup", _sgN, "magnitude_rank", True)
    timings["6_liana"] = time.time() - t5
else:
    print("[6/6] LIANA skipped (Run_LIANA_run_liana=false)")

if SAVE_H5AD:
    adata.write(f"{OUT_DIR}/adata_annotated_sctype.h5ad")
    print(f"    Saved -> {OUT_DIR}/adata_annotated_sctype.h5ad")

# Always written, whether or not the h5ad was. It used to be the else-branch of the line
# above, which made the artifact set depend on a storage decision: two arms of the same
# comparison, differing only in Output_save_h5ad, produced different files and could not
# be diffed per cell without reopening a multi-GB matrix. The cost of writing it anyway is
# ~7 MB gzipped at 200k cells against the h5ad's several GB, and results/**/ excludes it
# from the repo regardless.
if True:
    # The per-cell cluster and cell_type calls exist nowhere else -- markers.csv and
    # sctype_scores.csv are per-cluster -- so keep obs even when the matrix is dropped.
    # Gzipped obs is tens of MB against the matrix's several GB.
    #
    # The embedding rides along in the same file. Without it a save_h5ad=false run
    # cannot be replotted at all: every UMAP the run produced is a fixed PNG, so
    # re-colouring one by batch, condition or any other obs column means paying for
    # the whole run again. Two float32 columns per cell is ~5 MB at 646k cells.
    _emb_key = f"X_{REDUCTION_METHOD}"
    _obs_out = adata.obs
    if _emb_key in adata.obsm:
        _xy = np.asarray(adata.obsm[_emb_key])[:, :2]
        _obs_out = _obs_out.assign(**{f"{REDUCTION_METHOD}_1": _xy[:, 0],
                                      f"{REDUCTION_METHOD}_2": _xy[:, 1]})
    else:
        print(f"    WARNING: obsm['{_emb_key}'] missing; obs written without coordinates")
    _obs_out.to_csv(f"{OUT_DIR}/obs_annotated.csv.gz", index=True, compression="gzip")
    print(f"    wrote obs + {REDUCTION_METHOD} coords: "
          f"{OUT_DIR}/obs_annotated.csv.gz")

total = sum(timings.values())
print("\n── Timing ───────────────────────────────────────")
print(f"  [1] QC:            {timings['1_qc']:.1f}s")
print(f"  [2] Normalization: {timings['2_norm']:.1f}s")
print(f"  [3] DR+Cluster:      {timings['3_dr']:.1f}s")
print(f"  [4] Markers:       {timings['4_markers']:.1f}s")
print(f"  [5] Annotation:    {timings['5_annotation']:.1f}s")
if "6_liana" in timings:
    print(f"  [6] LIANA:         {timings['6_liana']:.1f}s")
print(f"  TOTAL:             {total:.1f}s  ({_N_CELLS_ANALYSED:,} cells, {_N_SAMPLES_ANALYSED} samples)")
if n_pcs is None:
    print(f"  representation:    scvi (X_scVI, {adata.obsm['X_scVI'].shape[1]} dims, used whole)")
else:
    print(f"  n_pcs (auto):      {n_pcs}")
print("─────────────────────────────────────────────────")

# the per-step breakdown was previously print-only, so a finished run left no
# record of where its time went; persist it next to gpu_step_timing.json (which
# only covers the GPU sub-steps inside [3] DR+Cluster).
_timing_out = {k: round(v, 2) for k, v in timings.items()}
_timing_out.update({
    "total": round(total, 2),
    "backend": f"gpu(leiden={LEIDEN_BACKEND})",
    "n_cells": _N_CELLS_ANALYSED,
    "n_samples": _N_SAMPLES_ANALYSED,
    # differs from n_cells only when Run_LIANA_groups selected a subset to compare
    "n_cells_liana": None if adata_liana is None else int(adata_liana.n_obs),
    "representation": _REPRESENTATION,
    # null on a scVI run: the latent space is used whole, so there is no component count
    "n_pcs": None if n_pcs is None else int(n_pcs),
    "resolution_used": float(cluster_resolution),
    "n_clusters": _N_CLUSTERS_FOUND,
})
with open(f"{OUT_DIR}/pipeline_timing.json", "w") as _f:
    json.dump(_timing_out, _f, indent=2)
print(f"  timing -> {OUT_DIR}/pipeline_timing.json")
print(f"\n── 完成 ─────────────────────────────────────────")
print(f"  Tissue:  {TISSUE}")
print(f"  輸出目錄: {OUT_DIR}/")
if SAVE_H5AD:
    print(f"  adata_annotated_sctype.h5ad 保留了 X_umap 與 cell_type，可直接載入重新視覺化")
print(f"  obs_annotated.csv.gz 內含 cell_type 與 UMAP 座標，可直接用來重畫")
print("─────────────────────────────────────────────────")
