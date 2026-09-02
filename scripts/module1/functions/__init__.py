"""Backend-independent stages shared by the scDock2 pipelines.

One module per config-key prefix, mirroring scDock's own Essential_files/functions/:

    config.py       Output_*                the TrackedConfig reader and the CFG singleton
    plotting.py     Output_png_dpi          the PDF+PNG writer and the scanpy palette
    load_qc.py      Load_QC_*               feature-type filter, QC violin panels
    dr_cluster.py   DR_Cluster_*            the scree elbow and its plots
    dr_plot.py      DR_Plot_*               the UMAP/tSNE figure
    annotation.py   Markers_Annotation_*    marker parsing, the scType overlap score
    run_liana.py    Run_LIANA_*             one LIANA call and every stage-6 figure
    representation.py  DR_Cluster_representation_method / SCVI_*   the scVI latent space

representation.py is the one module a run may never touch: "pca" needs nothing from it,
and it imports scvi-tools and torch inside the training function rather than at module
level, so a PCA run neither pays for them nor requires them to be installed.

Normalization_Scale_* and Run_Integration_* have no module here: neither stage has any
backend-independent helper, so both live inline in the pipelines.

sctype_scoring.py and liana_gpu_perms.py keep their own names because they are what they
say -- the published scType algorithm and a GPU replacement for LIANA's permutation loop.

Everything is re-exported here, so a pipeline imports one name:

    import functions as _common
    from functions import savefig, geometric_elbow, plot_umap, ...

None of it touches a GPU. The pipelines used to carry private copies of these functions
and the copies drifted -- the CPU `_circle` spent months drawing a figure on which
nothing was actually significant. tests/run_tests.py fails if any pipeline redefines a
name this package owns.
"""

from .config import (                                     # noqa: F401
    CFG, TrackedConfig, configure, warn_unknown_config_keys,
    OTHER_PIPELINE_KEYS, OTHER_PIPELINE_PREFIXES,
)
from .plotting import PNG_DPI, savefig, _scanpy_palette   # noqa: F401
from .load_qc import _filter_feature_types, plot_qc_violins              # noqa: F401
from .dr_cluster import geometric_elbow, _elbow_fig                      # noqa: F401
from .dr_plot import add_centroid_labels, restore_axes, plot_umap        # noqa: F401
from .annotation import parse_genes, sctype_score                        # noqa: F401
from .run_liana import (                                  # noqa: F401
    _liana_one, _sig, _circle_counts, _heatmap_celltype, _circle,
    _diff_table, _comparison_bubble, _single_bubble, _reproducibility,
    select_top_comparison, select_top_single, protein_list, write_docking_inputs,
)
from .representation import (                             # noqa: F401
    _to_host, assert_raw_counts, batch_confound_report, validate_scvi_nuisance_keys,
    run_scvi, representation_diagnostics,
)
