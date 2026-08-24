"""Config plumbing and the shared settings singleton.

Split out of the single scdock_common.py on 2026-08-18. The file names in this package
mirror the config-key prefixes and the stage layout of scDock's own
Essential_files/functions/, so a setting and the code it drives are found together.
"""

import os


class _Settings:
    """Values read from the YAML once at startup. See configure()."""
    # plotting
    PLOT_GROUP_BY = None
    PLOT_LABEL = True
    PLOT_LABEL_COLOR = "black"
    PLOT_LABEL_BOX = False
    LABEL_SIZE = 10
    PT_SIZE = None
    ALPHA = 1.0
    FIG_WIDTH = 8.0
    FIG_HEIGHT = 6.0
    PNG_DPI = 300
    # LIANA
    LIANA_RESOURCE = "mouseconsensus"
    LIANA_GROUPBY = "cell_type"
    LIANA_EXPR_PROP = 0.1
    LIANA_MIN_CELLS = 10
    LIANA_N_PERMS = 1000
    LIANA_MAG_THR = 0.05
    LIANA_SPEC_THR = None
    LIANA_SOURCE = None
    LIANA_TARGET = None
    LIANA_CIRCLE_MIN_EDGE = 1
    # scVI. Only read when DR_Cluster_representation_method is "scvi"; the PCA path
    # never touches them and never imports scvi-tools.
    SCVI_N_LATENT = 10
    SCVI_N_LAYERS = 1
    SCVI_N_HIDDEN = 128
    SCVI_DROPOUT = 0.1
    SCVI_LIKELIHOOD = "nb"
    SCVI_MAX_EPOCHS = None
    SCVI_EARLY_STOP = True
    SCVI_BATCH_SIZE = 128
    SCVI_BATCH_KEY = None
    SCVI_CAT_COVS = None
    SCVI_CONT_COVS = None
    SCVI_PROTECTED_KEYS = ("group", "condition", "strain")
    SCVI_SEED = 42
    SCVI_USE_GPU = True
    SCVI_SAVE_MODEL = True
    SCVI_COMPUTE_PCA_BASELINE = False
    # misc
    SEED = 42
    VERBOSE = 2


def _plain(value):
    """Coerce to something yaml.safe_dump can write; numpy scalars reach here from defaults."""
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_plain(v) for v in value]
    if hasattr(value, "item") and getattr(value, "shape", None) == ():
        return value.item()
    if isinstance(value, (str, int, float, bool)) or value is None:
        return value
    return str(value)


class TrackedConfig(dict):
    """A config dict that remembers which keys were actually read.

    A mistyped key is otherwise completely silent: cfg.get() returns the default, the run
    proceeds, and the setting the user wrote has no effect. That cost half an hour of
    debugging on 2026-08-12, when a test config said Norm_HVG_n_features instead of
    Normalization_Scale_nVariableFeatures and the HVG count silently stayed at its 2000
    default -- which changed the PCA input and, through it, what Harmony did.

    It also remembers what each read returned, so a run can archive the values it actually
    used rather than a copy of its input file. Those are not the same thing: a key left out
    of the config never appears in a copy of it, which is how the pipelines shipped a
    default config the CPU path could not run -- every config in use had been derived from
    a previous run's dump, and the dump had already dropped the key.
    """

    def __init__(self, d):
        super().__init__(d)
        self.read = set()
        self._resolved = {}

    def get(self, key, default=None):
        self.read.add(key)
        value = super().get(key, default)
        self._resolved.setdefault(key, value)
        return value

    def record(self, key, value):
        """Overwrite a recorded value with what the pipeline settled on.

        Several settings are post-processed after they are read -- `auto` resolved to a
        number, a per-backend mapping reduced to one branch, `None` replaced by a fallback.
        The dump should show what ran, so the pipeline says so explicitly for those.
        """
        self.read.add(key)
        self._resolved[key] = value

    def resolved(self):
        """Every value this run used: keys read, plus any config key nothing asked for."""
        out = {k: _plain(v) for k, v in self.items()}      # keeps unread keys visible
        out.update({k: _plain(v) for k, v in self._resolved.items()})
        return dict(sorted(out.items()))


# Keys a sibling pipeline reads but this one does not. Sharing one config across the CPU,
# GPU and scVI pipelines is the normal way to work, so these must never be reported as
# typos -- a warning that cries wolf is a warning people learn to skip. tests/run_tests.py
# checks this set against what the pipelines actually read, so it cannot quietly go stale.
OTHER_PIPELINE_KEYS = {
    "Load_QC_gpu_preprocessing",        # GPU / scVI
    "DR_Cluster_leiden_backend",        # GPU / scVI
    "Run_LIANA_gpu_permutations",       # GPU / scVI
}
OTHER_PIPELINE_PREFIXES = ("SCVI_",)    # the whole scVI hyperparameter block


def warn_unknown_config_keys(cfg, known_extra=()):
    """Report keys present in the YAML that no cfg.get() asked for.

    A warning rather than an error: failing the run over an unrecognised key would be
    worse than saying so, and some configs legitimately carry annotations.
    """
    import difflib
    ignored = set(known_extra) | OTHER_PIPELINE_KEYS
    unknown = sorted(k for k in set(cfg) - set(cfg.read) - ignored
                     if not k.startswith(OTHER_PIPELINE_PREFIXES))
    if not unknown:
        return unknown
    print(f"    [cfg] WARNING: {len(unknown)} key(s) in the config file are not read by "
          f"this pipeline and had no effect:")
    for k in unknown:
        near = difflib.get_close_matches(k, sorted(cfg.read), n=1, cutoff=0.6)
        print(f"             {k}" + (f"   (did you mean {near[0]}?)" if near else ""))
    return unknown


CFG = _Settings()


def configure(**kw):
    """Set the shared settings. Unknown names raise rather than being silently ignored,
    since a typo here would otherwise leave a default in place and change results."""
    for k, v in kw.items():
        if not hasattr(CFG, k):
            raise AttributeError(
                f"configure() got unknown setting '{k}'. "
                f"Known: {sorted(n for n in vars(_Settings) if n.isupper())}"
            )
        setattr(CFG, k, v)
