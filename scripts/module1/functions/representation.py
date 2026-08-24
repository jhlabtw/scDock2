"""Cell representation: what the neighbour graph is built on.

`DR_Cluster_representation_method` selects between two answers. "pca" needs nothing from
this module -- the pipelines run `pp.pca` themselves and that is the whole of it. "scvi"
trains a variational autoencoder on the raw counts and hands back a latent space, which is
enough extra machinery to be worth keeping out of the pipelines.

scvi-tools and torch are imported inside `run_scvi`, not here, so a PCA run never pays for
them and they stay an optional dependency.

The checks around the model matter as much as the model. `assert_raw_counts` refuses a
layer that has already been normalised, since scVI's likelihood is defined on counts;
`validate_scvi_nuisance_keys` refuses a batch key that names a biological condition,
because correcting one away removes the effect the run exists to measure; and
`batch_confound_report` writes what a chosen key is confounded with rather than assuming
the user checked.
"""
from __future__ import annotations

import json
import os
import time

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import scanpy as sc

from .config import CFG
from .plotting import savefig

# ── scVI helpers ───────────────────────────────────────────────────────────────
def _to_host(adata):
    """Pull X, every layer and every obsm back to host memory.

    rapids-singlecell's anndata_to_CPU moves X but leaves layers on the card, and
    scvi-tools cannot read a cupy sparse matrix: `setup_anndata` reaches
    `_check_nonnegative_integers` and raises "data type not understood" from four frames
    deep, naming neither the layer nor the reason. scVI runs on PyTorch and needs the
    counts in host memory anyway, so everything is unwrapped here, once, by name.
    """
    def host(x):
        return x.get() if hasattr(x, "get") and not isinstance(x, (np.ndarray,)) else x
    adata.X = host(adata.X)
    for k in list(adata.layers):
        adata.layers[k] = host(adata.layers[k])
    for k in list(adata.obsm):
        adata.obsm[k] = host(adata.obsm[k])
    return adata


def assert_raw_counts(adata, layer="counts", n_check=20000, seed=42):
    """Fail loudly if `layer` does not hold raw integer counts.

    scVI's NB/ZINB likelihood is defined over counts. Feeding it a log-normalized
    matrix does not raise anything — it trains happily and returns a latent space
    built on a violated likelihood. The h5ad input path only assumes its X holds raw
    counts, so this check is the place that assumption gets tested."""
    import scipy.sparse as sp
    if layer not in adata.layers:
        raise KeyError(f"adata.layers['{layer}'] is missing; scVI needs raw counts.")
    X = adata.layers[layer]
    rng = np.random.default_rng(seed)
    if adata.n_obs > n_check:
        X = X[np.sort(rng.choice(adata.n_obs, size=n_check, replace=False))]
    # X may still be a cupy array when GPU preprocessing ran: scipy's issparse says False
    # for a cupyx sparse matrix, so np.asarray would wrap the object itself and every
    # ufunc below would fail on dtype=object. Pull it to host first, the same way the
    # pipelines unwrap adata.uns['pca']['variance_ratio'].
    if hasattr(X, "get") and not sp.issparse(X):
        X = X.get()
    data = X.data if (sp.issparse(X) or hasattr(X, "data")) else X
    if hasattr(data, "get"):
        data = data.get()
    vals = np.asarray(data).ravel()
    if vals.size == 0:
        raise ValueError(f"adata.layers['{layer}'] contains no finite values.")
    finite = np.isfinite(vals)
    if not finite.all():
        raise ValueError(
            f"adata.layers['{layer}'] contains {int((~finite).sum())} non-finite "
            "value(s); raw counts must be finite."
        )
    if vals.min() < 0:
        raise ValueError(
            f"adata.layers['{layer}'] holds negative values (min={vals.min():.4g}); "
            "this is not raw counts. scVI requires untransformed integer counts."
        )
    is_int = np.isclose(vals, np.round(vals))
    frac_int = float(np.mean(is_int))
    if not is_int.all():
        raise ValueError(
            f"adata.layers['{layer}'] is not integer-valued ({int((~is_int).sum())} "
            f"sampled entries are non-integer; max={vals.max():.4g}).\n"
            "The input looks normalized/log-transformed rather than raw counts. scVI's "
            "count likelihood would be invalid. Supply raw counts, or use "
            "DR_Cluster_representation_method='pca'."
        )
    print(f"    [scVI] counts check OK: layer='{layer}', {frac_int:.2%} integer in "
          f"{min(adata.n_obs, n_check)} sampled cells, max={vals.max():.0f}, min={vals.min():.0f}")


def batch_confound_report(adata, batch_key, out_dir, exclude=(), report_tag=None):
    """Quantify how much of `batch_key` is explained by the other obs annotations.

    Conditioning on a nuisance key that is nested within the biological contrast can
    also suppress that contrast in the latent space. Two
    numbers are reported per candidate column, nesting fraction (share of cells whose
    batch level maps to a single level of that column) and Cramer's V. A nesting
    fraction of 1.0 marks complete nesting. Writes one
    scvi_nuisance_confound_report_<key>.csv per nuisance key and warns; never aborts,
    because such a run may intentionally be a sensitivity analysis.

    Nothing is excluded by default. The loop already skips `batch_key` against itself, so
    a key such as "lane" is still compared against "sample" — the relationship that
    matters most when the nuisance key is coarser than the biological replicate."""
    from scipy.stats import chi2_contingency
    if batch_key not in adata.obs.columns:
        raise KeyError(f"SCVI_batch_key='{batch_key}' not in adata.obs; "
                       f"available: {list(adata.obs.columns)[:40]}")
    b = adata.obs[batch_key].astype(str)
    rows = []
    for col in adata.obs.columns:
        if col == batch_key or col in exclude:
            continue
        s = adata.obs[col]
        if not (s.dtype == object or str(s.dtype) == "category" or s.dtype == bool):
            continue
        s = s.astype(str)
        n_lv = s.nunique()
        if n_lv < 2 or n_lv > 50:
            continue
        tab = pd.crosstab(b, s)
        # nesting: how many cells sit in a batch level that only ever sees one level of `col`
        nested_cells = int(tab[(tab > 0).sum(axis=1) == 1].to_numpy().sum())
        nesting = nested_cells / int(tab.to_numpy().sum())
        try:
            chi2 = chi2_contingency(tab)[0]
            n = tab.to_numpy().sum()
            k = min(tab.shape) - 1
            cramers_v = float(np.sqrt(chi2 / (n * k))) if k > 0 else np.nan
        except Exception:
            cramers_v = np.nan
        rows.append({"candidate_column": col, "n_levels": n_lv,
                     "nesting_fraction": round(nesting, 4),
                     "cramers_v": round(cramers_v, 4) if cramers_v == cramers_v else np.nan})

    _cols = ["candidate_column", "n_levels", "nesting_fraction", "cramers_v"]
    report = pd.DataFrame(rows, columns=_cols)
    if not report.empty:
        report = report.sort_values("nesting_fraction", ascending=False)
    _tag = report_tag or str(batch_key)
    _safe_tag = "".join(c if c.isalnum() or c in "-_" else "_" for c in _tag)
    path = os.path.join(out_dir, f"scvi_nuisance_confound_report_{_safe_tag}.csv")
    report.to_csv(path, index=False)
    print(f"    [scVI] batch confound report -> {path}")

    flagged = report[report["nesting_fraction"] >= 0.99] if not report.empty else report
    if not flagged.empty:
        print("    " + "!" * 76)
        print(f"    ! scVI nuisance key '{batch_key}' is fully nested within: "
              f"{', '.join(flagged['candidate_column'])}")
        print("    ! Conditioning on this key can also suppress those columns' variation in")
        print("    ! the latent space. If any of them is your biological contrast, this run")
        print("    ! is a SENSITIVITY ANALYSIS, not a main result. The uncorrected setting is")
        print("    ! SCVI_batch_key: null.")
        print("    " + "!" * 76)
    else:
        print(f"    [scVI] no candidate column is fully nested within '{batch_key}'")
    return report


def validate_scvi_nuisance_keys(adata, out_dir):
    """Block direct correction of protected biology and validate every nuisance key.

    scVI treats batch and additional covariates as nuisance factors. A direct match to a
    protected biological column is therefore an error, not merely a warning. Categorical
    nuisance keys are additionally checked for nesting against the other obs annotations.
    """
    nuisance = []
    if CFG.SCVI_BATCH_KEY:
        nuisance.append(("batch_key", CFG.SCVI_BATCH_KEY))
    nuisance.extend(("categorical_covariate", k) for k in (CFG.SCVI_CAT_COVS or []))
    nuisance.extend(("continuous_covariate", k) for k in (CFG.SCVI_CONT_COVS or []))
    if not nuisance:
        return

    missing = sorted({k for _, k in nuisance if k not in adata.obs.columns})
    if missing:
        raise KeyError(f"scVI nuisance column(s) missing from adata.obs: {missing}")

    protected = {str(k) for k in (CFG.SCVI_PROTECTED_KEYS or [])}
    protected_folded = {k.casefold() for k in protected}
    direct = sorted({k for _, k in nuisance if str(k).casefold() in protected_folded})
    if direct:
        raise ValueError(
            "Refusing to use protected biological column(s) as scVI nuisance factors: "
            f"{direct}. Remove them from SCVI_batch_key/SCVI_*_covariate_keys, or change "
            "SCVI_protected_biological_keys only if correction is scientifically intended."
        )

    # A categorical nuisance variable can encode a protected contrast even when its name
    # differs (for example sample -> group). Generate one non-overwriting report per key.
    categorical_keys = []
    if CFG.SCVI_BATCH_KEY:
        categorical_keys.append(CFG.SCVI_BATCH_KEY)
    categorical_keys.extend(CFG.SCVI_CAT_COVS or [])
    for key in dict.fromkeys(categorical_keys):
        report = batch_confound_report(adata, key, out_dir, report_tag=key)
        flagged = report[
            report["candidate_column"].astype(str).str.casefold().isin(protected_folded)
            & (report["nesting_fraction"] >= 0.99)
        ] if not report.empty else report
        if not flagged.empty:
            print(f"    [scVI] WARNING: nuisance key {key!r} is nested within protected "
                  f"biology: {', '.join(flagged['candidate_column'])}")


def run_scvi(adata, out_dir, seed=42):
    """Train scVI on raw HVG counts and return the latent representation.

    Runs while adata is still a CPU AnnData: scvi-tools reads numpy/scipy arrays, and
    training here keeps the PyTorch allocator away from RAPIDS. VRAM is released
    before the AnnData is handed to rapids-singlecell."""
    _to_host(adata)
    import scvi, torch
    scvi.settings.seed = int(seed)

    print(f"    [scVI] scvi-tools={scvi.__version__} torch={torch.__version__} "
          f"cuda_available={torch.cuda.is_available()}")
    _want_gpu = CFG.SCVI_USE_GPU and torch.cuda.is_available()
    if CFG.SCVI_USE_GPU and not torch.cuda.is_available():
        print("    [scVI] WARNING: SCVI_use_gpu=true but no CUDA device visible; falling back to CPU (slow).")
    if _want_gpu:
        print(f"    [scVI] device: {torch.cuda.get_device_name(0)}")

    setup_kw = dict(layer="counts")
    if CFG.SCVI_BATCH_KEY:
        setup_kw["batch_key"] = CFG.SCVI_BATCH_KEY
    if CFG.SCVI_CAT_COVS:
        setup_kw["categorical_covariate_keys"] = list(CFG.SCVI_CAT_COVS)
    if CFG.SCVI_CONT_COVS:
        setup_kw["continuous_covariate_keys"] = list(CFG.SCVI_CONT_COVS)
    if CFG.SCVI_BATCH_KEY is None:
        print("    [scVI] batch_key=None -> no batch correction; scVI contributes the count "
              "likelihood, library-size handling and a non-linear latent space only.")
    scvi.model.SCVI.setup_anndata(adata, **setup_kw)

    model = scvi.model.SCVI(
        adata,
        n_latent=CFG.SCVI_N_LATENT,
        n_layers=CFG.SCVI_N_LAYERS,
        n_hidden=CFG.SCVI_N_HIDDEN,
        dropout_rate=CFG.SCVI_DROPOUT,
        gene_likelihood=CFG.SCVI_LIKELIHOOD,
    )

    train_kw = dict(early_stopping=CFG.SCVI_EARLY_STOP, batch_size=CFG.SCVI_BATCH_SIZE)
    if CFG.SCVI_MAX_EPOCHS is not None:
        train_kw["max_epochs"] = int(CFG.SCVI_MAX_EPOCHS)
    _t = time.time()
    try:                                    # scvi-tools >= 1.0 uses the Lightning accelerator API
        model.train(accelerator=("gpu" if _want_gpu else "cpu"), **train_kw)
    except TypeError as e:                  # older releases took use_gpu instead
        if "accelerator" not in str(e):
            raise
        print("    [scVI] old train API detected; retrying with use_gpu=...")
        model.train(use_gpu=_want_gpu, **train_kw)
    train_secs = time.time() - _t
    print(f"    [scVI] training finished in {train_secs/60:.1f} min")

    latent = np.asarray(model.get_latent_representation(), dtype=np.float32)
    adata.obsm["X_scVI"] = latent
    print(f"    [scVI] X_scVI {latent.shape}")

    # Training history: early stopping makes the epoch count data-dependent, so the
    # number actually run has to be recorded rather than assumed from the config.
    epochs_run = None
    try:
        hist = {k: v for k, v in model.history.items() if v is not None}
        if hist:
            merged = pd.concat(hist.values(), axis=1)
            merged.index.name = "epoch"
            merged.to_csv(os.path.join(out_dir, "scvi_training_history.csv"))
            epochs_run = int(len(merged))
            _elbo = [c for c in merged.columns if "elbo" in c.lower()]
            if _elbo:
                fig, ax = plt.subplots(figsize=(6, 4))
                for c in _elbo:
                    ax.plot(merged.index, merged[c], label=c, linewidth=1.5)
                ax.set_xlabel("Epoch"); ax.set_ylabel("ELBO")
                ax.set_title("scVI training"); ax.legend(fontsize=8); ax.grid(alpha=0.25)
                plt.tight_layout()
                savefig(fig, os.path.join(out_dir, "scvi_training_elbo.png"))
                plt.close(fig)
                print(f"    [scVI] ELBO curve -> {out_dir}/scvi_training_elbo.png")
    except Exception as e:
        print(f"    [scVI] could not save training history: {e}")

    summary = {
        "scvi_version": scvi.__version__, "torch_version": torch.__version__,
        "device": (torch.cuda.get_device_name(0) if _want_gpu else "cpu"),
        "seed": int(seed), "n_cells": int(adata.n_obs), "n_hvg": int(adata.n_vars),
        "batch_key": CFG.SCVI_BATCH_KEY, "n_latent": CFG.SCVI_N_LATENT, "n_layers": CFG.SCVI_N_LAYERS,
        "n_hidden": CFG.SCVI_N_HIDDEN, "dropout_rate": CFG.SCVI_DROPOUT,
        "gene_likelihood": CFG.SCVI_LIKELIHOOD, "batch_size": CFG.SCVI_BATCH_SIZE,
        "max_epochs_config": CFG.SCVI_MAX_EPOCHS, "early_stopping": CFG.SCVI_EARLY_STOP,
        "epochs_run": epochs_run,
        "categorical_covariate_keys": list(CFG.SCVI_CAT_COVS) if CFG.SCVI_CAT_COVS else None,
        "continuous_covariate_keys": list(CFG.SCVI_CONT_COVS) if CFG.SCVI_CONT_COVS else None,
        "train_seconds": round(train_secs, 1),
    }
    with open(os.path.join(out_dir, "scvi_training_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"    [scVI] training summary -> {out_dir}/scvi_training_summary.json")

    np.save(os.path.join(out_dir, "X_scVI.npy"), latent)
    pd.DataFrame(latent, index=adata.obs_names,
                 columns=[f"scVI_{i+1}" for i in range(latent.shape[1])]
                 ).to_csv(os.path.join(out_dir, "X_scVI.csv.gz"), compression="gzip")

    if CFG.SCVI_SAVE_MODEL:
        model_dir = os.path.join(out_dir, "scvi_model")
        model.save(model_dir, overwrite=True)
        print(f"    [scVI] model -> {model_dir}")

    # Hand the GPU back before rapids-singlecell takes it: PyTorch caches its allocations,
    # so without this the RAPIDS transfer competes with a model that is already finished.
    del model
    import gc; gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
        print(f"    [scVI] VRAM released (torch reserved: "
              f"{torch.cuda.memory_reserved(0)/1e9:.2f} GB)")
    return latent, train_secs


def representation_diagnostics(adata, out_dir, label_col, sample_key="sample",
                               group_key=None, representation="pca",
                               analysis_level=None, dominance_threshold=0.8,
                               min_cells_for_flag=30):
    """Report sample balance without treating condition-specific biology as batch.

    When samples are nested in condition, overall sample evenness has the wrong ceiling
    for a condition-specific population. We therefore calculate sample balance within
    each biological group and report cross-group composition separately. Run this once
    for Leiden clusters and once for annotated cell types; they answer different questions.
    """
    analysis_level = analysis_level or label_col
    if label_col not in adata.obs.columns:
        print(f"    [Diag] '{label_col}' not in obs; skip {analysis_level} diagnostics")
        return None
    if sample_key not in adata.obs.columns:
        print(f"    [Diag] '{sample_key}' not in obs; skip representation diagnostics")
        return None

    def _safe(value):
        return "".join(c if c.isalnum() or c in "-_" else "_" for c in str(value))

    def _balance(values, expected_n):
        if len(values) == 0:
            return {"n_samples": 0, "top_sample": None, "max_frac": np.nan,
                    "evenness": np.nan}
        frac = values.value_counts(normalize=True)
        p = frac.to_numpy()
        evenness = (abs(float(-(p * np.log(p)).sum() / np.log(expected_n)))
                    if expected_n > 1 else np.nan)
        return {"n_samples": int(values.nunique()), "top_sample": str(frac.index[0]),
                "max_frac": float(frac.iloc[0]), "evenness": evenness}

    rows = []
    smp = adata.obs[sample_key].astype(str)
    grp = adata.obs[group_key].astype(str) if (group_key and group_key in adata.obs.columns) else None
    groups = sorted(grp.dropna().unique()) if grp is not None else []
    dominated_labels = set()

    for label, idx in adata.obs.groupby(label_col, observed=True).groups.items():
        rec = {"analysis_level": analysis_level, "label": str(label),
               "n_cells": int(len(idx))}
        overall = _balance(smp.loc[idx], int(smp.nunique()))
        rec.update({"n_samples_present_all": overall["n_samples"],
                    "top_sample_all": overall["top_sample"],
                    "max_single_sample_frac_all": round(overall["max_frac"], 4),
                    "sample_evenness_all": round(overall["evenness"], 4)
                    if overall["evenness"] == overall["evenness"] else np.nan})

        if grp is None:
            if len(idx) >= min_cells_for_flag and overall["max_frac"] >= dominance_threshold:
                dominated_labels.add(str(label))
        else:
            gsub = grp.loc[idx]
            rec["n_groups_present"] = int(gsub.nunique())
            gfrac = gsub.value_counts(normalize=True)
            rec["max_single_group_frac"] = round(float(gfrac.iloc[0]), 4)
            for g in groups:
                col_g = _safe(g)
                in_group = idx[gsub.to_numpy() == g]
                expected_samples = int(smp.loc[grp == g].nunique())
                bal = _balance(smp.loc[in_group], expected_samples)
                rec[f"n_cells_{group_key}_{col_g}"] = int(len(in_group))
                rec[f"n_samples_{group_key}_{col_g}"] = bal["n_samples"]
                rec[f"top_sample_{group_key}_{col_g}"] = bal["top_sample"]
                rec[f"max_sample_frac_within_{group_key}_{col_g}"] = (
                    round(bal["max_frac"], 4) if bal["max_frac"] == bal["max_frac"] else np.nan)
                rec[f"sample_evenness_within_{group_key}_{col_g}"] = (
                    round(bal["evenness"], 4) if bal["evenness"] == bal["evenness"] else np.nan)
                if len(in_group) >= min_cells_for_flag and bal["max_frac"] >= dominance_threshold:
                    dominated_labels.add(str(label))
        rows.append(rec)

    diag = pd.DataFrame(rows)
    if diag.empty:
        print(f"    [Diag] no labels found for {analysis_level}; skip")
        return diag
    diag = diag.sort_values("max_single_sample_frac_all", ascending=False)
    suffix = f"{_safe(representation)}_{_safe(analysis_level)}"
    path = os.path.join(out_dir, f"representation_diagnostics_{suffix}.csv")
    diag.to_csv(path, index=False)
    print(f"    [Diag] {analysis_level} sample balance -> {path}")

    if dominated_labels:
        shown = sorted(dominated_labels)[:8]
        print(f"    [Diag] {len(dominated_labels)} {analysis_level}(s) are >="
              f"{dominance_threshold:.0%} one sample within a condition with at least "
              f"{min_cells_for_flag} cells: {', '.join(shown)}")
    if grp is not None:
        single = diag[diag["n_groups_present"] == 1]
        if not single.empty:
            print(f"    [Diag] {len(single)} {analysis_level}(s) contain only one {group_key} "
                  f"level (biological candidate, not automatically a failure): "
                  f"{', '.join(single['label'].head(8))}")

    try:
        comp = pd.crosstab(adata.obs[label_col], smp, normalize="index")
        fig, ax = plt.subplots(figsize=(max(7, 0.45 * len(comp)), 5))
        comp.plot(kind="bar", stacked=True, ax=ax, width=0.85,
                  colormap="tab20", legend=True)
        ax.set_ylabel(f"Fraction of cells per {sample_key}")
        ax.set_xlabel("")
        ax.set_title(f"{analysis_level} composition by {sample_key} ({representation})")
        ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=6,
                  ncol=1, frameon=False)
        ax.tick_params(axis="x", rotation=90, labelsize=8)
        plt.tight_layout()
        p2 = os.path.join(out_dir, f"composition_{suffix}_by_{_safe(sample_key)}.png")
        savefig(fig, p2); plt.close(fig)
        print(f"    [Diag] composition plot -> {p2}")
    except Exception as e:
        print(f"    [Diag] composition plot failed: {e}")
    return diag
