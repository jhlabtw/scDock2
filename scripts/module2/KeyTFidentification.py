#!/usr/bin/env python
"""Identify key transcription factors (TFs) -- module2's last step.

Three methods, picked with --method:

  regulon_activity (default)
      Uses the GRN RegVelo learned (RegVelo_analysis.py's trained model), not
      the prior. RegVelo trains on GRNinference.py's flashSCENIC prior as a
      soft constraint and learns a continuous, signed weight per TF-target pair
      from the splicing/unsplicing dynamics; regvelo.tl.inferred_grn pulls that
      refined network back out. Each TF's regulon (its targets + weights) is then
      scored per cell with decoupler's ULM, and TFs are ranked by how widely and
      how consistently their program is running.

  out_degree
      The original method: ranks the prior GRN's TFs by out_degree (number of
      targets), with total degree and average expression alongside. Says nothing
      about whether a TF's targets actually move together in any cell -- the
      prior only encodes "this TF's motif is enriched near this gene".

  perturbation
      In silico knock-out on RegVelo's trained model, after RegVelo's
      TFScanning_func: CellRank picks the terminal states from the unperturbed
      velocity (GPCCA macrostates, then predict_terminal_states), then for each
      TF its outgoing GRN weights are zeroed, velocity and CellRank fate
      probabilities are recomputed, and they are compared with the baseline
      (ROC AUC per terminal state; 0.5 = no effect, > 0.5 = the knock-out lowers
      the probability of reaching that state). TFs are ranked by their strongest
      effect, max(AUC - 0.5). Answers "which TF drives cells toward which fate",
      not "where is the TF active". Needs a GPU; takes one to three minutes
      per TF, plus a one-time baseline that is much faster with petsc4py and
      slepc4py installed (see the module2 tutorial).

regulon_activity always writes the global table (Group A). Two optional
analyses run on the same per-cell activity:

  Group A -- is the TF's program running in a broad share of all cells?
             Always computed. TF_list_global.txt is its key-TF list.
  Group B -- is the TF specific to one group of cells (e.g. a cell type)?
             Only with --groups ("specific to X" needs something to contrast
             X against).
  Compare -- does the TF's activity differ between two conditions (e.g. high
             vs. low risk)? Only with --compare_key/--compare_groups. Pass
             --sample_key whenever the condition is a per-patient label: cells
             are then averaged per sample and samples are tested (Welch t-test),
             since cells from one patient are not independent replicates.
             --split_by repeats the comparison inside each value of a column
             (e.g. per cell type), so composition differences between the two
             conditions don't masquerade as TF differences.

Activity is read off a TF's targets, not the TF's own mRNA, so the tables also
report each TF's own expression and its learned role (activator/repressor from
the sign of its weights). A repressor that is doing its job (negative weights,
targets low) gets a *positive* activity score.

regulon_activity needs a CUDA GPU: regvelo.tl.inferred_grn hard-codes cuda:0.

Example (default, regulon_activity, global only):
    python KeyTFidentification.py \\
        --input 03_regvelo_analysis/adata_regvelo_output.h5ad \\
        --model 03_regvelo_analysis/regvelo_model \\
        --output_dir 04_key_tf_identification

Example (+ cell-type-specific TFs, every cell type against the rest):
    python KeyTFidentification.py --input ... --model ... --output_dir ... \\
        --label cell_type --groups all

Example (+ two conditions, per-patient label, compared within each cell type):
    python KeyTFidentification.py --input ... --model ... --output_dir ... \\
        --compare_key risk --compare_groups high low \\
        --sample_key sample --split_by cell_type

Example (in silico knock-out, terminal states picked by CellRank):
    python KeyTFidentification.py --method perturbation \\
        --input 03_regvelo_analysis/adata_regvelo_output.h5ad \\
        --model 03_regvelo_analysis/regvelo_model \\
        --output_dir 04_key_tf_identification \\
        --label cell_type --n_states 10

Example (original out_degree method):
    python KeyTFidentification.py --method out_degree \\
        --GRN 01_grn_inference/regulon_mat_processed_all_regulons.parquet \\
        --adata module1_processed.h5ad \\
        --output_dir 04_key_tf_identification
"""

import argparse
import hashlib
import os
import pickle
import re
import subprocess
import sys
import time

# Before anything imports petsc4py (CellRank does, for perturbation): PETSc's own
# signal handler otherwise turns a harmless SIGPIPE into a crash report.
os.environ.setdefault("PETSC_OPTIONS", "-no_signal_handler")

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats


def parse_args():
    parser = argparse.ArgumentParser(description="Identify key transcription factors (TFs).")
    parser.add_argument(
        "--method", choices=["regulon_activity", "perturbation", "out_degree"], default="regulon_activity",
        help="regulon_activity (default): per-cell activity of RegVelo's refined GRN "
        "regulons. perturbation: in silico knock-out of each TF on RegVelo's model, "
        "scored by the shift in CellRank fate probabilities. out_degree: rank the "
        "prior GRN's TFs by number of targets.",
    )
    parser.add_argument("--output_dir", required=True, help="Directory to write output files to.")

    ra = parser.add_argument_group("regulon_activity and perturbation")
    ra.add_argument("--input", help="RegVelo_analysis.py's output .h5ad (adata_regvelo_output.h5ad).")
    ra.add_argument("--model", help="RegVelo_analysis.py's saved model directory (regvelo_model).")
    ra.add_argument(
        "--label", default="leiden",
        help="adata.obs column. regulon_activity: the column --groups (Group B) subsets "
        "on; it must name an existing column even without --groups (regvelo 0.4.2's "
        "inferred_grn indexes adata.obs[label] even for the global GRN, though it has "
        "no effect on the result then). perturbation: names CellRank's macrostates and "
        "terminal states after their most common value, e.g. 'cell_type'. "
        "Default: 'leiden' (module1's clustering).",
    )
    ra.add_argument(
        "--groups", nargs="+", default=None,
        help="Two or more values of --label, or 'all' for every value. Enables Group B "
        "(each group against the rest, Wilcoxon on the activity matrix).",
    )
    ra.add_argument(
        "--compare_key", default=None,
        help="adata.obs column holding two conditions to compare (e.g. 'risk'). Enables Compare.",
    )
    ra.add_argument(
        "--compare_groups", nargs=2, metavar=("CASE", "REFERENCE"), default=None,
        help="The two values of --compare_key, case first (e.g. high low). Differences are CASE minus REFERENCE.",
    )
    ra.add_argument(
        "--sample_key", default=None,
        help="adata.obs column identifying each cell's sample/patient. Needed when "
        "--compare_key is a per-patient label: samples, not cells, are then tested "
        "(Welch t-test, >= 2 samples per condition). Omit only for a per-cell label.",
    )
    ra.add_argument(
        "--split_by", default=None,
        help="Optional adata.obs column (e.g. 'cell_type'): run Compare separately inside each of its values.",
    )
    ra.add_argument(
        "--sig_alpha", type=float, default=0.05,
        help="Adjusted p-value cutoff for calling a TF significant in a cell (and in Group "
        "B/Compare); for perturbation, the FDR cutoff of TF_list_perturbation.txt. Default: 0.05.",
    )
    ra.add_argument(
        "--min_frac_active", type=float, default=0.1,
        help="Minimum fraction of cells where the TF is significantly positive: over all "
        "cells for TF_list_global.txt, within the group for Group B. Default: 0.1.",
    )
    ra.add_argument(
        "--min_frac_expressed", type=float, default=0.1,
        help="Minimum fraction of cells with the TF's own mRNA detected (>0): over all "
        "cells for TF_list_global.txt, within the group for Group B, within either "
        "condition for Compare. Kept low on purpose: TF mRNA drops out heavily. Default: 0.1.",
    )
    ra.add_argument(
        "--min_cells_per_sample", type=int, default=10,
        help="With --sample_key: a sample needs at least this many cells (within a "
        "--split_by value) to enter the pseudobulk test. Default: 10.",
    )
    ra.add_argument(
        "--tmin", type=int, default=5,
        help="Minimum number of targets per TF for decoupler's ULM. Default: 5.",
    )

    pt = parser.add_argument_group("perturbation")
    pt.add_argument(
        "--n_states", type=int, default=10,
        help="Number of macrostates CellRank's GPCCA computes; predict_terminal_states then "
        "keeps the stable ones as terminal states. Too many splits off tiny clusters that "
        "CellRank then calls terminal. Default: 10.",
    )
    pt.add_argument(
        "--cutoff", type=float, default=1e-3,
        help="A TF's outgoing GRN weights with |w| above this are zeroed in its knock-out. Default: 1e-3.",
    )
    pt.add_argument(
        "--min_effect", type=float, default=0.03,
        help="A TF enters TF_list_perturbation.txt when max(AUC - 0.5) is at least this "
        "(and its FDR < --sig_alpha). With ~10,000 cells almost every TF is significant, "
        "so the effect size is the real filter. Default: 0.03.",
    )
    pt.add_argument(
        "--batch_size", type=int, default=5,
        help="TFs knocked out per subprocess. Each batch runs in a fresh process so its "
        "memory is freed when it exits, and a stopped run resumes from the last finished "
        "batch. Lower it if a batch is killed for running out of memory. Default: 5.",
    )
    pt.add_argument(
        "--seed", type=int, default=0,
        help="Seed for RegVelo's posterior sampling. The baseline and every knock-out use "
        "the same seed, so they differ only by the GRN. Default: 0.",
    )
    # Internal: re-invokes this script as a single-batch worker.
    pt.add_argument("--_worker_batch", default=None, help=argparse.SUPPRESS)
    pt.add_argument("--_ko_list", default=None, help=argparse.SUPPRESS)

    od = parser.add_argument_group("out_degree")
    od.add_argument("--GRN", help="Prior GRN parquet (GRNinference.py's regulon_mat_processed_all_regulons.parquet).")
    od.add_argument("--adata", help="Raw-count .h5ad (module1's -o output), for average expression.")
    od.add_argument("--top_n", type=int, default=None,
                    help="Only keep the top N TFs by out_degree (default: keep all).")

    args = parser.parse_args()
    if args.method in ("regulon_activity", "perturbation"):
        missing = [f"--{k}" for k in ("input", "model") if getattr(args, k) is None]
    else:
        missing = [f"--{k}" for k in ("GRN", "adata") if getattr(args, k) is None]
    if missing:
        parser.error(f"--method {args.method} requires {' and '.join(missing)}")
    return args


# ── out_degree ────────────────────────────────────────────────────────────────

def compute_average_expression(adata, genes):
    """Mean CPM + log1p expression of each gene across all cells, aligned to `genes`."""
    adata = adata.copy()  # keep the caller's raw adata untouched
    sc.pp.normalize_total(adata, target_sum=1e6)  # CPM
    sc.pp.log1p(adata)

    X = adata.X
    means = np.asarray(X.mean(axis=0)).ravel()  # works for dense and sparse X
    expr = pd.Series(means, index=adata.var_names)
    return expr.reindex(genes)


def run_out_degree(args):
    import networkx as nx

    adata = sc.read_h5ad(args.adata)
    GRN = pd.read_parquet(args.GRN)

    # GRN is a square TF x gene adjacency matrix (see GRNinference.py): only rows
    # corresponding to real TFs have any outgoing edge, so a non-zero row sum
    # (= out_degree) is exactly how a gene qualifies as TF.
    out_degree = GRN.sum(axis=1)
    tf_genes = out_degree[out_degree > 0].index

    # A DiGraph keeps "degrees" (in+out) and "out_degree" distinct; GRN is not
    # symmetric (TF -> target), so an undirected Graph would mangle the edges.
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


# ── regulon_activity ──────────────────────────────────────────────────────────

def refined_grn_network(vae, adata, label, tf_genes):
    """RegVelo's trained TF->target weights as decoupler's long-format network
    (source/target/weight).

    inferred_grn returns a square (n_genes x n_genes) Jacobian-derived matrix with
    an undocumented orientation. Every non-TF gene's column is entirely zero (only
    genes flagged TF=True can be regulators in the model) while TF columns are
    dense, so rows = target, columns = regulator. Exact zeros are the TF's own
    self-edge, which the model forbids.
    """
    import regvelo as rgv

    grn = rgv.tl.inferred_grn(vae, adata, label=label, group="all", data_frame=True)
    grn = grn[tf_genes]
    net = grn.reset_index().rename(columns={"index": "target"})
    net = net.melt(id_vars="target", var_name="source", value_name="weight")
    net = net[net["weight"] != 0].reset_index(drop=True)
    return net[["source", "target", "weight"]]


def normalized_expression(adata):
    """CP10K + log1p from raw counts, for ULM to score against.

    ULM assumes roughly-normal input. adata.X here is RegVelo's own per-gene
    z-scored layer, which distorts each cell's within-cell gene comparison (the
    thing ULM regresses on), and raw counts are Poisson.
    """
    expr = adata.copy()
    expr.X = expr.layers["counts"].copy()
    expr.uns.pop("log1p", None)  # stale from prior processing -- X is raw counts again
    sc.pp.normalize_total(expr, target_sum=1e4)
    sc.pp.log1p(expr)
    return expr


def tf_role_table(net):
    """Each TF's role as RegVelo learned it, from the sign of its weights.

    tf_weight_direction = sum(w) / sum(|w|), in [-1, 1]; dominated by the strong
    edges, so it needs no |w| cutoff. The 1/3 cut for tf_role is a reading aid.
    """
    g = net.groupby("source")["weight"]
    role = pd.DataFrame({
        "tf_weight_direction": g.sum() / g.apply(lambda w: w.abs().sum()),
        "tf_frac_negative_weights": g.apply(lambda w: (w < 0).mean()),
    })
    role["tf_role"] = np.select(
        [role["tf_weight_direction"] >= 1 / 3, role["tf_weight_direction"] <= -1 / 3],
        ["activator", "repressor"], default="mixed",
    )
    return role


def tf_expression(expr, tf_genes):
    """The TFs' own log-normalized mRNA (cells x TFs)."""
    x = expr[:, tf_genes].X
    x = x.toarray() if hasattr(x, "toarray") else np.asarray(x)
    return pd.DataFrame(x, index=expr.obs_names, columns=tf_genes)


def group_a_table(scores, padj, alpha, role, tf_expr):
    """Each TF's activity over all cells, no subgroups.

    frac_significant counts both directions; frac_sig_positive is the share of
    cells where the TF's program is significantly running as the learned weights
    predict, frac_sig_negative where its targets significantly run opposite.
    frac_same_sign_when_sig flags TFs whose direction flips between cells.
    """
    median_score = scores.median(axis=0)
    is_sig = padj < alpha
    same_sign = np.sign(scores).eq(np.sign(median_score), axis=1)

    table = pd.DataFrame({
        "TF": scores.columns,
        "mean_score": scores.mean(axis=0).values,
        "median_score": median_score.values,
        "std_score": scores.std(axis=0).values,
        "frac_significant": is_sig.mean(axis=0).values,
        "frac_sig_positive": (is_sig & (scores > 0)).mean(axis=0).values,
        "frac_sig_negative": (is_sig & (scores < 0)).mean(axis=0).values,
        "frac_same_sign_when_sig": ((same_sign & is_sig).sum(axis=0) / is_sig.sum(axis=0).replace(0, np.nan)).values,
        "q10_score": scores.quantile(0.10, axis=0).values,
        "q90_score": scores.quantile(0.90, axis=0).values,
    })
    table["_abs_mean_score"] = table["mean_score"].abs()
    table = table.sort_values(
        ["frac_significant", "_abs_mean_score"], ascending=False
    ).drop(columns="_abs_mean_score").reset_index(drop=True)

    extra = role.join(pd.DataFrame({
        "tf_mean_expr": tf_expr.mean(axis=0),
        "tf_frac_detected": (tf_expr > 0).mean(axis=0),
    }))
    table = table.merge(extra, left_on="TF", right_index=True, how="left")
    front = ["TF", "tf_role", "tf_weight_direction", "tf_frac_negative_weights", "tf_mean_expr", "tf_frac_detected"]
    return table[front + [c for c in table.columns if c not in front]]


def group_b_table(scores, padj, adata_obs, label, groups, alpha, min_frac_active,
                  role, tf_expr, min_frac_expressed):
    """Each group against the rest -- Wilcoxon rank_genes_groups on the activity
    matrix, treating each regulon as if it were a gene.

    A positive Wilcoxon score only means "higher than the other cells": a TF that
    is strongly negative almost everywhere ranks high in whichever group is merely
    less negative. The group_* columns give the TF's actual activity inside the
    group so is_active_in_group can rule those out. expr_activity_class crosses
    the TF's own expression in the group with its in-group activity direction.
    """
    cats = adata_obs[label].astype(str)
    mask = cats.isin(groups).to_numpy()
    activity_adata = ad.AnnData(
        X=scores.loc[mask].to_numpy(),
        obs=pd.DataFrame({label: cats[mask].to_numpy()}, index=scores.index[mask]),
        var=pd.DataFrame(index=scores.columns),
    )
    activity_adata.obs[label] = activity_adata.obs[label].astype("category")
    sc.tl.rank_genes_groups(activity_adata, groupby=label, groups=groups, method="wilcoxon")
    # logfoldchanges assumes log-expression input; meaningless on signed ULM scores
    table = sc.get.rank_genes_groups_df(activity_adata, group=None).drop(columns="logfoldchanges")

    group_of = cats[mask].to_numpy()
    s, sig = scores.loc[mask], padj.loc[mask] < alpha
    e = tf_expr.loc[s.index, s.columns]
    in_group = pd.concat({
        "group_mean_score": s.groupby(group_of).mean().stack(),
        "group_frac_significant": sig.groupby(group_of).mean().stack(),
        "group_frac_sig_positive": (sig & (s > 0)).groupby(group_of).mean().stack(),
        "group_frac_sig_negative": (sig & (s < 0)).groupby(group_of).mean().stack(),
        "group_tf_mean_expr": e.groupby(group_of).mean().stack(),
        "group_tf_frac_detected": (e > 0).groupby(group_of).mean().stack(),
    }, axis=1)
    in_group.index.names = ["group", "names"]
    table = table.merge(in_group.reset_index(), on=["group", "names"], how="left")
    table = table.merge(role, left_on="names", right_index=True, how="left")
    table.insert(0, "n_cells_in_group", table["group"].map(pd.Series(group_of).value_counts()))
    table["is_active_in_group"] = (
        (table["scores"] > 0)
        & (table["pvals_adj"] < alpha)
        & (table["group_mean_score"] > 0)
        & (table["group_frac_sig_positive"] >= min_frac_active)
    )
    table["is_expressed_in_group"] = table["group_tf_frac_detected"] >= min_frac_expressed
    table["is_active_and_expressed"] = table["is_active_in_group"] & table["is_expressed_in_group"]

    direction = np.select(
        [
            (table["group_mean_score"] > 0) & (table["group_frac_sig_positive"] >= min_frac_active),
            (table["group_mean_score"] < 0) & (table["group_frac_sig_negative"] >= min_frac_active),
        ],
        ["positive", "negative"], default="inactive",
    )
    expressed = np.where(table["is_expressed_in_group"], "expressed", "low_expr")
    table["expr_activity_class"] = pd.Series(expressed, index=table.index) + "_" + direction
    return table


def compare_table(scores, padj, tf_expr, obs, key, case, ref, sample_key, split_by,
                  alpha, min_cells_per_sample, role):
    """CASE vs. REFERENCE differential TF activity, optionally per --split_by value.

    With sample_key: pseudobulk -- each sample's cells are averaged into one value
    per TF and samples are compared with a Welch t-test (n = samples, not cells).
    Without it: cells compared directly (Mann-Whitney U), reported as
    AUC = P(case cell > reference cell). padj is BH within each split.
    """
    grp = obs[key].astype(str)
    keep = grp.isin([case, ref]).to_numpy()
    if split_by is None:
        splits = [("all", keep)]
    else:
        split_vals = obs[split_by].astype(str).to_numpy()
        splits = [(v, keep & (split_vals == v)) for v in sorted(np.unique(split_vals[keep]))]

    tables = []
    for split, m in splits:
        s, sig, e = scores[m], padj[m] < alpha, tf_expr[m]
        is_case = (grp[m] == case).to_numpy()
        t = pd.DataFrame(index=scores.columns)
        t.index.name = "TF"
        t["n_cells_case"], t["n_cells_ref"] = is_case.sum(), (~is_case).sum()
        t["mean_score_case"], t["mean_score_ref"] = s[is_case].mean(), s[~is_case].mean()
        for name, sel in (("case", is_case), ("ref", ~is_case)):
            t[f"frac_sig_positive_{name}"] = (sig[sel] & (s[sel] > 0)).mean()
            t[f"frac_sig_negative_{name}"] = (sig[sel] & (s[sel] < 0)).mean()
            t[f"tf_mean_expr_{name}"] = e[sel].mean()
            t[f"tf_frac_detected_{name}"] = (e[sel] > 0).mean()

        if sample_key is not None:
            smp = obs[sample_key].astype(str).to_numpy()[m]
            counts = pd.Series(smp).value_counts()
            ok = np.isin(smp, counts[counts >= min_cells_per_sample].index)
            per_sample = s[ok].groupby(smp[ok]).mean()
            sample_group = pd.Series(grp[m].to_numpy()[ok], index=smp[ok]).groupby(level=0).first()
            case_s = per_sample.loc[sample_group.index[sample_group == case]]
            ref_s = per_sample.loc[sample_group.index[sample_group == ref]]
            t["n_samples_case"], t["n_samples_ref"] = len(case_s), len(ref_s)
            if len(case_s) >= 2 and len(ref_s) >= 2:
                t["mean_score_case"], t["mean_score_ref"] = case_s.mean(), ref_s.mean()
                stat, p = stats.ttest_ind(case_s, ref_s, equal_var=False, axis=0)
                t["test"] = "pseudobulk_welch_t"
            else:
                stat = p = np.full(len(t), np.nan)
                t["test"] = "insufficient_samples"
        else:
            u, p = stats.mannwhitneyu(s[is_case], s[~is_case], axis=0)
            stat = u / (is_case.sum() * (~is_case).sum())
            t["test"] = "cell_wilcoxon_auc"

        t["statistic"], t["pval"] = stat, p
        t["diff_case_minus_ref"] = t["mean_score_case"] - t["mean_score_ref"]
        t["padj"] = np.nan
        tested = t["pval"].notna()
        if tested.any():
            t.loc[tested, "padj"] = stats.false_discovery_control(t.loc[tested, "pval"])
        t["direction"] = np.where(t["diff_case_minus_ref"] > 0, "higher_in_case", "higher_in_ref")
        t["is_differential"] = t["padj"] < alpha
        t.insert(0, "split", split)
        tables.append(t.reset_index())

    table = pd.concat(tables, ignore_index=True)
    table = table.merge(role, left_on="TF", right_index=True, how="left")
    front = ["split", "TF", "test", "diff_case_minus_ref", "statistic", "pval", "padj",
             "is_differential", "direction", "mean_score_case", "mean_score_ref"]
    table = table[front + [c for c in table.columns if c not in front]]
    table["_abs"] = table["diff_case_minus_ref"].abs()
    return table.sort_values(["split", "padj", "_abs"], ascending=[True, True, False]).drop(columns="_abs").reset_index(drop=True)


def write_tf_list(tfs, path):
    """One TF name per line, most important first -- same format as module3's protein_list.txt."""
    tfs = list(dict.fromkeys(tfs))
    with open(path, "w") as f:
        f.write("\n".join(tfs) + ("\n" if tfs else ""))
    print(f"  {len(tfs)} key TFs -> {path}")


def validate_regulon_args(args, adata):
    if args.label not in adata.obs.columns:
        raise RuntimeError(f"--label {args.label!r} not found in adata.obs columns: {adata.obs.columns.tolist()}")
    if args.groups is not None:
        if [g.lower() for g in args.groups] == ["all"]:
            args.groups = adata.obs[args.label].astype(str).unique().tolist()
            print(f"--groups all -> {len(args.groups)} values of adata.obs[{args.label!r}].")
        if len(args.groups) < 2:
            raise RuntimeError("--groups needs at least two values to compare (Group B is a contrast).")
        missing = set(args.groups) - set(adata.obs[args.label].astype(str).unique())
        if missing:
            raise RuntimeError(f"--groups {sorted(missing)} not present in adata.obs[{args.label!r}].")
    if (args.compare_key is None) != (args.compare_groups is None):
        raise RuntimeError("--compare_key and --compare_groups must be given together.")
    if args.compare_key is not None:
        for col in (args.compare_key, args.sample_key, args.split_by):
            if col is not None and col not in adata.obs.columns:
                raise RuntimeError(f"{col!r} not found in adata.obs columns: {adata.obs.columns.tolist()}")
        case, ref = args.compare_groups
        if case == ref:
            raise RuntimeError("--compare_groups needs two different values.")
        present = set(adata.obs[args.compare_key].astype(str).unique())
        if {case, ref} - present:
            raise RuntimeError(f"--compare_groups {sorted({case, ref} - present)} not present in adata.obs[{args.compare_key!r}].")
        if args.sample_key is not None:
            sub = adata.obs[adata.obs[args.compare_key].astype(str).isin([case, ref])]
            mixed = sub.groupby(sub[args.sample_key].astype(str))[args.compare_key].nunique()
            if (mixed > 1).any():
                raise RuntimeError(
                    f"samples {mixed[mixed > 1].index.tolist()} carry both --compare_groups "
                    f"values; --sample_key assumes each sample belongs to exactly one condition."
                )


def run_regulon_activity(args):
    import decoupler as dc
    from regvelo import REGVELOVI

    print(f"Loading {args.input} ...")
    adata = sc.read_h5ad(args.input)
    validate_regulon_args(args, adata)

    tf_genes = adata.var_names[adata.var["TF"].astype(bool)].tolist()
    print(f"{len(tf_genes)} TFs flagged in adata.var['TF'].")

    print(f"Loading RegVelo model from {args.model} ...")
    vae = REGVELOVI.load(args.model, adata)

    print("Pulling RegVelo's refined GRN (regvelo.tl.inferred_grn) ...")
    net = refined_grn_network(vae, adata, args.label, tf_genes)
    net_path = os.path.join(args.output_dir, "regvelo_refined_grn.parquet")
    net.to_parquet(net_path)
    print(f"  {len(net)} TF-target edges ({net['source'].nunique()} TFs) -> {net_path}")

    print("Scoring per-cell regulon activity (decoupler ULM) ...")
    expr = normalized_expression(adata)
    repaired = dc.mt.ulm(expr, net, tmin=args.tmin, verbose=True)
    if repaired is not None:
        # Cells with no counts: decoupler drops them and returns a new AnnData
        # instead of writing into expr. Keep adata.obs on the same cells.
        print(f"  {expr.n_obs - repaired.n_obs} cell(s) with no counts left out of the activity scores.")
        expr = repaired
        adata = adata[expr.obs_names]
    scores = expr.obsm["score_ulm"]
    padj = expr.obsm["padj_ulm"]
    scores.to_parquet(os.path.join(args.output_dir, "regulon_activity_ulm_scores.parquet"))
    padj.to_parquet(os.path.join(args.output_dir, "regulon_activity_ulm_padj.parquet"))
    print(f"  activity matrix: {scores.shape[0]} cells x {scores.shape[1]} TFs")

    role = tf_role_table(net)
    tf_expr = tf_expression(expr, scores.columns.tolist())

    print("Group A: activity over all cells ...")
    table_a = group_a_table(scores, padj, args.sig_alpha, role, tf_expr)
    table_a_path = os.path.join(args.output_dir, "key_TF_table_activity_global.csv")
    table_a.to_csv(table_a_path, index=False)
    print(f"  -> {table_a_path}")
    key_a = table_a[
        (table_a["frac_sig_positive"] >= args.min_frac_active)
        & (table_a["tf_frac_detected"] >= args.min_frac_expressed)
    ].sort_values("frac_sig_positive", ascending=False)
    write_tf_list(key_a["TF"], os.path.join(args.output_dir, "TF_list_global.txt"))

    if args.groups is not None:
        print(f"Group B: each of {len(args.groups)} groups in adata.obs[{args.label!r}] against the rest ...")
        table_b = group_b_table(
            scores, padj, adata.obs, args.label, args.groups, args.sig_alpha, args.min_frac_active,
            role, tf_expr, args.min_frac_expressed,
        )
        table_b_path = os.path.join(args.output_dir, f"key_TF_table_activity_by_{args.label}.csv")
        table_b.to_csv(table_b_path, index=False)
        print(f"  -> {table_b_path}")
        key_b = table_b[table_b["is_active_and_expressed"]].sort_values("scores", ascending=False)
        write_tf_list(key_b["names"], os.path.join(args.output_dir, f"TF_list_by_{args.label}.txt"))

    if args.compare_key is not None:
        case, ref = args.compare_groups
        print(f"Compare: {case} vs {ref} (adata.obs[{args.compare_key!r}])"
              + (f", per {args.split_by}" if args.split_by else "") + " ...")
        if args.sample_key is None:
            print("  WARNING: no --sample_key -- testing cells as independent replicates. "
                  "If the condition is a per-patient label, p-values will be badly "
                  "overconfident; pass --sample_key.")
        table_c = compare_table(
            scores, padj, tf_expr, adata.obs, args.compare_key, case, ref, args.sample_key,
            args.split_by, args.sig_alpha, args.min_cells_per_sample, role,
        )
        n_bad = (table_c.drop_duplicates("split")["test"] == "insufficient_samples").sum()
        if n_bad:
            print(f"  WARNING: {n_bad} split(s) have < 2 samples per condition -- no test run there.")
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", f"{args.compare_key}_{case}_vs_{ref}")
        table_c_path = os.path.join(args.output_dir, f"key_TF_table_compare_{safe}.csv")
        table_c.to_csv(table_c_path, index=False)
        print(f"  -> {table_c_path}")
        expressed = table_c[["tf_frac_detected_case", "tf_frac_detected_ref"]].max(axis=1) >= args.min_frac_expressed
        key_c = table_c[table_c["is_differential"] & expressed].sort_values("padj")
        write_tf_list(key_c["TF"], os.path.join(args.output_dir, f"TF_list_compare_{safe}.txt"))


# ── perturbation ──────────────────────────────────────────────────────────────

MACROSTATE_ATTEMPTS = 3


def regvelo_velocity(vae, adata, seed):
    """Velocity of every cell from the GRN currently in `vae`.

    add_regvelo_outputs_to_adata draws posterior samples. Seeding right before it
    gives the baseline and every knock-out the same draws, so their difference
    comes from the GRN alone, not from sampling noise.
    """
    import torch

    torch.manual_seed(seed)
    return vae.add_regvelo_outputs_to_adata(adata=adata)


def velocity_estimator(adata_velo):
    import cellrank as cr

    vk = cr.kernels.VelocityKernel(adata_velo).compute_transition_matrix(show_progress_bar=False)
    return cr.estimators.GPCCA(vk)


def petsc_available():
    try:
        import petsc4py  # noqa: F401
        import slepc4py  # noqa: F401
    except ImportError:
        return False
    return True


def fate_probabilities(g):
    """Cells x terminal states, solved directly: iterative GMRES (CellRank's
    default) can leave small negative probabilities and abort. use_petsc must
    match what is installed, because with use_petsc=True and no petsc4py CellRank
    silently swaps solver="direct" back to GMRES."""
    g.compute_fate_probabilities(solver="direct", use_petsc=petsc_available(), show_progress_bar=False)
    fp = g.fate_probabilities
    return pd.DataFrame(np.asarray(fp), index=g.adata.obs_names, columns=list(fp.names))


def perturbation_baseline(args, adata, vae):
    """CellRank's terminal states and fate probabilities on the unperturbed model.

    Computed once and shared by every knock-out batch, so all TFs are scored
    against the same terminal cells. GPCCA's terminal states come out of a
    random-start eigensolver, so recomputing them per batch could differ.
    """
    start = time.perf_counter()
    adata_velo = regvelo_velocity(vae, adata, args.seed)
    print(f"  velocity: {time.perf_counter() - start:.0f}s", flush=True)
    g = velocity_estimator(adata_velo)
    print(f"  transition matrix: {time.perf_counter() - start:.0f}s", flush=True)
    for attempt in range(1, MACROSTATE_ATTEMPTS + 1):
        try:
            # SLEPc's Krylov-Schur starts from a random vector and occasionally
            # does not converge; a fresh attempt usually does.
            g.compute_macrostates(n_states=args.n_states, cluster_key=args.label)
            g.predict_terminal_states()
            break
        except Exception as e:
            if attempt == MACROSTATE_ATTEMPTS:
                raise
            print(f"  macrostates failed ({e}); retrying ({attempt + 1}/{MACROSTATE_ATTEMPTS})")
    print(f"  terminal states: {time.perf_counter() - start:.0f}s", flush=True)
    terminal = g.terminal_states
    terminal_cells = {str(s): terminal.index[terminal == s].tolist() for s in terminal.cat.categories}
    fate_probs = fate_probabilities(g)
    print(f"  fate probabilities: {time.perf_counter() - start:.0f}s", flush=True)
    return terminal_cells, fate_probs


def run_perturbation_worker(args):
    """Knock out one batch of TFs (--_ko_list) and pickle each TF's per-state AUC
    and p-value to --_worker_batch. Runs in its own process: regvelo/CellRank
    objects pile up faster than Python frees them, and the OS reclaims all of it
    when the process exits.

    Adapted from regvelo.tl.TFScanning_func (regvelo 0.4.2, BSD-3-Clause,
    Copyright (c) 2025 Theis Lab), which 0.4.2 ships broken (it reads
    g2.macrostates, always None there). Same knock-out, velocity, terminal
    states and abundance_test; differs in that the baseline is computed once
    and shared, the knock-out reuses the baseline's random seed, and raw
    p-values are returned for a single BH over all TFs."""
    from regvelo import REGVELOVI
    from regvelo.metrics import abundance_test

    with open(os.path.join(os.path.dirname(args._worker_batch), "baseline.pkl"), "rb") as f:
        baseline = pickle.load(f)
    base_fp = baseline["fate_probs"]

    adata = sc.read_h5ad(args.input)
    vae = REGVELOVI.load(args.model, adata)
    grn = vae.module.v_encoder.fc1.weight.data  # rows = target, columns = regulator
    raw_grn = grn.clone()

    results = {}
    for tf in args._ko_list.split(","):
        grn.copy_(raw_grn)
        w = grn[:, adata.var_names.get_loc(tf)]
        w[w.abs() > args.cutoff] = 0  # a view: zeroes the TF's outgoing links in the model

        g = velocity_estimator(regvelo_velocity(vae, adata, args.seed))
        g.set_terminal_states(baseline["terminal_cells"])
        ko_fp = fate_probabilities(g).reindex(columns=base_fp.columns).fillna(0)

        # A state no cell can reach after the knock-out has no defined effect
        # (abundance_test returns NaN for an all-zero column).
        reached = (ko_fp.sum(axis=0) > 0).to_numpy()
        test = abundance_test(base_fp * reached, ko_fp.set_axis(ko_fp.index + "_ko"), "likelihood")
        # Raw p-values; run_perturbation applies one BH over every TF x state test.
        results[tf] = test[["coefficient", "p-value"]]
        print(f"  {tf} done")

    with open(args._worker_batch, "wb") as f:
        pickle.dump(results, f)


def write_terminal_states(terminal_cells, obs, label, path):
    """One row per terminal cell, and a printed summary of what each state is made of,
    so CellRank's choice can be checked before the ranking is trusted."""
    rows = [(state, cell) for state, cells in terminal_cells.items() for cell in cells]
    table = pd.DataFrame(rows, columns=["terminal_state", "cell"])
    table[label] = obs.loc[table["cell"], label].astype(str).to_numpy()
    table.to_csv(path, index=False)
    print(f"  {len(terminal_cells)} terminal states picked by CellRank -> {path}")
    for state, g in table.groupby("terminal_state", sort=False):
        comp = ", ".join(f"{k} ({v})" for k, v in g[label].value_counts().items())
        print(f"    {state}: {len(g)} cells -- {comp}")


def rank_perturbation(auc, pval, fdr, alpha):
    """Each TF scored by its strongest fate-promoting effect: max over terminal
    states of AUC - 0.5. Averaging over states would dilute a TF that drives a
    single fate; with two complementary states the mean is 0.5 by construction."""
    effect = auc - 0.5
    rows = []
    for tf in auc.index:
        if effect.loc[tf].isna().all():
            rows.append((tf, np.nan, np.nan, np.nan, np.nan, np.nan, 0))
            continue
        state = effect.loc[tf].idxmax()
        rows.append((tf, state, effect.at[tf, state], auc.at[tf, state], pval.at[tf, state],
                     fdr.at[tf, state], int((fdr.loc[tf] < alpha).sum())))
    table = pd.DataFrame(rows, columns=["TF", "best_terminal_state", "max_effect", "auc",
                                        "pvalue", "fdr", "n_significant_states"])
    return table.sort_values(["max_effect", "pvalue"], ascending=[False, True]).reset_index(drop=True)


def run_perturbation(args):
    from regvelo import REGVELOVI

    print(f"Loading {args.input} ...")
    adata = sc.read_h5ad(args.input)
    if args.label not in adata.obs.columns:
        raise RuntimeError(f"--label {args.label!r} not found in adata.obs columns: {adata.obs.columns.tolist()}")
    tf_genes = adata.var_names[adata.var["TF"].astype(bool)].tolist()
    print(f"{len(tf_genes)} TFs flagged in adata.var['TF'].")

    # Everything that changes the results names the cache, so a rerun with other
    # settings starts fresh while an identical rerun resumes.
    key = "|".join([os.path.abspath(args.input), os.path.abspath(args.model), args.label,
                    str(args.n_states), str(args.cutoff), str(args.seed), str(args.batch_size),
                    ",".join(tf_genes)])
    cache_dir = os.path.join(args.output_dir, f"_perturbation_cache_{hashlib.sha1(key.encode()).hexdigest()[:10]}")
    os.makedirs(cache_dir, exist_ok=True)

    baseline_path = os.path.join(cache_dir, "baseline.pkl")
    if os.path.exists(baseline_path):
        print(f"Baseline: reusing {baseline_path}")
        with open(baseline_path, "rb") as f:
            baseline = pickle.load(f)
    else:
        print("Baseline: RegVelo velocity -> CellRank macrostates -> terminal states -> fate probabilities ...")
        if not petsc_available():
            print("  petsc4py/slepc4py not installed: CellRank computes the macrostates on a dense "
                  "cells x cells matrix. This works, but takes minutes to an hour (once per run) "
                  "instead of seconds, and needs about 8 bytes x cells^2 of memory.")
        import torch

        vae = REGVELOVI.load(args.model, adata)
        terminal_cells, fate_probs = perturbation_baseline(args, adata, vae)
        del vae
        torch.cuda.empty_cache()
        baseline = {"terminal_cells": terminal_cells, "fate_probs": fate_probs}
        with open(baseline_path, "wb") as f:
            pickle.dump(baseline, f)
    write_terminal_states(baseline["terminal_cells"], adata.obs, args.label,
                          os.path.join(args.output_dir, "terminal_states.csv"))
    if len(baseline["terminal_cells"]) < 2:
        print("  WARNING: fewer than two terminal states; every cell then reaches the same "
              "fate and no knock-out can change it. Try a larger --n_states.")

    # pyGPCCA sets PYTHONWARNINGS on import; a worker that inherits it skips
    # `import warnings` and crashes on pyGPCCA's own warning.
    worker_env = {k: v for k, v in os.environ.items() if k != "PYTHONWARNINGS"}
    batches = [tf_genes[i:i + args.batch_size] for i in range(0, len(tf_genes), args.batch_size)]
    results = {}
    for b, batch in enumerate(batches, 1):
        batch_out = os.path.join(cache_dir, f"batch_{b:04d}.pkl")
        if os.path.exists(batch_out):
            print(f"[batch {b}/{len(batches)}] already done, skipping ({', '.join(batch)})")
        else:
            print(f"[batch {b}/{len(batches)}] knocking out {', '.join(batch)}", flush=True)
            start = time.perf_counter()
            cmd = [
                sys.executable, os.path.abspath(__file__), "--method", "perturbation",
                "--input", args.input, "--model", args.model, "--output_dir", args.output_dir,
                "--cutoff", str(args.cutoff), "--seed", str(args.seed),
                "--_worker_batch", batch_out, "--_ko_list", ",".join(batch),
            ]
            rc = subprocess.run(cmd, env=worker_env).returncode
            if rc in (-9, 137):
                raise RuntimeError(
                    f"batch {b} was killed (likely out of memory). Finished batches are cached in "
                    f"{cache_dir}; rerun the same command with a smaller --batch_size to resume."
                )
            if rc != 0:
                raise RuntimeError(f"batch {b} failed (exit code {rc}); finished batches are cached in "
                                   f"{cache_dir} and reused when the same command is rerun.")
            print(f"[batch {b}/{len(batches)}] done in {time.perf_counter() - start:.0f}s", flush=True)
        with open(batch_out, "rb") as f:
            results.update(pickle.load(f))

    auc = pd.DataFrame({tf: r["coefficient"] for tf, r in results.items()}).T.loc[tf_genes]
    pval = pd.DataFrame({tf: r["p-value"] for tf, r in results.items()}).T.loc[tf_genes]
    q = np.full(pval.shape, np.nan)
    tested = pval.notna().to_numpy()
    q[tested] = stats.false_discovery_control(pval.to_numpy(dtype=float)[tested])
    fdr = pd.DataFrame(q, index=pval.index, columns=pval.columns)
    for name, df in (("auc", auc), ("pvalues", pval), ("fdr", fdr)):
        df.rename_axis("TF").to_csv(os.path.join(args.output_dir, f"perturbation_{name}.csv"))

    table = rank_perturbation(auc, pval, fdr, args.sig_alpha)
    table_path = os.path.join(args.output_dir, "key_TF_table_perturbation.csv")
    table.to_csv(table_path, index=False)
    print(f"  -> {table_path}")
    key_tfs = table[(table["max_effect"] >= args.min_effect) & (table["fdr"] < args.sig_alpha)]
    write_tf_list(key_tfs["TF"], os.path.join(args.output_dir, "TF_list_perturbation.txt"))


def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)
    if args.method == "out_degree":
        run_out_degree(args)
    elif args.method == "perturbation":
        if args._worker_batch:
            run_perturbation_worker(args)
            return
        run_perturbation(args)
    else:
        run_regulon_activity(args)
    print("Done.")


if __name__ == "__main__":
    main()
