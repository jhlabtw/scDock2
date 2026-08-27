"""The scType scoring algorithm, as a matrix product.

This is the algorithm from Ianevski et al., Nature Communications 2022, in the same shape
as the published implementation: every cell is scored against every candidate cell type,
and a cluster's score is the sum over its cells. The only thing that differs is how the
per-cell score matrix is obtained. Upstream fills it with a Python loop over cells; here
the same matrix is one dense product,

    ES = Z @ (W_pos - W_neg)

where ``Z`` is z-scaled expression over marker genes only and ``W`` holds each cell type's
marker weights divided by the square root of its marker count. The two are the same
arithmetic in a different order, and ``benchmarks/`` checks them against each other.

Set ``backend="cupy"`` to run the scoring on the GPU. The maths is unchanged. Until
2026-08-21 only the product was sent to the device, and that made no measurable
difference, because the product is the cheap part: on LUAD GSE131907 (198,103 cells,
27,578 genes, 1,639 markers, L40S) it was 0.14 s of a 3.93 s call. What dominated was
taking the marker columns out of the sparse matrix, which the code did twice -- once
over the whole matrix for the column moments, then again for every block. Subsetting
once and moving the moments, the densify and the z-score to the device as well takes
the same call to 0.95 s. See results/2026-08-21_sctype_gpu_bench/.

What that guarantees is float64 numerical equivalence for finite inputs, not bitwise
identity. The host path is bit-for-bit what it was; the device path sums in a different
order, which on LUAD moved cluster scores by at most 2e-10 and changed no label. Two
inputs deliberately keep the old route: a dense X, whose per-block column subset is
already cheap and whose up-front copy would defeat the block loop, and a sparse X too
large for the device, which falls back to host z-scoring with a warning.

Cells are processed in blocks so peak memory stays bounded. Every cell is still scored --
the block only limits how many of those scores are held at once before they are summed
into their cluster.
"""

from __future__ import annotations

import argparse
import warnings
from collections import Counter
from collections.abc import Mapping, Sequence

import numpy as np
import pandas as pd
from scipy import sparse

CELL_BLOCK = 100_000     # cells per block: 100k x 300 markers is ~240 MB at float64

SCORE_COLUMNS = [
    "cluster",
    "cell_type",
    "score",
    "n_cells",
    "n_pos_present",
    "n_neg_present",
]
LABEL_COLUMNS = [
    "cluster",
    "winner",
    "winner_score",
    "runner_up",
    "runner_up_score",
    "margin",
    "n_cells",
    "unknown",
]


def marker_sensitivity(pos_sets: dict[str, list[str]]) -> dict[str, float]:
    """Return each positive marker's scType sensitivity weight.

    A gene is counted once per cell type that lists it, because ``gene_sets_prepare.R``
    deduplicates each row before the sets reach ``sctype_score``. With one cell type,
    ``scales::rescale`` maps its zero-width input range to the midpoint of the output
    range, so every observed marker receives weight 0.5.
    """
    n_types = len(pos_sets)
    counts = Counter(gene for genes in pos_sets.values() for gene in dict.fromkeys(genes))
    if not counts:
        return {}
    if n_types == 1:
        return {gene: 0.5 for gene in counts}
    return {
        gene: (count - n_types) / (1.0 - n_types)
        for gene, count in counts.items()
    }


def _normalise_sets(marker_sets: Mapping[str, Sequence[str]]) -> dict[str, list[str]]:
    """Upper-case each set and drop repeats within a cell type.

    ``gene_sets_prepare.R`` ends each row with ``unique(na.omit(checkGeneSymbols(...)))``,
    so a gene listed twice under one cell type reaches the scorer once. Keeping the repeat
    would count it twice in the numerator and inflate ``sqrt(len(pos))`` in the
    denominator, and would inflate its occurrence count in ``marker_sensitivity`` -- which
    lowers that gene's weight, since the weight falls as the count rises.
    """
    return {
        cell_type: list(dict.fromkeys(str(gene).upper() for gene in genes))
        for cell_type, genes in marker_sets.items()
    }


def _validate_inputs(X, gene_names, clusters):
    if not hasattr(X, "shape") or len(X.shape) != 2:
        raise ValueError("X must be a two-dimensional cells-by-genes matrix")

    genes = np.asarray(gene_names, dtype=object)
    cluster_values = np.asarray(clusters, dtype=object)
    if genes.ndim != 1 or len(genes) != X.shape[1]:
        raise ValueError("gene_names must be one-dimensional with length X.shape[1]")
    if cluster_values.ndim != 1 or len(cluster_values) != X.shape[0]:
        raise ValueError("clusters must be one-dimensional with length X.shape[0]")
    if bool(pd.isna(cluster_values).any()):
        raise ValueError("clusters must not contain missing labels")

    return np.asarray([str(gene).upper() for gene in genes], dtype=object), cluster_values



def _weight_matrix(marker_index, sets, weights, dtype):
    """(markers x cell types), each column a marker set scaled by 1/sqrt(its size).

    A cell type contributes a column of zeros when none of its markers are present, which
    is what makes its score identically zero; score_clusters drops those columns rather
    than letting a zero score win a cluster.
    """
    n_types = len(sets)
    W = np.zeros((len(marker_index), n_types), dtype=dtype)
    present = np.zeros(n_types, dtype=np.int64)
    for column, (_, genes) in enumerate(sets.items()):
        rows = [marker_index[g] for g in genes if g in marker_index]
        if not rows:
            continue
        present[column] = len(rows)
        W[rows, column] = [weights.get(g, 1.0) for g in genes if g in marker_index]
        W[:, column] /= np.sqrt(len(rows))
    return W, present


def _zscore_block(block, means, sds):
    """z-scale a cells-by-markers block. R's scale() uses the sample sd; a constant gene
    has no spread to express, so its z-scores are zero rather than NaN."""
    if sparse.issparse(block):
        block = np.asarray(block.todense())
    # Dividing under `where=` still lets the masked lanes set the hardware FP flag, which
    # surfaces as a divide-by-zero warning on the next operation. Substituting a 1.0
    # divisor and zeroing the column afterwards gives the same answer without the flag.
    varying = sds > 0
    Z = np.asarray(block, dtype=np.float64) - means
    Z /= np.where(varying, sds, 1.0)
    Z[:, ~varying] = 0.0
    return Z


def _column_moments(X, columns=None):
    """Per-marker mean and sample sd over all cells, without densifying X.

    ``columns`` is None when X already holds nothing but the marker columns, which is
    how score_clusters calls it -- the subset is taken once, before the block loop.
    """
    n_cells = X.shape[0]
    sub = X if columns is None else X[:, columns]
    # An .h5ad matrix is usually float32, and scipy accumulates a sparse column sum in the
    # matrix's own dtype. Summing 650,000 float32 values, then squaring the mean and
    # subtracting, loses enough precision to move a cluster score by 0.04. Upcast first.
    if sparse.issparse(sub):
        sub = sub.astype(np.float64)
        sums = np.asarray(sub.sum(axis=0)).ravel()
        squares = np.asarray(sub.multiply(sub).sum(axis=0)).ravel()
    else:
        sub = np.asarray(sub, dtype=np.float64)
        sums = sub.sum(axis=0)
        squares = (sub ** 2).sum(axis=0)
    means = sums / n_cells
    centred = np.maximum(squares - n_cells * means ** 2, 0.0)
    sds = np.sqrt(centred / (n_cells - 1)) if n_cells > 1 else np.zeros_like(means)
    return means, sds


def _to_device(Xs, xp):
    """The marker submatrix, moved to the GPU once and kept sparse.

    The float64 upcast happens here for the same reason _column_moments does it on the
    host: an .h5ad matrix is float32, and a sparse column sum over hundreds of thousands
    of float32 values loses enough precision to move a cluster score.
    """
    if sparse.issparse(Xs):
        import cupyx.scipy.sparse as csp                     # noqa: F401  optional
        return csp.csr_matrix(Xs.astype(np.float64))
    return xp.asarray(np.asarray(Xs, dtype=np.float64))


def _device_fits(Xs, n_markers, block, xp):
    """Whether the resident-sparse path fits on the device, checked at call time.

    The submatrix is cells by markers, but that says nothing on its own: what has to fit
    is 12 bytes per stored value for the float64 CSR (8 data + 4 index), a second copy of
    that payload while the moments square it, and one dense block with its product. At a
    million cells and 3,000 markers those terms range from under 2 GB at 5% density to
    over 30 GB at 50%, so the estimate is compared against free memory rather than
    assumed. cupyx sparse also carries int32 indices in the pinned CuPy 13.6, which puts
    a hard ceiling at 2**31 stored values.
    """
    nnz = int(Xs.nnz)
    if nnz >= 2 ** 31:
        return False, f"nnz {nnz:,} is at or over the int32 index limit of cupyx sparse"
    need = 2 * 12 * nnz + 2 * 8 * block * n_markers
    free = int(xp.cuda.runtime.memGetInfo()[0])
    if need * 1.25 > free:
        return False, (f"needs about {need * 1.25 / 2 ** 30:.1f} GiB, "
                       f"{free / 2 ** 30:.1f} GiB free on the device")
    return True, ""


def _device_moments(Xg, xp):
    """_column_moments on the device, over a matrix that is already float64."""
    n_cells = Xg.shape[0]
    if hasattr(Xg, "multiply"):
        sums = xp.asarray(Xg.sum(axis=0)).ravel()
        squares = xp.asarray(Xg.multiply(Xg).sum(axis=0)).ravel()
    else:
        sums = Xg.sum(axis=0).ravel()
        squares = (Xg ** 2).sum(axis=0).ravel()
    means = sums / n_cells
    centred = xp.maximum(squares - n_cells * means ** 2, 0.0)
    sds = (xp.sqrt(centred / (n_cells - 1)) if n_cells > 1
           else xp.zeros_like(means))
    return means, sds


def _densify(block, xp):
    """A block as a dense float64 array on the device it already lives on."""
    return xp.asarray(block.toarray() if hasattr(block, "toarray") else block,
                      dtype=xp.float64)


def _device_zscore(block, means, sds, xp):
    """_zscore_block on the device. Same substitute-1.0 trick, same zeroed constants."""
    Z = _densify(block, xp)
    varying = sds > 0
    Z -= means
    Z /= xp.where(varying, sds, 1.0)
    Z[:, ~varying] = 0.0
    return Z


def score_clusters(
    X,
    gene_names,
    clusters,
    pos_sets,
    neg_sets,
    already_scaled=False,
    backend="numpy",
) -> pd.DataFrame:
    """Score every eligible cell type in every cluster.

    ``X`` is cells by genes, log-normalized unless ``already_scaled``. Returns one row per
    (cluster, cell type). Cell types with no positive marker present in ``X`` are omitted,
    matching the R implementation's drop of all-NA rows.
    """
    genes, cluster_values = _validate_inputs(X, gene_names, clusters)
    positive = _normalise_sets(pos_sets)
    negative = _normalise_sets(neg_sets)
    weights = marker_sensitivity(positive)

    marker_names = {g for sets in (positive, negative) for v in sets.values() for g in v}
    columns = np.asarray([i for i, g in enumerate(genes) if g in marker_names], dtype=np.int64)
    if len(cluster_values) == 0 or len(columns) == 0:
        return pd.DataFrame(columns=SCORE_COLUMNS)
    marker_index = {genes[i]: k for k, i in enumerate(columns)}

    cluster_codes, cluster_labels = pd.factorize(cluster_values, sort=False)
    n_clusters = len(cluster_labels)
    cluster_sizes = np.bincount(cluster_codes, minlength=n_clusters).astype(np.int64)

    types = list(positive)
    Wp, n_pos = _weight_matrix(marker_index, positive, weights, np.float64)
    # The R code scales the rows of Z for every gene in unique(unlist(gs)) once, before
    # any cell type is scored, so a gene that is positive for one type and negative for
    # another carries its weight in both roles. Passing the same weights here reproduces
    # that; a gene in no positive set falls back to 1.0 inside _weight_matrix.
    Wn, n_neg = _weight_matrix(marker_index, {t: negative.get(t, []) for t in types},
                               weights, np.float64)
    W = Wp - Wn

    xp = np
    if backend == "cupy":
        import cupy as xp                                    # noqa: F401  optional
        W = xp.asarray(W)
    elif backend != "numpy":
        raise ValueError(f"backend must be 'numpy' or 'cupy', not {backend!r}")

    # A sparse X gives up its marker columns once. Taking them per block on top of the
    # whole-matrix pass inside _column_moments was 70% of this function's wall time, and
    # it is why sending only the product to the GPU bought nothing. A dense X keeps the
    # per-block subset: indexing it is cheap, and hoisting the copy out of the loop would
    # materialise the entire cells-by-markers array at once, which is the bounded memory
    # the block loop exists to hold.
    sparse_input = sparse.issparse(X)
    Xs = X[:, columns].tocsr() if sparse_input else X

    # Keeping the submatrix on the device is a fast path, not the contract. It is taken
    # only when the input is sparse and the estimate fits in free device memory; anything
    # else z-scores on the host and sends Z per block, as the code did before 2026-08-21.
    resident = False
    if backend == "cupy" and sparse_input:
        resident, why = _device_fits(Xs, len(columns), CELL_BLOCK, xp)
        if not resident:
            warnings.warn(f"scType scoring stays on the host: {why}", RuntimeWarning,
                          stacklevel=2)
        else:
            Xs = _to_device(Xs, xp)

    if already_scaled:
        means = sds = None
    elif resident:
        means, sds = _device_moments(Xs, xp)
    else:
        means, sds = _column_moments(Xs, None if sparse_input else columns)

    totals = xp.zeros((n_clusters, len(types)), dtype=xp.float64)
    for start in range(0, Xs.shape[0], CELL_BLOCK):
        stop = min(start + CELL_BLOCK, Xs.shape[0])
        block = Xs[start:stop] if sparse_input else Xs[start:stop][:, columns]
        if already_scaled:
            Z = _densify(block, xp if resident else np)
        elif resident:
            Z = _device_zscore(block, means, sds, xp)
        else:
            Z = _zscore_block(block, means, sds)
        if backend == "cupy" and not resident:
            Z = xp.asarray(Z)
        # scType's own per-cell score matrix, cells x cell types.
        # BLAS raises spurious divide-by-zero and overflow flags on this product even when
        # both operands are entirely finite, and numpy surfaces them as warnings on the
        # next checked operation. The result is verified finite instead of trusting flags
        # that did not come from this arithmetic.
        with np.errstate(all="ignore"):
            ES = Z @ W
        if not bool(xp.isfinite(ES).all()):
            raise FloatingPointError(
                "non-finite per-cell scores; check the expression matrix for inf or NaN")
        codes = cluster_codes[start:stop]
        D = xp.zeros((stop - start, n_clusters), dtype=xp.float64)
        D[xp.arange(stop - start), xp.asarray(codes)] = 1.0
        totals += D.T @ ES
    if backend == "cupy":
        totals = xp.asnumpy(totals)

    rows = []
    for column, cell_type in enumerate(types):
        if n_pos[column] == 0:       # no positive marker in the data: dropped, cannot win
            continue
        for row, cluster_label in enumerate(cluster_labels):
            rows.append({
                "cluster": cluster_label,
                "cell_type": cell_type,
                "score": float(totals[row, column]),
                "n_cells": int(cluster_sizes[row]),
                "n_pos_present": int(n_pos[column]),
                "n_neg_present": int(n_neg[column]),
            })
    return pd.DataFrame(rows, columns=SCORE_COLUMNS)

def assign_labels(scores_df, unknown_rule=True, unknown_fraction=0.25) -> pd.DataFrame:
    """Select each cluster's highest-scoring type and apply scType's unknown rule.

    unknown_rule / unknown_fraction expose the one place this function can override the
    highest-scoring type: Ianevski et al. relabel a cluster "Unknown" when its winning
    score falls below ncells/4, i.e. a quarter of a point per cell. That divisor was
    hardcoded here and no caller could reach it, so a threshold that decides whether a
    cluster gets a name at all was the only annotation parameter outside the config.
    unknown_fraction=0.25 reproduces the published rule; a smaller value names more
    clusters, and unknown_rule=False never assigns Unknown.
    """
    missing = set(SCORE_COLUMNS[:4]) - set(scores_df.columns)
    if missing:
        raise ValueError(f"scores_df is missing required columns: {sorted(missing)}")
    if scores_df.empty:
        return pd.DataFrame(columns=LABEL_COLUMNS)

    records = []
    for cluster_label, group in scores_df.groupby("cluster", sort=False, dropna=False):
        ranked = group.sort_values("score", ascending=False, kind="mergesort")
        top = ranked.iloc[0]
        runner_up = ranked.iloc[1] if len(ranked) > 1 else None
        winner_score = float(top["score"])
        n_cells_values = ranked["n_cells"].unique()
        if len(n_cells_values) != 1:
            raise ValueError(f"cluster {cluster_label!r} has inconsistent n_cells values")
        n_cells = int(n_cells_values[0])
        is_unknown = bool(unknown_rule and winner_score < n_cells * float(unknown_fraction))

        if runner_up is None:
            runner_up_name = None
            runner_up_score = np.nan
            margin = np.nan
        else:
            runner_up_name = runner_up["cell_type"]
            runner_up_score = float(runner_up["score"])
            margin = winner_score - runner_up_score

        records.append({
            "cluster": cluster_label,
            "winner": "Unknown" if is_unknown else top["cell_type"],
            "winner_score": winner_score,
            "runner_up": runner_up_name,
            "runner_up_score": runner_up_score,
            "margin": margin,
            "n_cells": n_cells,
            "unknown": is_unknown,
        })

    result = pd.DataFrame.from_records(records, columns=LABEL_COLUMNS)
    result["unknown"] = result["unknown"].astype(bool)
    return result


def _literal_scores(X, gene_names, clusters, pos_sets, neg_sets) -> pd.DataFrame:
    """Small-data translation of the R loops, used only by ``_selfcheck``."""
    genes = np.asarray([str(gene).upper() for gene in gene_names], dtype=object)
    positive = _normalise_sets(pos_sets)
    negative = _normalise_sets(neg_sets)

    means = X.mean(axis=0)
    standard_deviations = X.std(axis=0, ddof=1)
    Z = np.zeros_like(X, dtype=np.float64)
    nonconstant = standard_deviations > 0.0
    Z[:, nonconstant] = (
        (X[:, nonconstant] - means[nonconstant])
        / standard_deviations[nonconstant]
    )

    sensitivity = marker_sensitivity(positive)
    positive_names = set(sensitivity)
    for gene_index, gene in enumerate(genes):
        if gene in positive_names:
            Z[:, gene_index] *= sensitivity[gene]

    cluster_values = np.asarray(clusters, dtype=object)
    cluster_labels = pd.unique(cluster_values)
    records = []
    for cell_type, listed_positive in positive.items():
        pos_members = set(listed_positive)
        pos_indices = [i for i, gene in enumerate(genes) if gene in pos_members]
        if not pos_indices:
            continue
        neg_members = set(negative.get(cell_type, ()))
        neg_indices = [i for i, gene in enumerate(genes) if gene in neg_members]

        per_cell = []
        for cell_index in range(X.shape[0]):
            sum_t1 = Z[cell_index, pos_indices].sum() / np.sqrt(len(pos_indices))
            if neg_indices:
                sum_t2 = -Z[cell_index, neg_indices].sum() / np.sqrt(len(neg_indices))
            else:
                sum_t2 = 0.0
            per_cell.append(sum_t1 + sum_t2)

        per_cell = np.asarray(per_cell)
        for cluster_label in cluster_labels:
            mask = cluster_values == cluster_label
            records.append({
                "cluster": cluster_label,
                "cell_type": cell_type,
                "score": float(per_cell[mask].sum()),
            })
    return pd.DataFrame.from_records(records)


def _selfcheck() -> bool:
    """Compare the aggregated implementation with a literal cell-wise translation."""
    rng = np.random.default_rng(20260813)
    n_cells, n_genes = 300, 80
    X = np.log1p(rng.poisson(lam=1.7, size=(n_cells, n_genes))).astype(np.float64)
    X[:, 79] = 2.0  # Exercise the explicit constant-gene handling.
    gene_names = [f"G{i:03d}" for i in range(n_genes)]
    clusters = rng.choice(np.asarray(["C0", "C1", "C2"]), size=n_cells,
                          p=[0.30, 0.45, 0.25])
    pos_sets = {
        "Type A": ["G001", "G002", "G002", "G010", "G079"],
        "Type B": ["G002", "G011", "G012", "G020"],
        "Type C": ["G010", "G021", "G022", "G023"],
        "Absent type": ["NOT_IN_DATA_1", "NOT_IN_DATA_2"],
    }
    neg_sets = {
        "Type A": ["G030", "NEGATIVE_ONLY_ABSENT"],
        "Type B": [],
        # G002 is positive for two cell types, so its sensitivity weight is below 1.
        # Listing it as a negative here is the only case that distinguishes weighting
        # negative markers from leaving them at 1.0, which is how the R code behaves and
        # what the 2026-08-14 rewrite briefly got wrong. Every other gene that appears as
        # a negative is positive for at most one type, where both readings coincide.
        "Type C": ["G001", "G002", "G031"],
        "Absent type": ["G001"],
    }

    failures = []

    literal = _literal_scores(X, gene_names, clusters, pos_sets, neg_sets)
    literal_indexed = literal.set_index(["cluster", "cell_type"])["score"].sort_index()
    # csc goes through .tocsr() inside score_clusters, which reorders the moment sums;
    # already_scaled skips the moments entirely and must land on the same scores.
    scaled = X - X.mean(axis=0)
    spread = X.std(axis=0, ddof=1)
    scaled /= np.where(spread > 0, spread, 1.0)
    scaled[:, spread == 0] = 0.0
    for representation, matrix in (("dense", X), ("sparse", sparse.csr_matrix(X)),
                                   ("csc", sparse.csc_matrix(X)),
                                   ("prescaled", scaled)):
        try:
            fast = score_clusters(
                matrix, gene_names, clusters, pos_sets, neg_sets,
                already_scaled=representation == "prescaled",
            )
            fast_indexed = fast.set_index(["cluster", "cell_type"])["score"].sort_index()
            if not literal_indexed.index.equals(fast_indexed.index):
                raise AssertionError("literal and aggregated score rows differ")
            max_difference = float(
                np.max(np.abs(literal_indexed.to_numpy() - fast_indexed.to_numpy()))
            )
            if max_difference > 1e-9:
                raise AssertionError(f"max abs difference {max_difference:.3e} exceeds 1e-9")
            print(f"PASS score agreement ({representation}); max abs difference: "
                  f"{max_difference:.3e}")
        except Exception as exc:  # noqa: BLE001 - report every independent self-check
            failures.append(f"score agreement ({representation}): {exc}")
            print(f"FAIL score agreement ({representation}): {exc}")

    try:
        fast_for_checks = score_clusters(
            sparse.csr_matrix(X), gene_names, clusters, pos_sets, neg_sets
        )
        if "Absent type" in set(fast_for_checks["cell_type"]):
            raise AssertionError("cell type with no positive markers was retained")
        print("PASS absent-marker cell type omitted")
    except Exception as exc:  # noqa: BLE001 - keep running to report all checks
        failures.append(f"absent-marker omission: {exc}")
        print(f"FAIL absent-marker cell type omitted: {exc}")
        fast_for_checks = pd.DataFrame(columns=SCORE_COLUMNS)

    try:
        labels = assign_labels(fast_for_checks)
        below_threshold = (
            labels["winner_score"] < labels["n_cells"] * 0.25   # the published default
        )
        if not bool(below_threshold.any()):
            raise AssertionError("test data produced no below-threshold cluster")
        if not bool((labels.loc[below_threshold, "winner"] == "Unknown").all()):
            raise AssertionError("a below-threshold winner was not changed to Unknown")
        if not bool(labels.loc[below_threshold, "unknown"].all()):
            raise AssertionError("unknown flag was not set")
        print("PASS below-threshold cluster assigned Unknown")
    except Exception as exc:  # noqa: BLE001 - report a clean non-zero self-check result
        failures.append(f"Unknown assignment: {exc}")
        print(f"FAIL below-threshold cluster assigned Unknown: {exc}")

    if failures:
        print(f"SELF-CHECK FAILED ({len(failures)} check(s))")
        return False
    print("SELF-CHECK PASSED")
    return True


def _main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selfcheck", action="store_true",
                        help="compare optimized scores with a literal implementation")
    args = parser.parse_args()
    if args.selfcheck:
        return 0 if _selfcheck() else 1
    parser.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
