"""GPU replacement for LIANA's permutation-test inner loop.

LIANA spends nearly all of its time in `_generate_perms_cube`: for each of `n_perms`
permutations it gathers the expression matrix by a shuffled cell index and then takes a
per-cluster mean with a Python loop over clusters and boolean-mask row selection. On the
full LUAD run (208,501 cells, n_perms=1000) that stage is 136s of a 206s pipeline -- 66%.

The mean-over-groups is a matrix product, and the permutation does not need to touch the
expression matrix at all:

    (I @ X[perm])[i, g] = sum_j I[i, j] * X[perm[j], g]
                        = sum_k I[i, perm_inv[k]] * X[k, g]      (k = perm[j])
                        = (I[:, perm_inv] @ X)[i, g]

so only the small one-hot indicator is permuted while X stays put. Permutations are then
batched so X is streamed from memory once per batch instead of once per permutation, which
is what actually dominates -- the operation is memory-bandwidth bound, not FLOP bound.

Correctness constraints, both enforced rather than assumed:

* **Only `agg_fun is np.mean` takes the fast path.** LIANA passes `_trimean` for CellChat
  (`_liana_pipe.py`: `agg_fun = _trimean` when the method is CellChat), and a trimean is a
  quantile, not a linear functional, so no matmul reproduces it. That case falls through to
  LIANA's own implementation.
* **The RNG stream is reproduced exactly.** Same `np.random.default_rng(seed)` consumed in
  the same order, so a given seed yields the same permutations as the CPU path and the
  p-values are comparable run to run.

The return value stays a host float64 ndarray of shape (n_perms, n_labels, n_genes), because
`_calculate_pvals` applies numpy ufuncs to it downstream.

Usage:

    import liana_gpu_perms
    liana_gpu_perms.apply()      # monkeypatches LIANA in place; safe to call twice
    ...
    li.mt.rank_aggregate(adata, ...)

`verify()` checks the GPU path against LIANA's own on a subsample before trusting it.
"""

from __future__ import annotations

import time

import numpy as np

# Keep a handle on the original so the fallback path and verify() can reach it.
_ORIGINAL = None
_TARGET_MODULE = None

# Seconds spent inside the permutation cube on the last call, and cumulatively. Lets a
# pipeline attribute LIANA's wall time between the permutation test and rank_aggregate's
# fixed cost (observed group means, complex assembly, five method scores, ranking) without
# a separate profiling run -- n_perms=0 is not a usable baseline because rank_aggregate
# then has no cellphone_pvals column to rank on.
LAST_SECONDS: float | None = None
TOTAL_SECONDS: float = 0.0
LAST_SHAPE: tuple | None = None
LAST_BATCH: int | None = None

# Cap the permutation batch on the size of the dense indicator it needs, not on a guessed
# permutation count -- the indicator is (n_cells, n_labels * batch) float32 and is the only
# allocation that grows with the batch.
_MAX_INDICATOR_BYTES = 1 << 30  # 1 GiB


def _import_target():
    global _TARGET_MODULE, _ORIGINAL
    if _TARGET_MODULE is None:
        from liana.method._pipe_utils import _get_mean_perms as mod

        _TARGET_MODULE = mod
        if _ORIGINAL is None:
            _ORIGINAL = mod._generate_perms_cube
    return _TARGET_MODULE


def _batch_size(n_cells: int, n_labels: int, n_perms: int) -> int:
    per_perm = n_cells * n_labels * 4
    if per_perm <= 0:
        return 1
    return max(1, min(n_perms, _MAX_INDICATOR_BYTES // per_perm))


def _gpu_generate_perms_cube(X, n_perms, labels_mask, seed, agg_fun, n_jobs, verbose):
    if agg_fun is not np.mean:
        # CellChat's trimean -- quantile-based, not expressible as a matmul.
        if verbose:
            print("    [liana-gpu] agg_fun is not np.mean; using LIANA's CPU implementation")
        return _ORIGINAL(X, n_perms, labels_mask, seed, agg_fun, n_jobs, verbose)

    try:
        import cupy as cp
        import cupyx.scipy.sparse as cpsp
        from scipy import sparse as spsp
    except Exception as exc:  # noqa: BLE001 - any import problem means no GPU path
        if verbose:
            print(f"    [liana-gpu] GPU unavailable ({exc}); using LIANA's CPU implementation")
        return _ORIGINAL(X, n_perms, labels_mask, seed, agg_fun, n_jobs, verbose)

    global LAST_SECONDS, TOTAL_SECONDS, LAST_SHAPE, LAST_BATCH
    _t0 = time.time()
    n_cells, n_genes = X.shape
    n_labels = int(labels_mask.shape[1])

    # X is streamed once per batch, so hold it transposed: (n_genes, n_cells) CSR lets the
    # product be sparse @ dense, the one orientation cupyx supports directly.
    if spsp.issparse(X):
        xt = cpsp.csr_matrix(spsp.csr_matrix(X).T.tocsr().astype(np.float32))
    else:
        xt = cp.asarray(np.asarray(X).T, dtype=cp.float32)

    # labels_mask rows are one-hot (one categorical label per cell), so argmax is the code.
    codes = np.argmax(labels_mask, axis=1).astype(np.int64)
    counts = labels_mask.sum(axis=0).astype(np.float32)
    counts_g = cp.asarray(np.where(counts == 0, 1.0, counts), dtype=cp.float32)

    rng = np.random.default_rng(seed=seed)
    idx = np.arange(n_cells)
    out = np.zeros((n_perms, n_labels, n_genes))  # float64, matching LIANA's own dtype

    batch = _batch_size(n_cells, n_labels, n_perms)
    if verbose:
        print(f"    [liana-gpu] {n_perms} perms x {n_labels} labels x {n_genes} genes, "
              f"batch={batch}")

    rows = cp.arange(n_cells, dtype=cp.int64)
    done = 0
    while done < n_perms:
        b = min(batch, n_perms - done)
        # Column block for permutation t occupies [t*n_labels, (t+1)*n_labels).
        ind = cp.zeros((n_cells, n_labels * b), dtype=cp.float32)
        for t in range(b):
            perm = rng.permutation(idx)
            perm_inv = np.empty(n_cells, dtype=np.int64)
            perm_inv[perm] = idx
            ind[rows, cp.asarray(codes[perm_inv], dtype=cp.int64) + t * n_labels] = 1.0

        prod = xt @ ind                      # (n_genes, n_labels * b)
        if cpsp.issparse(prod):
            prod = prod.toarray()

        prod = prod.reshape(n_genes, b, n_labels).transpose(1, 2, 0)  # (b, n_labels, n_genes)
        prod /= counts_g[None, :, None]
        out[done:done + b] = cp.asnumpy(prod)

        del ind, prod
        done += b

    cp.get_default_memory_pool().free_all_blocks()
    LAST_SECONDS = time.time() - _t0
    TOTAL_SECONDS += LAST_SECONDS
    LAST_SHAPE = (int(n_perms), n_labels, int(n_genes))
    LAST_BATCH = int(batch)
    if verbose:
        print(f"    [liana-gpu] permutation cube in {LAST_SECONDS:.2f}s")
    return out


def apply(verbose: bool = True) -> bool:
    """Swap LIANA's permutation cube generator for the GPU one. Idempotent."""
    mod = _import_target()
    if mod._generate_perms_cube is _gpu_generate_perms_cube:
        return True
    mod._generate_perms_cube = _gpu_generate_perms_cube
    if verbose:
        print("    [liana-gpu] patched liana...._get_mean_perms._generate_perms_cube")
    return True


def restore(verbose: bool = False) -> None:
    mod = _import_target()
    mod._generate_perms_cube = _ORIGINAL
    if verbose:
        print("    [liana-gpu] restored LIANA's original implementation")


def verify(n_cells: int = 4000, n_genes: int = 60, n_labels: int = 7,
           n_perms: int = 25, seed: int = 42) -> dict:
    """Compare the GPU cube against LIANA's own on random sparse data.

    Both paths consume the same seed, so agreement should be float32-vs-float64 rounding
    only, not merely distributional.
    """
    from scipy import sparse as spsp

    mod = _import_target()
    rng = np.random.default_rng(0)
    X = spsp.random(n_cells, n_genes, density=0.25, format="csr",
                    random_state=0, dtype=np.float32)
    codes = rng.integers(0, n_labels, size=n_cells)
    labels_mask = np.zeros((n_cells, n_labels), dtype=bool)
    labels_mask[np.arange(n_cells), codes] = True

    cpu = _ORIGINAL(X, n_perms, labels_mask, seed, np.mean, 1, False)
    gpu = _gpu_generate_perms_cube(X, n_perms, labels_mask, seed, np.mean, 1, False)

    diff = np.abs(cpu - gpu)
    denom = np.abs(cpu)
    rel = diff[denom > 0] / denom[denom > 0]
    res = {
        "shape_match": cpu.shape == gpu.shape,
        "shape": list(cpu.shape),
        "max_abs_diff": float(diff.max()),
        "mean_abs_diff": float(diff.mean()),
        "max_rel_diff": float(rel.max()) if rel.size else 0.0,
        "allclose_1e-5": bool(np.allclose(cpu, gpu, rtol=1e-5, atol=1e-6)),
        "correlation": float(np.corrcoef(cpu.ravel(), gpu.ravel())[0, 1]),
    }
    del mod
    return res


if __name__ == "__main__":
    import json

    apply(verbose=True)
    print(json.dumps(verify(), indent=2))
