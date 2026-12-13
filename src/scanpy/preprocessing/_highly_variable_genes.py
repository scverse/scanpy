from __future__ import annotations

import warnings
from dataclasses import dataclass
from functools import singledispatch
from inspect import signature
from typing import TYPE_CHECKING, TypedDict, cast

import numba
import numpy as np
import pandas as pd
from anndata import AnnData
from array_api_compat import array_namespace
from fast_array_utils import stats
from fast_array_utils.numba import njit
from fast_array_utils.types import HasArrayNamespace
from scverse_misc import Deprecation, deprecated_arg

from .. import logging as logg
from .._compat import CSBase, CSRBase, DaskArray, warn
from .._docs import DEPR_BATCH_KEY, doc_out_key, doc_use
from .._settings import Default, Verbosity, settings
from .._utils import (
    _doc_params,
    check_nonnegative_integers,
    dim_acc,
    raise_if_dask_feature_axis_chunked,
    sanitize_anndata,
)
from ..get import aggregate
from ..get._out import _legacy_out
from ..get._use import _get_arr, _get_vec, _ref_arg, _resolve_layer
from ._distributed import materialize_as_ndarray
from ._simple import filter_genes

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Concatenate, Literal, Protocol, Unpack

    from numpy.typing import NDArray

    from .._settings.presets import HVGFlavor
    from ..get._types import AdRef, LayerAcc

    # `skmisc.loess` ships no type hints, these cover the parts we use

    class _LoessOutputs(Protocol):
        @property
        def fitted_values(self) -> NDArray[np.float64]: ...

    class _LoessFit(Protocol):
        @property
        def outputs(self) -> _LoessOutputs: ...
        def fit(self) -> None: ...

    class _Loess(Protocol):
        def __call__(
            self,
            x: NDArray[np.floating],
            y: NDArray[np.floating],
            /,
            *,
            span: float,
            degree: int,
        ) -> _LoessFit: ...


@singledispatch
def clip_square_sum(
    data_batch: np.ndarray, clip_val: np.ndarray
) -> tuple[np.ndarray, np.ndarray] | tuple[DaskArray, DaskArray]:
    """Clip data_batch by clip_val.

    Parameters
    ----------
    data_batch
        The data to be clipped
    clip_val
        Clip by these values (must be broadcastable to the input data)

    Returns
    -------
        The clipeed data
    """
    batch_counts = data_batch.astype(np.float64).copy()
    clip_val_broad = np.broadcast_to(clip_val, batch_counts.shape)
    np.putmask(
        batch_counts,
        batch_counts > clip_val_broad,
        clip_val_broad,
    )

    squared_batch_counts_sum = np.square(batch_counts).sum(axis=0)
    batch_counts_sum = batch_counts.sum(axis=0)
    return squared_batch_counts_sum, batch_counts_sum


@clip_square_sum.register(DaskArray)
def _(data_batch: DaskArray, clip_val: np.ndarray) -> tuple[DaskArray, DaskArray]:
    n_blocks = data_batch.blocks.size

    def sum_and_sum_squares_clipped_from_block(block):
        return np.vstack(clip_square_sum(block, clip_val))[None, ...]

    squared_batch_counts_sum, batch_counts_sum = data_batch.map_blocks(
        sum_and_sum_squares_clipped_from_block,
        new_axis=(1,),
        chunks=((1,) * n_blocks, (2,), (data_batch.shape[1],)),
        meta=np.array([]),
        dtype=np.float64,
    ).sum(axis=0)
    return squared_batch_counts_sum, batch_counts_sum


@clip_square_sum.register(CSBase)
def _(data_batch: CSBase, clip_val: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    batch_counts = data_batch if isinstance(data_batch, CSRBase) else data_batch.tocsr()

    return _sum_and_sum_squares_clipped(
        batch_counts.indices,
        batch_counts.data,
        n_cols=batch_counts.shape[1],
        clip_val=clip_val,
        nnz=batch_counts.nnz,
    )


@clip_square_sum.register(HasArrayNamespace)
def _[A: HasArrayNamespace](data_batch: A, clip_val: np.ndarray) -> tuple[A, A]:
    xp = array_namespace(data_batch)
    batch_counts = xp.astype(data_batch, xp.float64, copy=True)
    clip_val_broad = xp.broadcast_to(clip_val, batch_counts.shape)
    # immutability issue, since jax cannot be mutated in place, we just create a new array with where
    batch_counts = xp.where(batch_counts > clip_val_broad, clip_val_broad, batch_counts)
    squared_batch_counts_sum = xp.sum(xp.square(batch_counts), axis=0)
    batch_counts_sum = xp.sum(batch_counts, axis=0)
    return squared_batch_counts_sum, batch_counts_sum


# parallel=False needed for accuracy
@numba.njit(cache=True, parallel=False)  # noqa: TID251
def _sum_and_sum_squares_clipped(
    indices: NDArray[np.integer],
    data: NDArray[np.floating],
    *,
    n_cols: int,
    clip_val: NDArray[np.float64],
    nnz: int,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    squared_batch_counts_sum = np.zeros(n_cols, dtype=np.float64)
    batch_counts_sum = np.zeros(n_cols, dtype=np.float64)
    for i in numba.prange(nnz):
        idx = indices[i]
        element = min(np.float64(data[i]), clip_val[idx])
        squared_batch_counts_sum[idx] += element**2
        batch_counts_sum[idx] += element

    return squared_batch_counts_sum, batch_counts_sum


def _highly_variable_genes_seurat_v3(
    adata: AnnData,
    *,
    flavor: Literal["seurat_v3", "seurat_v3_paper"] = "seurat_v3",
    use: LayerAcc | str | None = None,
    layer: str | None = None,
    n_top_genes: int = 2000,
    batch_key: AdRef | str | None = None,
    check_values: bool = True,
    span: float = 0.3,
    subset: bool = False,
    out: bool = False,
) -> pd.DataFrame | None:
    """See `highly_variable_genes`.

    For further implementation details see https://www.overleaf.com/read/ckptrbgzzzpg

    Returns
    -------
    Depending on `out` returns calculated metrics (:class:`~pd.DataFrame`) or
    updates `.var` with the following fields:

    highly_variable : :class:`bool`
        boolean indicator of highly-variable genes.
    **means**
        means per gene.
    **variances**
        variance per gene.
    **variances_norm**
        normalized variance per gene, averaged in the case of multiple batches.
    highly_variable_rank : :class:`float`
        Rank of the gene according to normalized variance, median rank in the case of multiple batches.
    highly_variable_nbatches : :class:`int`
        If batch_key is given, this denotes in how many batches genes are detected as HVG.

    """
    try:
        from skmisc.loess import loess
    except ImportError as e:
        e.add_note("Please install `scikit-misc` and try again.")
        raise
    df = pd.DataFrame(index=adata.var_names)
    data = _get_arr(adata, use, layer=layer)
    raise_if_dask_feature_axis_chunked(data)

    # on CSR, the clipped-sum scan below also checks the values
    check_later = check_values and isinstance(data, CSRBase)
    if check_values and not check_later and not check_nonnegative_integers(data):
        _warn_not_counts(flavor)

    try:
        batch_cat = (
            pd.Categorical(np.zeros(adata.shape[0], dtype=int))
            if batch_key is None
            else pd.Categorical(_get_vec(adata, batch_key, dim="obs", compat=True))
        )
        batch_info = batch_cat.to_numpy()
        batches, batch_codes = np.unique(batch_info, return_inverse=True)
        mean_vars = _seurat_v3_mean_vars(
            adata,
            data,
            df,
            (batch_cat, batches, batch_codes),
            aggregate_batches=batch_key is not None,
        )
        norm_gene_vars, counts = _seurat_v3_norm_gene_vars(
            data,
            (batch_info, batches, batch_codes),
            mean_vars,
            span=span,
            loess=loess,
            check=check_later,
        )
    except Exception:
        # warn before the error, as main does when the data aren’t counts
        if check_later and not check_nonnegative_integers(data):
            _warn_not_counts(flavor)
        raise
    if not counts:
        _warn_not_counts(flavor)
    norm_gene_vars = [ngv.reshape(1, -1) for ngv in norm_gene_vars]
    norm_gene_vars = np.concatenate(norm_gene_vars, axis=0)
    num_batches_high_var, median_ranked = _seurat_v3_ranks(norm_gene_vars, n_top_genes)

    df = df.assign(
        gene_name=df.index,
        highly_variable_nbatches=num_batches_high_var,
        highly_variable_rank=median_ranked,
        variances_norm=np.mean(norm_gene_vars, axis=0),
    )
    df["highly_variable"] = _seurat_v3_select(df, flavor, n_top_genes)

    if out is not True:
        cols = ["highly_variable", "highly_variable_rank", "means", "variances"]
        if batch_key is not None:
            cols.append("highly_variable_nbatches")
        res = pd.DataFrame(
            {col: df[col].to_numpy() for col in cols}, index=adata.var_names
        ).assign(
            variances_norm=df["variances_norm"].to_numpy().astype("float64", copy=False)
        )
        _write_hvg(adata, res, uns={"flavor": flavor})
        logg.hint(
            "added\n"
            "    'highly_variable', boolean vector (adata.var)\n"
            "    'highly_variable_rank', float vector (adata.var)\n"
            "    'means', float vector (adata.var)\n"
            "    'variances', float vector (adata.var)\n"
            "    'variances_norm', float vector (adata.var)"
        )
        if subset:
            adata._inplace_subset_var(df["highly_variable"].to_numpy())
    else:
        if batch_key is None:
            df = df.drop(["highly_variable_nbatches"], axis=1)
        if subset:
            df = df.iloc[df["highly_variable"].to_numpy(), :]

        return df
    return None


def _seurat_v3_norm_gene_vars(
    data: np.ndarray | CSBase | DaskArray,
    batch: tuple[np.ndarray, np.ndarray, NDArray[np.integer]],
    mean_vars: list[tuple[np.ndarray, np.ndarray]],
    *,
    span: float,
    loess: _Loess,
    check: bool,
) -> tuple[list[np.ndarray], bool]:
    """Compute the normalized gene variances per batch; with `check`, also check the values are counts.

    `batch` is the batch of each cell, the sorted unique batches and each cell’s index into them.
    """
    batch_info, batches, batch_codes = batch
    norm_gene_vars, counts = None, True
    if isinstance(data, CSRBase):
        norm_gene_vars, counts = _seurat_v3_norm_gene_vars_csr(
            data, batch_codes, mean_vars, span=span, loess=loess
        )
    if norm_gene_vars is None:
        counts = not check or check_nonnegative_integers(data)
        norm_gene_vars = [
            _seurat_v3_norm_gene_var(
                data[batch_info == b], mean, var, span=span, loess=loess
            )
            for b, (mean, var) in zip(batches, mean_vars, strict=True)
        ]
    if any(isinstance(e, DaskArray) for e in norm_gene_vars):
        import dask.array as da

        norm_gene_vars = da.compute(*norm_gene_vars)
    return norm_gene_vars, counts or not check


def _warn_not_counts(flavor: str) -> None:
    msg = f"`{flavor=!r}` expects raw count data, but non-integers were found."
    warn(msg, UserWarning)


def _seurat_v3_mean_vars(
    adata: AnnData,
    data: np.ndarray | CSBase | DaskArray,
    df: pd.DataFrame,
    batch: tuple[pd.Categorical, np.ndarray, NDArray[np.integer]],
    *,
    aggregate_batches: bool,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Set the means and variances of all cells in `df`; return those of each batch.

    `batch` is the batch of each cell, the sorted unique batches and each cell’s index into them.
    """
    batch_cat, batches, batch_codes = batch
    if (
        aggregate_batches
        and isinstance(data, CSRBase)
        and (batch_cat.codes >= 0).all()
        and (mean_vars := _seurat_v3_mean_vars_csr(data, df, batch_codes, len(batches)))
    ):
        return mean_vars
    df["means"], df["variances"] = stats.mean_var(data, axis=0, correction=1)
    aggregated_mean_var = _seurat_v3_batch_mean_var(
        adata, data, df, batch_cat, aggregate_batches=aggregate_batches
    )
    agg_batches = aggregated_mean_var.obs["__hvg_v3_batch_info__"].to_numpy()
    return [
        tuple(
            _dense_vec(aggregated_mean_var.layers[l][agg_batches == b])
            for l in ["mean", "var"]
        )
        for b in batches
    ]


def _seurat_v3_mean_vars_csr(
    data: CSRBase,
    df: pd.DataFrame,
    batch_codes: NDArray[np.integer],
    n_batches: int,
) -> list[tuple[np.ndarray, np.ndarray]] | None:
    """Like :func:`_seurat_v3_mean_vars` with batches, in one pass over `data`.

    The means and variances of all cells are those of :func:`fast_array_utils.stats.mean_var`,
    the ones per batch those of :func:`~scanpy.get.aggregate`, bit for bit.
    Returns `None` if a batch has fewer than two cells
    or the column indices of a row are not sorted.
    """
    n_obs = np.bincount(batch_codes, minlength=n_batches)
    if (n_obs < 2).any():
        return None
    n_threads = numba.get_num_threads()
    sums, squared_sums, mean, var, sorted_indices = _mean_var_by_batch_csr(
        data.indptr,
        data.indices,
        data.data,
        batch_codes,
        n_obs,
        n_cols=data.shape[1],
        n_blocks=n_threads,
        n_partials=n_threads,
    )
    if not sorted_indices:
        return None
    # as in `fast_array_utils.stats.mean_var(data, axis=0, correction=1)`
    n = data.shape[0]
    means, variances = _mean_var_from_partials(sums, squared_sums, n)
    variances *= n / (n - 1)
    df["means"], df["variances"] = means, variances
    # as in `aggregate(..., func=["mean", "var"])`, with `dof=1`
    var *= (n_obs / (n_obs - 1))[:, np.newaxis]
    return list(zip(mean, var, strict=True))


def _seurat_v3_batch_mean_var(
    adata: AnnData,
    data: np.ndarray | CSBase | DaskArray,
    df: pd.DataFrame,
    batch_info: pd.Categorical,
    *,
    aggregate_batches: bool,
) -> AnnData:
    """Per-batch means and variances as layers ``mean`` and ``var``, one obs per batch."""
    if not aggregate_batches:
        return AnnData(
            var=pd.DataFrame(index=adata.var_names),
            obs=pd.DataFrame(
                index=np.array(["one"]), data={"__hvg_v3_batch_info__": np.array([0])}
            ),
            layers={
                "mean": df["means"].to_numpy().reshape((1, -1)),
                "var": df["variances"].to_numpy().reshape((1, -1)),
            },
        )
    adata_agg = AnnData(
        X=data,
        var=pd.DataFrame(index=adata.var_names),
        obs=pd.DataFrame(
            index=adata.obs_names, data={"__hvg_v3_batch_info__": batch_info}
        ),
    )
    aggregated_mean_var = aggregate(
        adata_agg,
        by=dim_acc("__hvg_v3_batch_info__", dim="obs"),
        func=["mean", "var"],
    )
    aggregated_mean_var.layers["mean"], aggregated_mean_var.layers["var"] = (
        materialize_as_ndarray(
            tuple(aggregated_mean_var.layers[l] for l in ["mean", "var"])
        )
    )
    return aggregated_mean_var


def _dense_vec(x: np.ndarray | CSBase) -> np.ndarray:
    """Flatten a (possibly sparse) single-row matrix to a dense vector."""
    if isinstance(x, CSBase):
        x = x.toarray()
    return x.ravel()


def _seurat_v3_norm_gene_var(
    data_batch: np.ndarray | CSBase | DaskArray,
    mean: np.ndarray,
    var: np.ndarray,
    *,
    span: float,
    loess: _Loess,
) -> np.ndarray | DaskArray:
    """Variance of the standardized and clipped counts of one batch, per gene."""
    reg_std = _seurat_v3_reg_std(mean, var, span=span, loess=loess)

    # clip large values as in Seurat
    n_obs = data_batch.shape[0]
    clip_val = reg_std * np.sqrt(n_obs) + mean
    squared_batch_counts_sum, batch_counts_sum = clip_square_sum(data_batch, clip_val)

    return _seurat_v3_norm_gene_var_from_sums(
        n_obs, mean, reg_std, squared_batch_counts_sum, batch_counts_sum
    )


def _seurat_v3_norm_gene_vars_csr(
    data: CSRBase,
    batch_codes: NDArray[np.integer],
    mean_vars: list[tuple[np.ndarray, np.ndarray]],
    *,
    span: float,
    loess: _Loess,
) -> tuple[list[np.ndarray] | None, bool]:
    """Like :func:`_seurat_v3_norm_gene_var` for all batches, in one pass over `data`.

    Also returns whether all values are non-negative integers, like
    :func:`~scanpy._utils.check_nonnegative_integers`.
    Returns `None` (and `False`) if the column indices of a row are not sorted.
    """
    # python ints, as `data_batch.shape[0]` in the per-batch path (same dtype promotion)
    n_obs = np.bincount(batch_codes, minlength=len(mean_vars)).tolist()
    reg_stds = [
        _seurat_v3_reg_std(mean, var, span=span, loess=loess) for mean, var in mean_vars
    ]
    # clip large values as in Seurat
    clip_val = np.stack([
        reg_std * np.sqrt(n) + mean
        for n, reg_std, (mean, _) in zip(n_obs, reg_stds, mean_vars, strict=True)
    ])
    squared_sums, sums, sorted_indices, counts = _sum_and_sum_squares_clipped_by_batch(
        data.indptr,
        data.indices,
        data.data,
        batch_codes,
        clip_val,
        n_blocks=numba.get_num_threads(),
    )
    if not sorted_indices:
        return None, False
    return [
        _seurat_v3_norm_gene_var_from_sums(n, mean, reg_std, squared_sum, s)
        for n, reg_std, (mean, _), squared_sum, s in zip(
            n_obs, reg_stds, mean_vars, squared_sums, sums, strict=True
        )
    ], counts


@njit
def _sum_and_sum_squares_clipped_by_batch(
    indptr: NDArray[np.integer],
    indices: NDArray[np.integer],
    data: NDArray[np.floating],
    batch_codes: NDArray[np.integer],
    clip_val: NDArray[np.float64],
    *,
    n_blocks: int,
) -> tuple[NDArray[np.float64], NDArray[np.float64], bool, bool]:
    """Clipped sums per batch and gene, adding up each sum in row order.

    Threads split the genes, so every sum adds the same values in the same order
    as :func:`_sum_and_sum_squares_clipped` on that batch alone.
    This needs sorted column indices in each row. The threads check that as they go:
    each one’s entries must be ascending and start after the entry before them,
    and together they must cover all entries. The third return value is `False` if not.
    The fourth is whether all values are non-negative integers (sign bit unset,
    finite, integral), valid only if the third is `True`.
    """
    n_batches, n_cols = clip_val.shape
    squared_sums = np.zeros((n_batches, n_cols), dtype=np.float64)
    sums = np.zeros((n_batches, n_cols), dtype=np.float64)
    unsorted = np.zeros(n_blocks, dtype=np.bool)
    non_counts = np.zeros(n_blocks, dtype=np.bool)
    n_seen = np.zeros(n_blocks, dtype=np.int64)
    for block in numba.prange(n_blocks):
        start = block * n_cols // n_blocks
        stop = (block + 1) * n_cols // n_blocks
        seen = 0
        for row in range(indptr.shape[0] - 1):
            b = batch_codes[row]
            lo, hi = indptr[row], indptr[row + 1]
            first = lo
            if start > 0:
                first += np.searchsorted(indices[lo:hi], start)
                if first > lo and indices[first - 1] >= start:
                    unsorted[block] = True
            prev = start
            for i in range(first, hi):
                col = indices[i]
                if col >= stop:
                    break
                if col < prev:
                    unsorted[block] = True
                    break
                prev = col
                value = np.float64(data[i])
                if (
                    np.signbit(value)
                    or not np.isfinite(value)
                    or value != np.floor(value)
                ):
                    non_counts[block] = True
                element = min(value, clip_val[b, col])
                squared_sums[b, col] += element**2
                sums[b, col] += element
                seen += 1
        n_seen[block] = seen
    is_sorted = not unsorted.any() and n_seen.sum() == indptr[-1] - indptr[0]
    return squared_sums, sums, is_sorted, not non_counts.any()


@njit
def _mean_var_by_batch_csr(
    indptr: NDArray[np.integer],
    indices: NDArray[np.integer],
    data: NDArray[np.number],
    batch_codes: NDArray[np.integer],
    n_obs: NDArray[np.int64],
    *,
    n_cols: int,
    n_blocks: int,
    n_partials: int,
) -> tuple[
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    bool,
]:
    """Sum up the means and variances of all cells and of each batch in one pass.

    Threads split the genes and go through the rows in order.
    For all cells, row `r` goes into partial sum `r % n_partials`,
    as in `fast_array_utils`’ CSR kernel with `n_partials` threads.
    For each batch, a Welford accumulator per gene takes the nonzeros in row order
    and is then merged with the implicit zeros, as in :func:`scanpy.get._kernels.mean_var_csr`.
    Needs sorted column indices, checked as in :func:`_sum_and_sum_squares_clipped_by_batch`;
    the last return value is `False` if not.
    """
    n_rows = indptr.shape[0] - 1
    n_batches = n_obs.shape[0]
    sums = np.zeros((n_partials, n_cols))
    squared_sums = np.zeros((n_partials, n_cols))
    mean = np.zeros((n_batches, n_cols), dtype=np.float64)
    var = np.zeros((n_batches, n_cols), dtype=np.float64)
    unsorted = np.zeros(n_blocks, dtype=np.bool)
    n_seen = np.zeros(n_blocks, dtype=np.int64)
    for block in numba.prange(n_blocks):
        start = block * n_cols // n_blocks
        stop = (block + 1) * n_cols // n_blocks
        n_nonzero = np.zeros((n_batches, stop - start), dtype=np.int64)
        seen = 0
        for row in range(n_rows):
            b = batch_codes[row]
            partial = row % n_partials
            lo, hi = indptr[row], indptr[row + 1]
            first = lo
            if start > 0:
                first += np.searchsorted(indices[lo:hi], start)
                if first > lo and indices[first - 1] >= start:
                    unsorted[block] = True
            prev = start
            for i in range(first, hi):
                col = indices[i]
                if col >= stop:
                    break
                if col < prev:
                    unsorted[block] = True
                    break
                prev = col
                raw = data[i]
                sums[partial, col] += raw
                squared_sums[partial, col] += raw * raw
                value = np.float64(raw)
                n = n_nonzero[b, col - start] + 1
                n_nonzero[b, col - start] = n
                m = mean[b, col]
                delta = value - m
                m += delta / n
                mean[b, col] = m
                var[b, col] += delta * (value - m)
                seen += 1
        n_seen[block] = seen
        _merge_implicit_zeros(mean[:, start:stop], var[:, start:stop], n_nonzero, n_obs)
    is_sorted = not unsorted.any() and n_seen.sum() == indptr[-1] - indptr[0]
    return sums, squared_sums, mean, var, is_sorted


@numba.njit(cache=True)  # noqa: TID251
def _merge_implicit_zeros(
    mean: NDArray[np.float64],
    var: NDArray[np.float64],
    n_nonzero: NDArray[np.int64],
    n_obs: NDArray[np.int64],
) -> None:
    """Merge Welford accumulators of the nonzeros with the zeros, as in `mean_var_csr`."""
    for b in range(mean.shape[0]):
        n_o = n_obs[b]
        for col in range(mean.shape[1]):
            n_nz = n_nonzero[b, col]
            k = n_o - n_nz
            if k > 0 and n_nz > 0:
                mean_a = mean[b, col]
                mean[b, col] = mean_a * n_nz / n_o
                var[b, col] += mean_a * mean_a * n_nz * k / n_o
            var[b, col] /= n_o


@njit
def _mean_var_from_partials(
    sums: NDArray[np.float64], squared_sums: NDArray[np.float64], n_rows: int
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Means and variances from partial sums, as in `fast_array_utils`’ CSR kernel."""
    n_cols = sums.shape[1]
    means = np.zeros(n_cols)
    variances = np.zeros(n_cols)
    for c in numba.prange(n_cols):
        total = sums[:, c].sum()
        means[c] = total / n_rows
        variances[c] = squared_sums[:, c].sum() / n_rows - (total / n_rows) ** 2
    return means, variances


def _seurat_v3_reg_std(
    mean: np.ndarray, var: np.ndarray, *, span: float, loess: _Loess
) -> np.ndarray:
    """Predict the standard deviation of each gene from its mean with a loess fit."""
    estimat_var = np.zeros(mean.shape[0], dtype=np.float64)
    if (not_const := var > 0).any():
        y = np.log10(var[not_const])
        x = np.log10(mean[not_const])
        model = loess(x, y, span=span, degree=2)
        model.fit()
        estimat_var[not_const] = model.outputs.fitted_values
    return np.sqrt(10**estimat_var)


def _seurat_v3_norm_gene_var_from_sums(
    n_obs: int,
    mean: np.ndarray,
    reg_std: np.ndarray,
    squared_batch_counts_sum: np.ndarray,
    batch_counts_sum: np.ndarray,
) -> np.ndarray:
    return (1 / ((n_obs - 1) * np.square(reg_std))) * (
        (n_obs * np.square(mean))
        + squared_batch_counts_sum
        - 2 * batch_counts_sum * mean
    )


def _seurat_v3_ranks(
    norm_gene_vars: np.ndarray, n_top_genes: int
) -> tuple[np.ndarray, np.ndarray]:
    """Per gene, the number of batches it is among the top genes in, and its median rank over those."""
    # the inverse of the sorting permutation gives ranks, small rank means most variable
    order = np.argsort(-norm_gene_vars, axis=1)
    ranked_norm_gene_vars = np.empty_like(order)
    np.put_along_axis(
        ranked_norm_gene_vars,
        order,
        np.broadcast_to(np.arange(order.shape[1]), order.shape),
        axis=1,
    )

    # this is done in SelectIntegrationFeatures() in Seurat v3
    ranked_norm_gene_vars = ranked_norm_gene_vars.astype(np.float32)
    num_batches_high_var = np.sum(
        (ranked_norm_gene_vars < n_top_genes).astype(int), axis=0
    )
    ranked_norm_gene_vars[ranked_norm_gene_vars >= n_top_genes] = np.nan
    ma_ranked = np.ma.masked_invalid(ranked_norm_gene_vars)
    median_ranked = np.ma.median(ma_ranked, axis=0).filled(np.nan)
    return num_batches_high_var, median_ranked


def _seurat_v3_select(
    df: pd.DataFrame,
    flavor: Literal["seurat_v3", "seurat_v3_paper"],
    n_top_genes: int,
) -> NDArray[np.bool]:
    """Mask of the top genes by rank and number of batches, prioritized as ``flavor`` says."""
    if flavor == "seurat_v3":
        sort_cols = ["highly_variable_rank", "highly_variable_nbatches"]
        sort_ascending = [True, False]
    elif flavor == "seurat_v3_paper":
        sort_cols = ["highly_variable_nbatches", "highly_variable_rank"]
        sort_ascending = [False, True]
    else:
        msg = f"Did not recognize flavor {flavor}"
        raise ValueError(msg)
    sorted_index = (
        df[sort_cols]
        .reset_index(drop=True)
        .sort_values(sort_cols, ascending=sort_ascending, na_position="last")
        .index
    )
    highly_variable = np.zeros(len(df), dtype=bool)
    highly_variable[sorted_index[: int(n_top_genes)]] = True
    return highly_variable


def _write_hvg(adata: AnnData, res: pd.DataFrame, *, uns: dict[str, object]) -> None:
    """Write `highly_variable_genes` results as `.var` columns and `.uns['hvg']`."""
    adata.var[res.columns] = res
    adata.uns["hvg"] = uns


@dataclass
class _Cutoffs:
    min_disp: float
    max_disp: float
    min_mean: float
    max_mean: float

    @classmethod
    def validate(
        cls,
        *,
        n_top_genes: int | None,
        min_disp: float,
        max_disp: float,
        min_mean: float,
        max_mean: float,
    ) -> _Cutoffs | int:
        if n_top_genes is None:
            return cls(min_disp, max_disp, min_mean, max_mean)

        cutoffs = {"min_disp", "max_disp", "min_mean", "max_mean"}
        defaults = {
            p.name: p.default
            for p in signature(highly_variable_genes).parameters.values()
            if p.name in cutoffs
        }
        if {k: v for k, v in locals().items() if k in cutoffs} != defaults:
            msg = "If you pass `n_top_genes`, all cutoffs are ignored."
            warn(msg, UserWarning)
        return n_top_genes

    def in_bounds(
        self,
        mean: NDArray[np.floating] | DaskArray,
        dispersion_norm: NDArray[np.floating] | DaskArray,
    ) -> NDArray[np.bool] | DaskArray:
        return (
            (mean > self.min_mean)
            & (mean < self.max_mean)
            & (dispersion_norm > self.min_disp)
            & (dispersion_norm < self.max_disp)
        )


class HvgArgs(TypedDict):
    cutoff: _Cutoffs | int
    n_bins: int
    flavor: Literal["seurat", "cell_ranger"]


def _highly_variable_genes_single_batch(
    adata: AnnData,
    *,
    use: LayerAcc | str | None = None,
    layer: str | None = None,
    filter_unexpressed_genes: bool = False,
    **kwargs: Unpack[HvgArgs],
) -> pd.DataFrame:
    """See `highly_variable_genes`.

    Returns
    -------
    A DataFrame that contains the columns
    `highly_variable`, `means`, `dispersions`, and `dispersions_norm`.

    """
    cutoff = kwargs["cutoff"]
    flavor = kwargs["flavor"]
    n_bins = kwargs["n_bins"]

    x = _get_arr(adata, use, layer=layer)

    # Filter to genes that are expressed
    if filter_unexpressed_genes:
        with settings.override(verbosity=Verbosity.error):
            # TODO use groupby or so instead of materialize_as_ndarray
            filt, _ = materialize_as_ndarray(filter_genes(x, min_cells=1))
    else:
        filt = np.ones(x.shape[1], dtype=bool)

    n_removed = np.sum(~filt)
    if n_removed:
        x = x[:, filt].copy()

    if flavor == "seurat":
        x = _expm1(x, adata.uns.get("log1p", {}).get("base"))

    mean, var = materialize_as_ndarray(stats.mean_var(x, axis=0, correction=1))
    # now actually compute the dispersion
    # JAX arrays are immutable, so in-place assignment (mean[mean == 0] = ...)
    # fails; np.where allocates a fresh array instead
    mean = np.where(mean == 0, 1e-12, mean)  # set zero entries to a small value
    dispersion = var / mean
    if flavor == "seurat":  # logarithmized mean as in Seurat
        dispersion[dispersion == 0] = np.nan
        dispersion = np.log(dispersion)
        mean = np.log1p(mean)

    # all of the following quantities are "per-gene" here
    df = pd.DataFrame(
        dict(zip(["means", "dispersions"], (mean, dispersion), strict=True))
    )
    df["mean_bin"] = _get_mean_bins(df["means"], flavor, n_bins)
    disp_stats = _get_disp_stats(df, flavor)

    # actually do the normalization
    df["dispersions_norm"] = (df["dispersions"] - disp_stats["avg"]) / disp_stats["dev"]
    df["highly_variable"] = _subset_genes(
        adata[:, filt],
        mean=mean,
        dispersion_norm=df["dispersions_norm"].to_numpy(),
        cutoff=cutoff,
    )

    df.index = adata[:, filt].var_names

    if n_removed > 0:
        # Add 0 values for genes that were filtered out
        missing_hvg = pd.DataFrame(
            np.zeros((n_removed, len(df.columns))),
            columns=df.columns,
        )
        missing_hvg["highly_variable"] = missing_hvg["highly_variable"].astype(bool)
        missing_hvg.index = adata.var_names[~filt]
        # restore the original gene order by position: var_names may be duplicated
        order = np.argsort(np.r_[np.flatnonzero(filt), np.flatnonzero(~filt)])
        df = pd.concat([df, missing_hvg]).iloc[order]

    return df


def _expm1(
    x: np.ndarray | CSBase | DaskArray | HasArrayNamespace, base: float | None
) -> np.ndarray | CSBase | DaskArray | HasArrayNamespace:
    """Undo `log1p` (with `base`) without modifying `x`.

    A sparse result shares `indices` and `indptr` with `x`: don’t change its structure.
    """
    if isinstance(x, CSBase):
        # a new object: scipy checks the index arrays, and `x`’s cached canonical flag may be stale
        y = type(x)((x.data, x.indices, x.indptr), shape=x.shape)
        if y.has_canonical_format:
            # expm1(0) = 0, so only the stored values change
            data = y.data
            if base is not None:
                # same rounding as `x *= np.log(base)`
                data = np.multiply(
                    data, np.log(base), out=np.empty_like(data), casting="same_kind"
                )
            y.data = np.expm1(data, out=None if base is None else data)
            return y

    x = x.copy()
    if base is not None:
        x *= np.log(base)
    # use out if possible. only possible since we copy the data matrix
    if isinstance(x, np.ndarray):
        return np.expm1(x, out=x)
    if isinstance(x, HasArrayNamespace):
        return array_namespace(x).expm1(x)
    return np.expm1(x)


def _get_mean_bins(
    means: pd.Series, flavor: Literal["seurat", "cell_ranger"], n_bins: int
) -> pd.Series:
    if flavor == "seurat":
        bins = n_bins
    elif flavor == "cell_ranger":
        bins = np.r_[-np.inf, np.percentile(means, np.arange(10, 105, 5)), np.inf]
    else:
        msg = '`flavor` needs to be "seurat" or "cell_ranger"'
        raise ValueError(msg)

    rv = pd.cut(means, bins=bins)
    # pandas converts Categoricals of Interval to string anyway: https://github.com/pandas-dev/pandas/issues/61928
    # As long as it does, doing it manually is more efficient
    return rv.cat.set_categories(rv.cat.categories.astype("string"), rename=True)


def _get_disp_stats(
    df: pd.DataFrame, flavor: Literal["seurat", "cell_ranger"]
) -> pd.DataFrame:
    disp_grouped = df.groupby("mean_bin", observed=True)["dispersions"]
    if flavor == "seurat":
        disp_bin_stats = disp_grouped.agg(avg="mean", dev="std")
        _postprocess_dispersions_seurat(disp_bin_stats, df["mean_bin"])
    elif flavor == "cell_ranger":
        disp_bin_stats = disp_grouped.agg(avg="median", dev=_mad)
    else:
        msg = '`flavor` needs to be "seurat" or "cell_ranger"'
        raise ValueError(msg)
    return disp_bin_stats.loc[df["mean_bin"]].set_index(df.index)


def _postprocess_dispersions_seurat(
    disp_bin_stats: pd.DataFrame, mean_bin: pd.Series
) -> None:
    # retrieve those genes that have nan std, these are the ones where
    # only a single gene fell in the bin and implicitly set them to have
    # a normalized disperion of 1
    one_gene_per_bin = disp_bin_stats["dev"].isna()
    gen_indices = np.flatnonzero(one_gene_per_bin.loc[mean_bin])
    if len(gen_indices) == 0:
        return
    logg.debug(
        f"Gene indices {gen_indices} fell into a single bin: their "
        "normalized dispersion was set to 1.\n    "
        "Decreasing `n_bins` will likely avoid this effect."
    )
    disp_bin_stats.loc[one_gene_per_bin, "dev"] = disp_bin_stats.loc[
        one_gene_per_bin, "avg"
    ]
    disp_bin_stats.loc[one_gene_per_bin, "avg"] = 0


def _mad(a):
    from statsmodels.robust import mad

    with warnings.catch_warnings():
        # MAD calculation raises the warning: "Mean of empty slice"
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return mad(a)


def _subset_genes(
    adata: AnnData,
    *,
    mean: NDArray[np.float64] | DaskArray,
    dispersion_norm: NDArray[np.float64] | DaskArray,
    cutoff: _Cutoffs | int,
) -> NDArray[np.bool] | DaskArray:
    """Get boolean mask of genes with normalized dispersion in bounds."""
    if isinstance(cutoff, _Cutoffs):
        dispersion_norm = np.nan_to_num(dispersion_norm)  # similar to Seurat
        return cutoff.in_bounds(mean, dispersion_norm)
    n_top_genes = cutoff
    del cutoff

    if n_top_genes > adata.n_vars:
        logg.info("`n_top_genes` > `adata.n_var`, returning all genes.")
        n_top_genes = adata.n_vars
    disp_cut_off = _nth_highest(dispersion_norm, n_top_genes)
    logg.debug(
        f"the {n_top_genes} top genes correspond to a "
        f"normalized dispersion cutoff of {disp_cut_off}"
    )
    return np.nan_to_num(dispersion_norm, nan=-np.inf, posinf=np.inf) >= disp_cut_off


def _nth_highest(x: NDArray[np.float64] | DaskArray, n: int) -> float | DaskArray:
    x = x[~np.isnan(x)]
    if n > x.size:
        msg = (
            f"`n_top_genes` (={n}) > number of normalized dispersions (={x.size}), "
            "returning all genes with normalized dispersions."
        )
        warn(msg, UserWarning)
        n = x.size
    if isinstance(x, DaskArray):
        return x.topk(n)[-1]
    # interestingly, np.argpartition is slightly slower
    x[::-1].sort()
    return x[n - 1]


def _per_batch_func[R, **P](
    func: Callable[Concatenate[AnnData, P], R],
    adata: AnnData,
    batch_mask: pd.Series[bool],
    *args: P.args,
    **kwargs: P.kwargs,
) -> R:
    return func(adata[batch_mask].copy(), *args, **kwargs)


def _highly_variable_genes_batched(
    adata: AnnData,
    batch_key: AdRef | str,
    *,
    use: LayerAcc | str | None,
    layer: str | None,
    **kwargs: Unpack[HvgArgs],
) -> pd.DataFrame:
    cutoff = kwargs["cutoff"]
    sanitize_anndata(adata)
    batch_info = pd.Categorical(_get_vec(adata, batch_key, dim="obs", compat=True))
    x = _get_arr(adata, use, layer=layer)

    func = _per_batch_func
    if is_dask := isinstance(x, DaskArray):
        from dask import delayed

        func = delayed(_per_batch_func)

    dfs = (
        func(
            _highly_variable_genes_single_batch,
            adata=adata,
            batch_mask=np.asarray(batch_info == batch),
            use=use,
            layer=layer,
            filter_unexpressed_genes=True,
            **kwargs,
        )
        for batch in batch_info.categories
    )

    if is_dask:
        from dask import compute

        dfs = (compute(df)[0] for df in dfs)

    # group by gene position, not name: var_names may be duplicated
    df = pd.concat((batch_df.reset_index(drop=True) for batch_df in dfs), axis=0)

    df["highly_variable"] = df["highly_variable"].astype(int)
    df = df.groupby(level=0).agg(
        dict(
            means="mean",
            dispersions="mean",
            dispersions_norm="mean",
            highly_variable="sum",
        )
    )
    df["highly_variable_nbatches"] = df["highly_variable"]
    df["highly_variable_intersection"] = df["highly_variable_nbatches"] == len(
        batch_info.categories
    )

    if isinstance(cutoff, int):
        # sort genes by how often they selected as hvg within each batch and
        # break ties with normalized dispersion across batches

        df = df.sort_values(
            ["highly_variable_nbatches", "dispersions_norm"],
            ascending=False,
            na_position="last",
        )
        df["highly_variable"] = np.arange(df.shape[0]) < cutoff
        df = df.sort_index()
    else:
        df["dispersions_norm"] = df["dispersions_norm"].fillna(0)  # similar to Seurat
        df["highly_variable"] = cutoff.in_bounds(df["means"], df["dispersions_norm"])

    df.index = adata.var_names
    return df


@_doc_params(
    use=doc_use(
        "Which matrix to use for expression values.",
        legacy=("layer",),
        layers_only=True,
    ),
    out=doc_out_key(
        "the metrics",
        default="the `.var` columns and `.uns['hvg']` listed below",
    ),
)
@deprecated_arg("layer", Deprecation("1.13.0", "Use `use` instead."))
@deprecated_arg(
    "inplace", Deprecation("1.13.0", "Use `out=True` instead of `inplace=False`.")
)
@deprecated_arg("batch_key", DEPR_BATCH_KEY)
def highly_variable_genes(  # noqa: PLR0913
    adata: AnnData,
    *,
    use: LayerAcc | str | None = None,
    layer: str | None = None,
    n_top_genes: int | None = None,
    min_disp: float = 0.5,
    max_disp: float = np.inf,
    min_mean: float = 0.0125,
    max_mean: float = 3,
    span: float = 0.3,
    n_bins: int = 20,
    flavor: HVGFlavor | Default = Default(preset=("highly_variable_genes", "flavor")),
    subset: bool = False,
    batch: AdRef | str | None = None,
    filter_unexpressed_genes: bool | None = None,
    check_values: bool = True,
    out: bool = False,
    # deprecated
    inplace: bool = True,
    batch_key: str | None = None,
) -> pd.DataFrame | None:
    """Annotate highly variable genes :cite:p:`Satija2015,Zheng2017,Stuart2019`.

    Expects logarithmized data, except when `flavor='seurat_v3'`/`'seurat_v3_paper'`, in which count
    data is expected.

    Depending on `flavor`, this reproduces the R-implementations of Seurat
    :cite:p:`Satija2015`, Cell Ranger :cite:p:`Zheng2017`, and Seurat v3 :cite:p:`Stuart2019`.

    `'seurat_v3'`/`'seurat_v3_paper'` requires `scikit-misc` package. If you plan to use this flavor, consider
    installing `scanpy` with this optional dependency: `scanpy[skmisc]`.

    For the dispersion-based methods (`flavor='seurat'` :cite:t:`Satija2015` and
    `flavor='cell_ranger'` :cite:t:`Zheng2017`), the normalized dispersion is obtained
    by scaling with the mean and standard deviation of the dispersions for genes
    falling into a given bin for mean expression of genes. This means that for each
    bin of mean expression, highly variable genes are selected.

    For `flavor='seurat_v3'`/`'seurat_v3_paper'` :cite:p:`Stuart2019`, a normalized variance for each gene
    is computed. First, the data are standardized (i.e., z-score normalization
    per feature) with a regularized standard deviation. Next, the normalized variance
    is computed as the variance of each gene after the transformation. Genes are ranked
    by the normalized variance.
    Only if `batch` is not `None`, the two flavors differ: For `flavor='seurat_v3'`, genes are first sorted by the median (across batches) rank, with ties broken by the number of batches a gene is a HVG.
    For `flavor='seurat_v3_paper'`, genes are first sorted by the number of batches a gene is a HVG, with ties broken by the median (across batches) rank.

    The following may help when comparing to Seurat's naming:
    If `batch=None` and `flavor='seurat'`, this mimics Seurat's `FindVariableFeatures(…, method='mean.var.plot')`.
    If `batch=None` and `flavor='seurat_v3'`/`flavor='seurat_v3_paper'`, this mimics Seurat's `FindVariableFeatures(..., method='vst')`.
    If `batch` is not `None` and `flavor='seurat_v3_paper'`, this mimics Seurat's `SelectIntegrationFeatures`.

    See also `scanpy.experimental.pp._highly_variable_genes` for additional flavors
    (e.g. Pearson residuals).

    .. array-support:: pp.highly_variable_genes

    Parameters
    ----------
    adata
        The annotated data matrix of shape `n_obs` × `n_vars`. Rows correspond
        to cells and columns to genes.
    {use}
    n_top_genes
        Number of highly-variable genes to keep. Mandatory if `flavor='seurat_v3'`.
    min_mean
        If `n_top_genes` unequals `None`, this and all other cutoffs for the means and the
        normalized dispersions are ignored. Ignored if `flavor='seurat_v3'`.
    max_mean
        If `n_top_genes` unequals `None`, this and all other cutoffs for the means and the
        normalized dispersions are ignored. Ignored if `flavor='seurat_v3'`.
    min_disp
        If `n_top_genes` unequals `None`, this and all other cutoffs for the means and the
        normalized dispersions are ignored. Ignored if `flavor='seurat_v3'`.
    max_disp
        If `n_top_genes` unequals `None`, this and all other cutoffs for the means and the
        normalized dispersions are ignored. Ignored if `flavor='seurat_v3'`.
    span
        The fraction of the data (cells) used when estimating the variance in the loess
        model fit if `flavor='seurat_v3'`.
    n_bins
        Number of bins for binning the mean gene expression. Normalization is
        done with respect to each bin. If just a single gene falls into a bin,
        the normalized dispersion is artificially set to 1. You'll be informed
        about this if you set `settings.verbosity = 4`.
    flavor
        Choose the flavor for identifying highly variable genes
        (default depends on :attr:`scanpy.settings.preset` property :attr:`~scanpy.Preset.highly_variable_genes`).
        For the dispersion based methods in their default workflows,
        `'seurat'` passes the cutoffs whereas `'cell_ranger'` passes `n_top_genes`.
    subset
        Inplace subset to highly-variable genes if `True` otherwise merely indicate
        highly variable genes.
    batch
        If specified (e.g. `A.obs['batch']`),
        highly-variable genes are selected within each batch separately and merged.
        This simple process avoids the selection of batch-specific genes and acts as a
        lightweight batch correction method. For all flavors, except `seurat_v3`, genes are first sorted
        by how many batches they are a HVG. For dispersion-based flavors ties are broken
        by normalized dispersion. For `flavor = 'seurat_v3_paper'`, ties are broken by the median
        (across batches) rank based on within-batch normalized variance.
    filter_unexpressed_genes
        If `True`, remove genes that are not expressed in at least one cell from highly variable genes computation (does NOT remove the gene in-place).
        Disabled by default and ignored if `batch` is set, since filtering always enabled for batch-aware mode.
    check_values
        Check if counts in selected layer are integers. A Warning is returned if set to True.
        Only used if `flavor='seurat_v3'`/`'seurat_v3_paper'`.
    {out}
    inplace
        Whether to place calculated metrics in `.var` or return them.
    batch_key
        The name of a `.obs` column, i.e. `batch_key='b'` is `batch=A.obs['b']`.

    Returns
    -------
    Returns a :class:`pandas.DataFrame` with calculated metrics if `out=True`, else `None`.
    Otherwise sets the following fields:

    `adata.var['highly_variable']` : :class:`pandas.Series` (dtype `bool`)
        boolean indicator of highly-variable genes
    `adata.var['means']` : :class:`pandas.Series` (dtype `float`)
        means per gene
    `adata.var['dispersions']` : :class:`pandas.Series` (dtype `float`)
        For dispersion-based flavors, dispersions per gene
    `adata.var['dispersions_norm']` : :class:`pandas.Series` (dtype `float`)
        For dispersion-based flavors, normalized dispersions per gene
    `adata.var['variances']` : :class:`pandas.Series` (dtype `float`)
        For `flavor='seurat_v3'`/`'seurat_v3_paper'`, variance per gene
    `adata.var['variances_norm']` : :class:`pandas.Series` (dtype `float`)
        For `flavor='seurat_v3'`/`'seurat_v3_paper'`, normalized variance per gene, averaged in
        the case of multiple batches
    `adata.var['highly_variable_rank']` : :class:`pandas.Series` (dtype `float`)
        For `flavor='seurat_v3'`/`'seurat_v3_paper'`, rank of the gene according to normalized
        variance, in case of multiple batches description above
    `adata.var['highly_variable_nbatches']` : :class:`pandas.Series` (dtype `int`)
        If `batch` is given, this denotes in how many batches genes are detected as HVG
    `adata.var['highly_variable_intersection']` : :class:`pandas.Series` (dtype `bool`)
        If `batch` is given, this denotes the genes that are highly variable in all batches
    `adata.uns['hvg']` : :class:`dict`
        Dictionary with a `'flavor'` entry recording the `flavor` used.
        :func:`scanpy.pl.highly_variable_genes` reads it to decide whether to plot
        dispersions or variances

    """
    if isinstance(flavor, Default):
        from .. import settings

        flavor = settings.preset.highly_variable_genes.flavor

    out = _legacy_out(out, "inplace", None if inplace else True)
    batch = _ref_arg(batch, batch_key, name="batch", legacy_name="batch_key")
    start = logg.info("extracting highly variable genes")
    use = _resolve_layer(use)

    if not isinstance(adata, AnnData):
        msg = (
            "`pp.highly_variable_genes` expects an `AnnData` argument, "
            "pass `out=True` if you want to return a `pd.DataFrame`."
        )
        raise ValueError(msg)

    if flavor in {"seurat_v3", "seurat_v3_paper"}:
        if n_top_genes is None:
            sig = signature(_highly_variable_genes_seurat_v3)
            n_top_genes = cast("int", sig.parameters["n_top_genes"].default)
        return _highly_variable_genes_seurat_v3(
            adata,
            flavor=flavor,
            use=use,
            layer=layer,
            n_top_genes=n_top_genes,
            batch_key=batch,
            check_values=check_values,
            span=span,
            subset=subset,
            out=out,
        )

    cutoff = _Cutoffs.validate(
        n_top_genes=n_top_genes,
        min_disp=min_disp,
        max_disp=max_disp,
        min_mean=min_mean,
        max_mean=max_mean,
    )
    del min_disp, max_disp, min_mean, max_mean, n_top_genes

    if batch is None:
        df = _highly_variable_genes_single_batch(
            adata,
            use=use,
            layer=layer,
            cutoff=cutoff,
            n_bins=n_bins,
            flavor=flavor,
            filter_unexpressed_genes=filter_unexpressed_genes or False,
        )
    else:
        if filter_unexpressed_genes is False:
            msg = f"filter_unexpressed_genes is set to False, but will ignored for batch-aware {flavor=!r} HVG computation"
            warn(msg, UserWarning)
        # filter_unexpressed_genes will not get passed to _highly_variable_genes_batched since it's always True for that function
        df = _highly_variable_genes_batched(
            adata,
            batch,
            use=use,
            layer=layer,
            cutoff=cutoff,
            n_bins=n_bins,
            flavor=flavor,
        )

    logg.info("    finished", time=start)

    if out is True:
        if subset:
            df = df.loc[df["highly_variable"]]

        return df

    cols = ["highly_variable", "means", "dispersions"]
    if batch is not None:
        cols += ["highly_variable_nbatches", "highly_variable_intersection"]
    res = (
        df[cols]
        .assign(dispersions_norm=df["dispersions_norm"].astype(np.float32))
        .reindex(adata.var_names)
    )
    _write_hvg(adata, res, uns={"flavor": flavor})
    logg.hint(
        "added\n"
        "    'highly_variable', boolean vector (adata.var)\n"
        "    'means', float vector (adata.var)\n"
        "    'dispersions', float vector (adata.var)\n"
        "    'dispersions_norm', float vector (adata.var)"
    )
    if subset:
        adata._inplace_subset_var(df["highly_variable"])
