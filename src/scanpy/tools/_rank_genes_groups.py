"""Rank genes according to differential expression."""

from __future__ import annotations

from typing import TYPE_CHECKING, NamedTuple

import numba
import numpy as np
import pandas as pd
from anndata import AnnData
from fast_array_utils.numba import njit
from fast_array_utils.types import HasArrayNamespace
from scipy import sparse
from scverse_misc import Deprecation, deprecated_arg

from .. import _utils
from .. import logging as logg
from .._compat import CSBase, CSRBase, DaskArray, warn
from .._docs import (
    DEPR_RAW,
    doc_mask,
    doc_out_key,
    doc_use,
)
from .._settings import Default, Preset, settings
from .._settings.presets import DETest
from .._utils import (
    _doc_params,
    _numba_thread_limit,
    check_nonnegative_integers,
    check_use_raw,
    dim_acc,
    get_literal_vals,
    raise_not_implemented_error_if_backed_type,
)
from ..get import aggregate
from ..get._aggregated import _chan_combine
from ..get._out import _out_key, deprecated_copy
from ..get._uns import _use_to_uns
from ..get._use import (
    _check_mask,
    _get_arr,
    _mask_arg,
    _obs_col,
    _resolve_layer,
)

if TYPE_CHECKING:
    from collections.abc import Callable, Generator, Iterable
    from typing import Any, Literal

    from anndata import Raw
    from numpy.typing import NDArray

    from ..get._types import AdRef, LayerAcc, Mask


type _CorrMethod = Literal["benjamini-hochberg", "bonferroni"]
type _TestResult = tuple[int, NDArray[np.floating], NDArray[np.floating] | None]

_CONST_MAX_SIZE: int = 10_000_000


def _select_top_n(scores: NDArray, n_top: int):
    n_from = scores.shape[0]
    reference_indices = np.arange(n_from, dtype=int)
    partition = np.argpartition(scores, -n_top)[-n_top:]
    partial_indices = np.argsort(scores[partition])[::-1]
    global_indices = reference_indices[partition][partial_indices]

    return global_indices


def _illico_results_to_iter(
    illico_df: pd.DataFrame,
    groups_order: NDArray,
    ireference: int | None,
) -> Generator[_TestResult]:
    """Yield per-group ``(index, z, p)`` from illico's long-form output.

    illico's frame is group-major with features in ``var`` order, so its
    ``z_score``/``p_value`` columns reshape directly to ``(n_present_groups, n_genes)``.
    """
    reference = None if ireference is None else groups_order[ireference]
    group_names = illico_df.index.get_level_values("pert").unique()
    zscores = illico_df["z_score"].to_numpy().reshape(len(group_names), -1)
    pvals = illico_df["p_value"].to_numpy().reshape(len(group_names), -1)
    group_index = {name: i for i, name in enumerate(groups_order)}
    return (
        (group_index[name], zscores[row], pvals[row])
        for row, name in enumerate(group_names)
        if name != reference
    )


@njit
def rankdata(data: NDArray[np.number]) -> NDArray[np.float64]:
    """Parallelized version of scipy.stats.rankdata."""
    ranked = np.empty(data.shape, dtype=np.float64)
    for j in numba.prange(data.shape[1]):
        arr = np.ravel(data[:, j])
        sorter = np.argsort(arr)

        arr = arr[sorter]
        obs = np.concatenate((np.array([True]), arr[1:] != arr[:-1]))

        dense = np.empty(obs.size, dtype=np.int64)
        dense[sorter] = obs.cumsum()

        # cumulative counts of each unique value
        count = np.concatenate((np.flatnonzero(obs), np.array([len(obs)])))
        ranked[:, j] = 0.5 * (count[dense] + count[dense - 1] + 1)

    return ranked


@njit
def _tiecorrect(rankvals: NDArray[np.number]) -> NDArray[np.float64]:
    """Parallelized version of scipy.stats.tiecorrect."""
    tc = np.ones(rankvals.shape[1], dtype=np.float64)
    for j in numba.prange(rankvals.shape[1]):
        arr = np.sort(np.ravel(rankvals[:, j]))
        idx = np.flatnonzero(
            np.concatenate((np.array([True]), arr[1:] != arr[:-1], np.array([True])))
        )
        cnt = np.diff(idx).astype(np.float64)

        size = np.float64(arr.size)
        if size >= 2:
            tc[j] = 1.0 - (cnt**3 - cnt).sum() / (size**3 - size)

    return tc


def _has_zero(data: NDArray[np.number]) -> bool:
    """Whether ``data`` contains a zero (scanning in parallel and stopping early)."""
    if data.size == 0:
        return False
    if (
        not data.dtype.isnative
        or data.dtype.kind not in "iuf"
        or data.itemsize not in (4, 8)
    ):
        return bool((data == 0).any())  # dtypes outside numba’s fast kernels
    n_blocks = min(numba.get_num_threads(), data.size)
    return _has_zero_kernel(data, n_blocks=n_blocks)


@njit
def _has_zero_kernel(data: NDArray[np.number], *, n_blocks: int) -> bool:
    found = np.zeros(n_blocks, dtype=np.bool)
    size = data.shape[0]
    for block in numba.prange(n_blocks):
        for i in range(block * size // n_blocks, (block + 1) * size // n_blocks):
            if data[i] == 0:
                found[block] = True
                break
    return found.any()


class _RankSums(NamedTuple):
    """Output of :func:`_rank_sums_vs_rest`.

    The groups are the selected groups, then a last one for the cells in none of them.
    """

    rank_sums: NDArray[np.float64]
    """Rank sum per selected group and gene."""
    value_sums: NDArray[np.float64] | None
    """Sum of ``value_func`` of the stored values per group and gene, in row order."""
    nnz: NDArray[np.int64]
    """Number of nonzero values (after ``value_func``) per group and gene."""
    codes: NDArray[np.integer]
    """Each cell’s group."""
    group_sizes: NDArray[np.int64]
    """Number of cells per group."""


def _rank_sums_vs_rest(
    x: NDArray[np.number] | CSBase,
    groups_masks_obs: NDArray[np.bool],
    *,
    value_func: Callable[[NDArray], NDArray] | None = None,
) -> _RankSums | None:
    """Sum of each gene’s ranks over all cells, per group, for CSR ``x``.

    Gives the same sums as ranking dense chunks with :func:`rankdata`: ranks are
    half-integers, so their float64 sums are exact in any order (below 2**52,
    i.e. up to about 9e7 cells).
    With ``value_func``, the same pass also sums ``value_func`` of the stored values per group,
    adding them in row order like :func:`scanpy.get.aggregate`.
    Returns `None` for input it doesn’t handle (not CSR, other dtypes,
    duplicate entries, NaN or overlapping groups), which then takes the dense-chunk path.
    """
    if not isinstance(x, CSRBase) or 0 in x.shape:
        return None
    data = x.data
    if data.dtype.kind in "biu" and data.dtype.itemsize <= 4:
        data = data.astype(np.float64)
    elif data.dtype not in (np.float32, np.float64):
        return None

    n_cells, n_genes = x.shape
    n_groups = groups_masks_obs.shape[0]
    # each cell’s group, or `n_groups` for cells in no selected group
    codes = np.full(n_cells, n_groups, dtype=np.min_scalar_type(n_groups))
    for group, mask in enumerate(groups_masks_obs):
        codes[mask] = group
    group_sizes = np.bincount(codes, minlength=n_groups + 1)
    if (group_sizes[:n_groups] != groups_masks_obs.sum(axis=1)).any():
        return None  # overlapping masks (possible via `adata.uns[f"{groupby}_masks"]`)

    n_threads = numba.get_num_threads()
    # row chunks with about the same number of entries
    bounds = np.searchsorted(x.indptr, np.linspace(0, x.nnz, n_threads + 1))
    bounds[0], bounds[-1] = 0, n_cells
    colptr, offsets, no_duplicates = _csr_transpose_offsets(
        x.indptr, x.indices, n_genes, bounds.astype(np.int64)
    )
    if not no_duplicates:
        return None
    values = np.empty(colptr[-1], dtype=data.dtype)
    value_groups = np.empty(colptr[-1], dtype=codes.dtype)
    _csr_transpose(
        x.indptr,
        x.indices,
        data,
        codes=codes,
        bounds=bounds,
        offsets=offsets,
        values=values,
        value_groups=value_groups,
    )
    # largest genes first, so threads get similar work
    order = np.argsort(-np.diff(colptr), kind="stable")
    uint = np.uint32 if values.dtype == np.float32 else np.uint64
    rank_sums, value_sums, nnz, no_nan = _rank_sums_by_group(
        colptr,
        values.view(uint),
        value_groups,
        values if value_func is None else value_func(values),
        group_sizes,
        order=order,
        n_blocks=min(n_threads, n_genes),
    )
    if not no_nan:
        return None
    return _RankSums(
        rank_sums[:n_groups],
        None if value_func is None else value_sums,
        nnz,
        codes,
        group_sizes,
    )


@njit
def _csr_transpose_offsets(
    indptr: NDArray[np.integer],
    indices: NDArray[np.integer],
    n_cols: int,
    bounds: NDArray[np.int64],
) -> tuple[NDArray[np.int64], NDArray[np.int64], bool]:
    """Column pointers of the transpose, and where each row chunk starts in each column.

    The third return value is `False` if a row has a column more than once.
    """
    n_chunks = bounds.shape[0] - 1
    offsets = np.zeros((n_chunks, n_cols), dtype=np.int64)
    duplicate = np.zeros(n_chunks, dtype=np.bool)
    for chunk in numba.prange(n_chunks):
        last_row = np.full(n_cols, -1, dtype=np.int64)
        for row in range(bounds[chunk], bounds[chunk + 1]):
            for i in range(indptr[row], indptr[row + 1]):
                col = indices[i]
                if last_row[col] == row:
                    duplicate[chunk] = True
                last_row[col] = row
                offsets[chunk, col] += 1
    colptr = np.zeros(n_cols + 1, dtype=np.int64)
    for chunk in range(n_chunks):
        colptr[1:] += offsets[chunk]
    colptr = np.cumsum(colptr)
    pos = colptr[:-1].copy()
    for chunk in range(n_chunks):
        for col in range(n_cols):
            count = offsets[chunk, col]
            offsets[chunk, col] = pos[col]
            pos[col] += count
    return colptr, offsets, not duplicate.any()


@njit
def _csr_transpose(
    indptr: NDArray[np.integer],
    indices: NDArray[np.integer],
    data: NDArray[np.floating],
    *,
    codes: NDArray[np.integer],
    bounds: NDArray[np.int64],
    offsets: NDArray[np.int64],
    values: NDArray[np.floating],
    value_groups: NDArray[np.integer],
) -> None:
    """Write each column’s values and the groups of their rows, in row order (counting sort)."""
    for chunk in numba.prange(bounds.shape[0] - 1):
        for row in range(bounds[chunk], bounds[chunk + 1]):
            group = codes[row]
            for i in range(indptr[row], indptr[row + 1]):
                col = indices[i]
                pos = offsets[chunk, col]
                values[pos] = data[i]
                value_groups[pos] = group
                offsets[chunk, col] = pos + 1


@njit
def _rank_sums_by_group(
    colptr: NDArray[np.int64],
    bits: NDArray[np.unsignedinteger],
    value_groups: NDArray[np.integer],
    sum_values: NDArray[np.floating],
    group_sizes: NDArray[np.int64],
    *,
    order: NDArray[np.intp],
    n_blocks: int,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.int64], bool]:
    """Per column, rank all cells (implicit zeros included) and sum the ranks per group.

    ``bits`` are the stored floats viewed as unsigned integers.
    Also sums ``sum_values`` per group (in row order) and counts its nonzero values per group.
    Each thread takes every ``n_blocks``-th column of ``order``.
    The last return value is `False` if there is a NaN.
    """
    n_groups = group_sizes.shape[0]
    n_cols = colptr.shape[0] - 1
    rank_sums = np.zeros((n_groups, n_cols), dtype=np.float64)
    value_sums = np.zeros((n_groups, n_cols), dtype=np.float64)
    nnz = np.zeros((n_groups, n_cols), dtype=np.int64)
    has_nan = np.zeros(n_blocks, dtype=np.bool)
    for block in numba.prange(n_blocks):
        size = colptr[order[block] + 1] - colptr[order[block]]
        keys = np.empty((2, size), dtype=np.uint64)
        groups = np.empty((2, size), dtype=value_groups.dtype)
        group_sums = np.empty(n_groups, dtype=np.float64)
        group_nnz = np.empty(n_groups, dtype=np.int64)
        for j in range(block, order.shape[0], n_blocks):
            col = order[j]
            start, stop = colptr[col], colptr[col + 1]
            group_sums[:] = 0
            group_nnz[:] = 0
            for i in range(start, stop):
                group_sums[value_groups[i]] += sum_values[i]
                group_nnz[value_groups[i]] += sum_values[i] != 0
            value_sums[:, col] = group_sums
            nnz[:, col] = group_nnz
            has_nan[block] |= _rank_sums_column(
                bits[start:stop],
                value_groups[start:stop],
                group_sizes,
                rank_sums[:, col],
                (keys, groups, group_sums, group_nnz),
            )
    return rank_sums, value_sums, nnz, not has_nan.any()


@numba.njit(cache=True)  # noqa: TID251
def _rank_sums_column(
    col_bits: NDArray[np.unsignedinteger],
    col_groups: NDArray[np.integer],
    group_sizes: NDArray[np.int64],
    out: NDArray[np.float64],
    scratch: tuple[
        NDArray[np.uint64], NDArray[np.integer], NDArray[np.float64], NDArray[np.int64]
    ],
) -> bool:
    """Rank one column’s stored values among all cells and write the rank sums per group.

    ``col_bits`` are float32 or float64 values viewed as unsigned integers.
    ``scratch`` holds ``(2, n)`` key and group buffers and per-group buffers;
    afterwards the last one holds the number of nonzero values per group.
    Returns whether there is a NaN.
    """
    keys, groups, group_sums, group_nnz = scratch
    if col_bits.itemsize == 4:
        inf_bits = np.uint64(0x7F80_0000)
    else:
        inf_bits = np.uint64(0x7FF0_0000_0000_0000)
    sign = np.uint64(1) << np.uint64(col_bits.itemsize * 8 - 1)
    all_ones = (sign << np.uint64(1)) - np.uint64(1)
    group_sums[:] = 0
    group_nnz[:] = 0
    has_nan = False
    n = n_neg = 0
    for i in range(col_bits.shape[0]):
        v = np.uint64(col_bits[i])
        magnitude = v & ~sign & all_ones
        if magnitude == 0:  # 0.0 and -0.0 rank with the implicit zeros
            continue
        has_nan |= magnitude > inf_bits
        is_neg = v & sign != 0
        n_neg += is_neg
        # flip so that the unsigned order is the float order
        keys[0, n] = v ^ all_ones if is_neg else v ^ sign
        groups[0, n] = col_groups[i]
        group_nnz[col_groups[i]] += 1
        n += 1
    _radix_sort(keys[0], groups[0], n, keys[1], groups[1])
    n_zeros = group_sizes.sum() - n
    # ranks are 1-based; tied values get the mean of their ranks,
    # and the zeros sit between the negative and positive values
    i = 0
    while i < n:
        j = i + 1
        while j < n and keys[0, j] == keys[0, i]:
            j += 1
        rank = (i + 1 + j) / 2.0 + (n_zeros if i >= n_neg else 0)
        for q in range(i, j):
            group_sums[groups[0, q]] += rank
        i = j
    zero_rank = n_neg + (n_zeros + 1) / 2.0
    for g in range(group_sums.shape[0]):
        out[g] = group_sums[g] + (group_sizes[g] - group_nnz[g]) * zero_rank
    return has_nan


@numba.njit(cache=True)  # noqa: TID251
def _radix_sort(
    keys: NDArray[np.uint64],
    payload: NDArray[np.integer],
    n: int,
    keys_tmp: NDArray[np.uint64],
    payload_tmp: NDArray[np.integer],
) -> None:
    """Stable sort of ``keys[:n]`` with ``payload``, only over the bits that differ."""
    if n < 48:  # insertion sort
        for i in range(1, n):
            key, pay, j = keys[i], payload[i], i - 1
            while j >= 0 and keys[j] > key:
                keys[j + 1], payload[j + 1] = keys[j], payload[j]
                j -= 1
            keys[j + 1], payload[j + 1] = key, pay
        return
    diff = np.uint64(0)
    for i in range(1, n):
        diff |= keys[i] ^ keys[0]
    if diff == 0:
        return
    one = np.uint64(1)
    lo, hi = 0, 64
    while not (diff >> np.uint64(lo)) & one:
        lo += 1
    while not (diff >> np.uint64(hi - 1)) & one:
        hi -= 1
    # fewest passes with digits of at most `max_bits`, split evenly
    max_bits = 12 if n >= 8192 else (10 if n >= 512 else 8)
    n_passes = -(-(hi - lo) // max_bits)
    digit_bits = -(-(hi - lo) // n_passes)
    digit_mask = np.uint64((1 << digit_bits) - 1)
    hist = _digit_starts(keys[:n], lo, n_passes, digit_bits)
    src_k, src_p, dst_k, dst_p = keys, payload, keys_tmp, payload_tmp
    for p in range(n_passes):
        sh = np.uint64(lo + p * digit_bits)
        for i in range(n):
            d = (src_k[i] >> sh) & digit_mask
            pos = hist[p, d]
            dst_k[pos], dst_p[pos] = src_k[i], src_p[i]
            hist[p, d] = pos + 1
        src_k, src_p, dst_k, dst_p = dst_k, dst_p, src_k, src_p
    swapped = n_passes % 2 == 1
    if swapped:
        keys[:n] = src_k[:n]
        payload[:n] = src_p[:n]


@numba.njit(cache=True)  # noqa: TID251
def _digit_starts(
    keys: NDArray[np.uint64], lo: int, n_passes: int, digit_bits: int
) -> NDArray[np.int64]:
    """Where each digit value starts in the output of each radix pass, from one read of ``keys``."""
    n_bins = 1 << digit_bits
    digit_mask = np.uint64(n_bins - 1)
    starts = np.zeros((n_passes, n_bins), dtype=np.int64)
    for i in range(keys.shape[0]):
        key = keys[i] >> np.uint64(lo)
        for p in range(n_passes):
            starts[p, (key >> np.uint64(p * digit_bits)) & digit_mask] += 1
    for p in range(n_passes):
        total = 0
        for d in range(n_bins):
            count = starts[p, d]
            starts[p, d] = total
            total += count
    return starts


def _ranks(
    x: NDArray[np.number] | CSBase,
    /,
    mask_obs: NDArray[np.bool] | None = None,
    mask_obs_rest: NDArray[np.bool] | None = None,
) -> Generator[tuple[NDArray[np.float64], int, int]]:
    n_genes = x.shape[1]

    if isinstance(x, CSBase):
        merge = lambda tpl: sparse.vstack(tpl).toarray()
        adapt = lambda x: x.toarray()
    else:
        merge = np.vstack
        adapt = lambda x: x

    masked = mask_obs is not None and mask_obs_rest is not None

    if masked:
        n_cells = np.count_nonzero(mask_obs) + np.count_nonzero(mask_obs_rest)
        get_chunk = lambda x, left, right: merge((
            x[mask_obs, left:right],
            x[mask_obs_rest, left:right],
        ))
    else:
        n_cells = x.shape[0]
        get_chunk = lambda x, left, right: adapt(x[:, left:right])

    # Calculate chunk frames
    max_chunk = max(_CONST_MAX_SIZE // n_cells, 1)

    for left in range(0, n_genes, max_chunk):
        right = min(left + max_chunk, n_genes)

        ranks = rankdata(get_chunk(x, left, right))
        yield ranks, left, right


def _apply_expm1_preserving_sparsity(x, expm1_func):
    """Apply ``expm1`` to ``x`` while keeping sparse data sparse.

    Applied lazily and chunk-wise for dask; ``expm1(0) == 0`` preserves sparsity.
    """
    if isinstance(x, DaskArray):
        return x.map_blocks(
            _apply_expm1_preserving_sparsity,
            expm1_func,
            dtype=x.dtype,
            meta=x._meta,
        )
    if isinstance(x, CSBase):
        xp = x.copy()
        xp.data = expm1_func(xp.data)
        return xp
    return expm1_func(x)


@numba.njit  # noqa: TID251  (inner kernel called from _vars_rest's nopython loop)
def _chan_accumulate(
    group_counts: NDArray[np.float64],
    mean: NDArray[np.float64],
    m2: NDArray[np.float64],
    j: int,
    direction: int,
) -> NDArray[np.float64]:
    """Accumulate a running Chan combine of the groups for gene ``j``.

    ``acc[i]`` holds the combined ``(count, mean, M2)`` of group ``i`` together with
    every group toward ``direction``: ``+1`` gives groups ``0..i`` (forward),
    ``-1`` gives groups ``i..end`` (backward).
    """
    n_groups = group_counts.shape[0]
    acc = np.empty((n_groups, 3))
    # accumulated (count, mean, M2) of the groups visited so far
    acc_count = acc_mean = acc_m2 = 0.0
    # visit groups forward (direction +1) or backward (-1)
    group_order = range(n_groups) if direction == 1 else range(n_groups - 1, -1, -1)
    for i in group_order:
        acc_count, acc_mean, acc_m2 = _chan_combine(
            acc_count, acc_mean, acc_m2, group_counts[i], mean[i, j], m2[i, j]
        )
        acc[i, 0], acc[i, 1], acc[i, 2] = acc_count, acc_mean, acc_m2
    return acc


@njit
def _vars_rest(
    group_counts: NDArray[np.float64],
    mean: NDArray[np.float64],
    m2: NDArray[np.float64],
    k: int,
) -> NDArray[np.float64]:
    """Leave-one-out variance for each selected group, parallel over genes.

    Group ``g``'s "rest" is every other group combined — the groups up to ``g - 1``
    pooled with the groups from ``g + 1`` — so variances are never subtracted
    (Chan's cancellation-free combine).
    """
    n_genes = mean.shape[1]
    vars_rest = np.zeros((k, n_genes))
    for j in numba.prange(n_genes):
        # combined (count, mean, M2) of groups 0..i (forward) and i..end (backward)
        combined_stats_upto_group = _chan_accumulate(group_counts, mean, m2, j, 1)
        combined_stats_from_group = _chan_accumulate(group_counts, mean, m2, j, -1)

        # each group g's "rest" stats = the groups before g pooled with the groups after g
        for g in range(k):
            stats_after_g = combined_stats_from_group[g + 1]
            if g >= 1:
                stats_before_g = combined_stats_upto_group[g - 1]
                # each stats row is (count, mean, M2)
                n_r, _, m2_r = _chan_combine(
                    n_a=stats_before_g[0],
                    mean_a=stats_before_g[1],
                    m2_a=stats_before_g[2],
                    n_b=stats_after_g[0],
                    mean_b=stats_after_g[1],
                    m2_b=stats_after_g[2],
                )
            else:
                # g == 0 has no groups before it, so its rest is just the groups after
                n_r, m2_r = stats_after_g[0], stats_after_g[2]
            denom = n_r - 1.0
            v = m2_r / denom
            vars_rest[g, j] = v
    return vars_rest


def _expm1_func(adata: AnnData) -> Callable[[NDArray], NDArray]:
    """Get the inverse of :func:`~scanpy.pp.log1p` with the base used for `adata`."""
    if (base := adata.uns.get("log1p", {}).get("base")) is not None:
        return lambda x: np.expm1(x * np.log(base))
    return np.expm1


class _RankGenes:
    def __init__(
        self,
        adata: AnnData,
        groups: Iterable[str] | Literal["all"],
        groupby: str,
        *,
        mask_var: NDArray[np.bool] | None = None,
        reference: Literal["rest"] | str = "rest",
        use_raw: bool = True,
        use: LayerAcc | str | None = None,
        layer: str | None = None,
        comp_pts: bool = False,
    ) -> None:
        self.mask_var = mask_var
        self.expm1_func = _expm1_func(adata)
        self.group_col = adata.obs[groupby].array

        self.groups_order, self.groups_masks_obs = self._select_groups(
            adata, groups, groupby, reference=reference
        )

        adata_comp, x = self._get_comp_matrix(
            adata, use=use, layer=layer, use_raw=use_raw
        )

        if self.mask_var is not None:
            self.X = x[:, self.mask_var]
            self.var_names = adata_comp.var_names[self.mask_var]

        else:
            self.X = x
            self.var_names = adata_comp.var_names

        self.ireference = None
        if reference != "rest":
            self.ireference = np.where(self.groups_order == reference)[0][0]

        self.means = None
        self.vars = None
        self.means_rest = None
        self.vars_rest = None

        self.comp_pts = comp_pts
        self.pts = None
        self.pts_rest = None

        self.stats = None

        # for logreg only
        self.grouping_mask = adata.obs[groupby].isin(self.groups_order)
        self.grouping = adata.obs.loc[self.grouping_mask, groupby]

    @staticmethod
    def _select_groups(
        adata: AnnData,
        groups: Iterable[str] | Literal["all"],
        groupby: str,
        *,
        reference: str,
    ) -> tuple[list[str], NDArray[np.bool]]:
        """Select groups to compare (and the reference), check that they're valid."""
        if groups == "all":
            groups_order = "all"
        elif isinstance(groups, str | int):
            msg = "Specify a sequence of groups"
            raise ValueError(msg)
        else:
            groups_order = list(groups)
            if isinstance(groups_order[0], int):
                groups_order = [str(n) for n in groups_order]
            if reference != "rest" and reference not in set(groups_order):
                groups_order += [reference]
        if reference != "rest" and reference not in adata.obs[groupby].cat.categories:
            cats = adata.obs[groupby].cat.categories.tolist()
            msg = f"reference = {reference} needs to be one of groupby = {cats}."
            raise ValueError(msg)

        groups_order, groups_masks_obs = _utils.select_groups(
            adata, groups_order, groupby
        )

        # Singlet groups cause division by zero errors
        invalid_groups_selected = set(groups_order) & set(
            adata.obs[groupby].value_counts().loc[lambda x: x < 2].index
        )

        if len(invalid_groups_selected) > 0:
            msg = (
                f"Could not calculate statistics for groups {', '.join(invalid_groups_selected)} "
                "since they only contain one sample."
            )
            raise ValueError(msg)
        return groups_order, groups_masks_obs

    @staticmethod
    def _get_comp_matrix(
        adata: AnnData,
        *,
        use: LayerAcc | str | None,
        layer: str | None,
        use_raw: bool,
    ) -> tuple[AnnData | Raw, Any]:
        """Get the AnnData (or Raw) to compare and its expression matrix."""
        adata_comp = adata
        if use is not None:
            if use_raw:
                msg = "Cannot specify `use` and have `use_raw=True`."
                raise ValueError(msg)
            x = _get_arr(adata_comp, use)
        elif layer is not None:
            if use_raw:
                msg = "Cannot specify `layer` and have `use_raw=True`."
                raise ValueError(msg)
            x = adata_comp.layers[layer]
        else:
            if use_raw and adata.raw is not None:
                adata_comp = adata.raw
            x = adata_comp.X
        raise_not_implemented_error_if_backed_type(x, "rank_genes_groups")
        if isinstance(x, HasArrayNamespace) and not isinstance(x, np.ndarray):
            x = np.asarray(x)

        # for correct getnnz calculation
        if isinstance(x, CSBase) and _has_zero(x.data):
            x.eliminate_zeros()
        return adata_comp, x

    def _basic_stats(
        self, *, exponentiate_values: bool = False, need_var: bool = False
    ) -> None:
        """Populate per-group stats, and (in vs_rest mode) rest-group stats.

        ``need_var`` controls whether variance (per-group and per-rest) is
        computed; only the t-test family reads it. In vs_rest mode every cell
        is assigned to its selected group or a single "remainder" group (cells
        in no selected group), and each group's "rest" is the forward
        Chan-combine of all other groups — a sum of non-negative terms, hence
        free of catastrophic cancellation for any group sizes.
        """
        x = (
            _apply_expm1_preserving_sparsity(self.X, self.expm1_func)
            if exponentiate_values
            else self.X
        )
        if self.ireference is None:
            self._stats_vs_rest(x, need_var=need_var)
        else:
            self._stats_vs_reference(x, need_var=need_var)

    def _aggregate_group_stats(
        self, x_used, codes: NDArray[np.int64], n_groups: int, *, need_var: bool
    ):
        """Aggregate ``x_used`` in one batched :func:`scanpy.get.aggregate`.

        Grouped by ``codes`` (values ``0 .. n_groups-1``). Returns ``(mean, var,
        nnz)`` of shape ``(n_groups, n_genes)``, zero-filled for groups with
        no cells. ``var`` is ``None`` unless ``need_var``; ``nnz`` is ``None``
        unless ``self.comp_pts``.
        """
        n_genes = x_used.shape[1]
        mean = np.zeros((n_groups, n_genes))
        var = np.zeros((n_groups, n_genes)) if need_var else None
        nnz = np.zeros((n_groups, n_genes)) if self.comp_pts else None

        funcs = ["mean"]
        if need_var:
            funcs.append("var")
        if self.comp_pts:
            funcs.append("count_nonzero")
        agg_adata = AnnData(
            X=x_used,
            obs=pd.DataFrame(
                {"_g": pd.Categorical(codes, categories=range(n_groups))},
                index=pd.RangeIndex(len(codes)).astype(str),
            ),
        )
        # we fill dense arrays below, so don’t let `count_nonzero` stay sparse
        out = aggregate(
            agg_adata,
            by=dim_acc("_g", dim="obs"),
            func=funcs,
            dof=1,
            keep_sparse=False,
        )
        idx = out.obs_names.astype(int).to_numpy()
        mean[idx] = np.asarray(out.layers["mean"])
        if need_var:
            var[idx] = np.asarray(out.layers["var"])
        if self.comp_pts:
            nnz[idx] = np.asarray(out.layers["count_nonzero"])
        return mean, var, nnz

    def _stats_vs_reference(self, x, *, need_var: bool) -> None:
        """Aggregate the selected-group cells only (vs-reference; no rest derivation).

        The reference is itself one of the selected groups.
        """
        mask = self.grouping_mask.to_numpy()
        x_used = x if mask.all() else x[mask]
        codes = pd.Index(self.groups_order).get_indexer(self.grouping)
        k = self.groups_masks_obs.shape[0]

        self.means, self.vars, nnz = self._aggregate_group_stats(
            x_used, codes, k, need_var=need_var
        )
        if self.comp_pts:
            n_per_group = self.groups_masks_obs.sum(axis=1)
            self.pts = nnz / n_per_group[:, None]
        else:
            self.pts = None

    def _stats_vs_rest(self, x, *, need_var: bool) -> None:
        """Assign every cell to one of the ``k`` selected groups or a remainder group.

        The remainder group holds cells in no selected group (non-selected
        groups and unassigned/NaN). Each group's "rest" is the forward
        Chan-combine of every other group.
        """
        k = self.groups_masks_obs.shape[0]

        # each cell's selected-group index, or `k` (the remainder group) for
        # cells in no selected group (non-selected / NaN)
        sel = pd.Index(self.groups_order).get_indexer(self.group_col)
        codes = np.where(sel >= 0, sel, k).astype(np.int64)
        group_counts = np.bincount(codes, minlength=k + 1)  # group k == remainder
        n_sel = group_counts[:k]

        mean, var, nnz = self._aggregate_group_stats(x, codes, k + 1, need_var=need_var)

        # selected-group arm of the test (the remainder group is excluded)
        self.means = mean[:k]
        self.vars = var[:k] if need_var else None
        self.pts = nnz[:k] / n_sel[:, None] if self.comp_pts else None

        # m2 = var * (n - 1); forced to 0 for groups with <= 1 cell so a
        # singleton remainder (aggregate var undefined there) is harmless
        if need_var:
            with np.errstate(invalid="ignore"):
                m2 = var * (group_counts[:, None] - 1)
            m2[group_counts <= 1] = 0.0
        else:
            m2 = None

        self._derive_rest_stats(group_counts, mean, m2, nnz, k, need_var=need_var)

    def _derive_rest_stats(
        self, group_counts, mean, m2, nnz, k: int, *, need_var: bool
    ) -> None:
        """Set ``means_rest``/``vars_rest``/``pts_rest`` for each selected group ``g``.

        Statistics are over every cell *not* in ``g``. ``means_rest`` and
        ``pts_rest`` are linear in the groups, so they are the exact
        total-minus-group difference. Variance would lose precision under such
        subtraction, so ``vars_rest`` uses the cancellation-free Chan
        leave-one-out scan (:func:`_vars_rest`) — only the variance-based tests
        request it.
        """
        n_rest = (self.X.shape[0] - group_counts[:k])[:, None]
        total = (group_counts[:, None] * mean).sum(axis=0)
        self.means_rest = (total - group_counts[:k, None] * mean[:k]) / n_rest
        self.vars_rest = (
            _vars_rest(
                np.ascontiguousarray(group_counts, dtype=np.float64), mean, m2, k
            )
            if need_var
            else None
        )
        self.pts_rest = (nnz.sum(axis=0) - nnz[:k]) / n_rest if self.comp_pts else None

    def t_test(
        self, method: Literal["t-test", "t-test_overestim_var"]
    ) -> Generator[_TestResult]:
        from scipy import stats

        for group_index, (mask_obs, mean_group, var_group) in enumerate(
            zip(self.groups_masks_obs, self.means, self.vars, strict=True)
        ):
            if self.ireference is not None and group_index == self.ireference:
                continue

            ns_group = np.count_nonzero(mask_obs)

            if self.ireference is not None:
                mean_rest = self.means[self.ireference]
                var_rest = self.vars[self.ireference]
                ns_other = np.count_nonzero(self.groups_masks_obs[self.ireference])
            else:
                mean_rest = self.means_rest[group_index]
                var_rest = self.vars_rest[group_index]
                ns_other = self.X.shape[0] - ns_group

            if method == "t-test":
                ns_rest = ns_other
            elif method == "t-test_overestim_var":
                # hack for overestimating the variance for small groups
                ns_rest = ns_group
            else:
                msg = "Method does not exist."
                raise ValueError(msg)

            # TODO: Come up with better solution. Mask unexpressed genes?
            # See https://github.com/scipy/scipy/issues/10269
            with np.errstate(invalid="ignore"):
                scores, pvals = stats.ttest_ind_from_stats(
                    mean1=mean_group,
                    std1=np.sqrt(var_group),
                    nobs1=ns_group,
                    mean2=mean_rest,
                    std2=np.sqrt(var_rest),
                    nobs2=ns_rest,
                    equal_var=False,  # Welch's
                )

            # I think it's only nan when means are the same and vars are 0
            scores[np.isnan(scores)] = 0
            # This also has to happen for Benjamini Hochberg
            pvals[np.isnan(pvals)] = 1

            yield group_index, scores, pvals

    def _rank_sums_and_stats(
        self, *, exponentiate_values: bool
    ) -> NDArray[np.float64] | None:
        """Rank sums vs rest from :func:`_rank_sums_vs_rest`, or `None` if it doesn’t apply.

        For float data, the same pass gives the group sums and nonzero counts
        that :meth:`_stats_vs_rest` gets from :func:`~scanpy.get.aggregate`
        (with the same additions in the same order), so it also sets the basic stats.
        """
        float_data = isinstance(self.X, CSRBase) and self.X.dtype in (
            np.float32,
            np.float64,
        )
        value_func = None
        if float_data:
            value_func = self.expm1_func if exponentiate_values else np.asarray
        res = _rank_sums_vs_rest(self.X, self.groups_masks_obs, value_func=value_func)
        if res is None:
            return None
        k = self.groups_masks_obs.shape[0]
        sel = pd.Index(self.groups_order).get_indexer(self.group_col)
        if res.value_sums is not None and np.array_equal(
            res.codes, np.where(sel >= 0, sel, k)
        ):
            counts = res.group_sizes
            mean = np.zeros_like(res.value_sums)
            np.divide(
                res.value_sums, counts[:, None], out=mean, where=counts[:, None] > 0
            )
            nnz = res.nnz.astype(np.float64) if self.comp_pts else None
            self.means = mean[:k]
            self.vars = None
            self.pts = nnz[:k] / counts[:k, None] if self.comp_pts else None
            self._derive_rest_stats(counts, mean, None, nnz, k, need_var=False)
        return res.rank_sums

    def wilcoxon(
        self, *, tie_correct: bool, rank_sums: NDArray[np.float64] | None = None
    ) -> Generator[_TestResult]:
        from scipy import stats

        n_genes = self.X.shape[1]
        # First loop: Loop over all genes
        if self.ireference is not None:
            # initialize space for z-scores
            scores = np.zeros(n_genes)
            # initialize space for tie correction coefficients
            tc_coef = np.zeros(n_genes) if tie_correct else 1

            for group_index, mask_obs in enumerate(self.groups_masks_obs):
                if group_index == self.ireference:
                    continue

                mask_obs_rest = self.groups_masks_obs[self.ireference]

                n_active = np.count_nonzero(mask_obs)
                m_active = np.count_nonzero(mask_obs_rest)

                if n_active <= 25 or m_active <= 25:
                    logg.hint(
                        "Few observations in a group for "
                        "normal approximation (<=25). Lower test accuracy."
                    )

                # Calculate rank sums for each chunk for the current mask
                for ranks, left, right in _ranks(self.X, mask_obs, mask_obs_rest):
                    scores[left:right] = ranks[0:n_active, :].sum(axis=0)
                    if tie_correct:
                        tc_coef[left:right] = _tiecorrect(ranks)

                std_dev = np.sqrt(
                    tc_coef * n_active * m_active * (n_active + m_active + 1) / 12.0
                )

                scores = (
                    scores - (n_active * ((n_active + m_active + 1) / 2.0))
                ) / std_dev
                scores[np.isnan(scores)] = 0
                pvals = 2 * stats.distributions.norm.sf(np.abs(scores))

                yield group_index, scores, pvals
        # If no reference group exists,
        # ranking needs only to be done once (full mask)
        else:
            n_cells = self.X.shape[0]
            scores, tc_coef = rank_sums, None
            if scores is None:
                scores, tc_coef = self._rank_sums_dense_chunks(tie_correct=tie_correct)

            for group_index, mask_obs in enumerate(self.groups_masks_obs):
                n_active = np.count_nonzero(mask_obs)

                coef = tc_coef[group_index] if tie_correct else 1

                std_dev = np.sqrt(
                    coef * n_active * (n_cells - n_active) * (n_cells + 1) / 12.0
                )

                scores[group_index, :] = (
                    scores[group_index, :] - (n_active * (n_cells + 1) / 2.0)
                ) / std_dev
                scores[np.isnan(scores)] = 0
                pvals = 2 * stats.distributions.norm.sf(np.abs(scores[group_index, :]))

                yield group_index, scores[group_index], pvals

    def _rank_sums_dense_chunks(
        self, *, tie_correct: bool
    ) -> tuple[NDArray[np.float64], NDArray[np.float64] | None]:
        """Rank dense chunks of genes over all cells and sum the ranks per group."""
        n_groups = self.groups_masks_obs.shape[0]
        n_genes = self.X.shape[1]
        scores = np.zeros((n_groups, n_genes))
        tc_coef = np.zeros((n_groups, n_genes)) if tie_correct else None
        for ranks, left, right in _ranks(self.X):
            if tie_correct:
                tc_coef[:, left:right] = _tiecorrect(ranks)
            # sum up adjusted_ranks to calculate W_m,n
            for group_index, mask_obs in enumerate(self.groups_masks_obs):
                scores[group_index, left:right] = ranks[mask_obs, :].sum(axis=0)
        return scores, tc_coef

    def logreg(self, **kwds) -> Generator[_TestResult]:
        # if reference is not set, then the groups listed will be compared to the rest
        # if reference is set, then the groups listed will be compared only to the other groups listed
        from sklearn.linear_model import LogisticRegression

        # Indexing with a series causes issues, possibly segfault
        x = self.X[self.grouping_mask.to_numpy(), :]

        if len(self.groups_order) == 1:
            msg = "Cannot perform logistic regression on a single cluster."
            raise ValueError(msg)

        clf = LogisticRegression(**kwds)
        clf.fit(x, self.grouping.cat.codes)
        scores_all = clf.coef_
        # not all codes necessarily appear in data
        existing_codes = np.unique(self.grouping.cat.codes)
        for igroup, cat in enumerate(self.groups_order):
            if len(self.groups_order) <= 2:  # binary logistic regression
                scores = scores_all[0]
            else:
                # cat code is index of cat value in .categories
                cat_code: int = np.argmax(self.grouping.cat.categories == cat)
                # index of scores row is index of cat code in array of existing codes
                scores_idx: int = np.argmax(existing_codes == cat_code)
                scores = scores_all[scores_idx]
            yield igroup, scores, None

            if len(self.groups_order) <= 2:
                break

    def illico(self, *, tie_correct: bool) -> Generator[_TestResult]:
        from illico import asymptotic_wilcoxon

        adata = AnnData(
            X=self.X,
            var=pd.DataFrame(index=self.var_names),
            obs=pd.DataFrame(
                index=pd.RangeIndex(self.X.shape[0]).astype("str"),
                data={"group": self.group_col},
            ),
        )
        reference = (
            self.groups_order[self.ireference] if self.ireference is not None else None
        )
        with _numba_thread_limit(settings.n_jobs) as n_threads:
            result = asymptotic_wilcoxon(
                adata,
                reference=reference,
                group_keys="group",
                is_log1p=True,
                tie_correct=tie_correct,
                use_continuity=False,
                alternative="two-sided",
                use_rust=False,
                n_threads=n_threads,
                groups=self.groups_order,
                return_as_scanpy=False,
            )
        return _illico_results_to_iter(result, self.groups_order, self.ireference)

    def compute_statistics(
        self,
        method: DETest,
        *,
        corr_method: _CorrMethod,
        n_genes_user: int | None,
        rankby_abs: bool,
        tie_correct: bool,
        mean_in_log_space: bool,
        **kwds,
    ) -> None:
        generate_test_results = None
        if method in {"t-test", "t-test_overestim_var"}:
            # The test always runs on the (log-transformed) values in `X`;
            # `mean_in_log_space` only selects how the fold change is computed.
            self._basic_stats(exponentiate_values=False, need_var=True)
            generate_test_results = list(self.t_test(method))
            if not mean_in_log_space:
                self._basic_stats(exponentiate_values=True)
        elif "illico" in method:
            generate_test_results = self.illico(tie_correct=tie_correct)
            self._basic_stats(exponentiate_values=not mean_in_log_space)
        elif method == "wilcoxon":
            rank_sums = (
                None
                if tie_correct or self.ireference is not None
                else self._rank_sums_and_stats(
                    exponentiate_values=not mean_in_log_space
                )
            )
            generate_test_results = self.wilcoxon(
                tie_correct=tie_correct, rank_sums=rank_sums
            )
            if self.means is None:
                self._basic_stats(exponentiate_values=not mean_in_log_space)
        elif method == "logreg":
            generate_test_results = self.logreg(**kwds)

        self.stats = _build_stats_dataframe(
            self,
            generate_test_results,
            corr_method=corr_method,
            n_genes_user=n_genes_user,
            rankby_abs=rankby_abs,
            mean_in_log_space=mean_in_log_space,
        )

    def to_uns(self) -> dict[str, Any]:
        """Convert the computed statistics to the format stored in `.uns`."""
        res: dict[str, Any] = {}
        if self.pts is not None:
            groups_names = [str(name) for name in self.groups_order]
            res["pts"] = pd.DataFrame(
                self.pts.T, index=self.var_names, columns=groups_names
            )
        if self.pts_rest is not None:
            res["pts_rest"] = pd.DataFrame(
                self.pts_rest.T, index=self.var_names, columns=groups_names
            )

        self.stats.columns = self.stats.columns.swaplevel()

        dtypes = {
            "names": "O",
            "scores": "float32",
            "logfoldchanges": "float32",
            "pvals": "float64",
            "pvals_adj": "float64",
        }

        for col in self.stats.columns.levels[0]:
            res[col] = self.stats[col].to_records(
                index=False, column_dtypes=dtypes[col]
            )
        return res


def _build_stats_dataframe(
    rg: _RankGenes,
    results: Iterable[_TestResult],
    *,
    corr_method: _CorrMethod,
    n_genes_user: int | None,
    rankby_abs: bool,
    mean_in_log_space: bool,
) -> pd.DataFrame | None:
    """Drain the per-group ``(group_index, scores, pvals)`` iterator into a DataFrame.

    Builds a wide-form ``(group, statistic)`` MultiIndex frame: top-N selection,
    multiple-testing correction, and (when ``rg.means`` is set) log2
    fold-change. Read-only on ``rg``.
    """
    from statsmodels.stats.multitest import multipletests

    n_genes_total = rg.X.shape[1]
    cols: dict[tuple[str, str], NDArray] = {}

    for group_index, scores, pvals in results:
        group_name = str(rg.groups_order[group_index])

        if n_genes_user is not None:
            scores_sort = np.abs(scores) if rankby_abs else scores
            global_indices = _select_top_n(scores_sort, n_genes_user)
            cols[group_name, "names"] = rg.var_names[global_indices]
        else:
            global_indices = slice(None)
        cols[group_name, "scores"] = scores[global_indices]

        if pvals is not None:
            cols[group_name, "pvals"] = pvals[global_indices]
            if corr_method == "benjamini-hochberg":
                pvals_no_nan = np.where(np.isnan(pvals), 1.0, pvals)
                _, pvals_adj, _, _ = multipletests(
                    pvals_no_nan, alpha=0.05, method="fdr_bh"
                )
            elif corr_method == "bonferroni":
                pvals_adj = np.minimum(pvals * n_genes_total, 1.0)
            cols[group_name, "pvals_adj"] = pvals_adj[global_indices]

        if rg.means is not None:
            mean_group = rg.means[group_index]
            mean_rest = (
                rg.means_rest[group_index]
                if rg.ireference is None
                else rg.means[rg.ireference]
            )
            foldchanges = (
                (rg.expm1_func(mean_group) + 1e-9) / (rg.expm1_func(mean_rest) + 1e-9)
                if mean_in_log_space
                else (mean_group + 1e-9) / (mean_rest + 1e-9)
            )  # add small value to avoid zeros
            cols[group_name, "logfoldchanges"] = np.log2(foldchanges[global_indices])

    if not cols:
        return None
    df = pd.DataFrame(cols)
    df.columns = pd.MultiIndex.from_tuples(df.columns)
    if n_genes_user is None:
        df.index = rg.var_names
    return df


def _resolve_method(method: DETest | Default | None) -> DETest:
    # If scanpy presets are used for v2, use illico - prevents the presets from showing the `wilcoxon_illico` method and allows us to silently replace `wilcoxon`'s implementation.
    if method is None or isinstance(method, Default):
        method = settings.preset.rank_genes_groups.method
        if settings.preset is Preset.ScanpyV2Preview:
            method = "wilcoxon_illico"
    # Otherwise, nudge people to use the presets.
    elif "illico" in method:
        msg = (
            "`wilcoxon_illico` flavor will be removed in scanpy 2.0 and be simply the new `wilcoxon` implementation."
            "To remove theis warning, you can locally do `with sc.settings.override(preset=sc.Preset.ScanpyV2Preview)`."
        )
        warn(msg, DeprecationWarning)
    return method


@_doc_params(
    mask=doc_mask("Select subset of genes to use in statistical tests.", dim="var"),
    use=doc_use(
        "Which matrix to perform tests on.", legacy=("layer",), layers_only=True
    ),
    out=doc_out_key(
        "the results",
        default="`.uns['rank_genes_groups']`",
        key_added=(
            "Name of the :attr:`~anndata.AnnData.uns` entry to write to instead "
            "(until there are `.uns` accessors)."
        ),
    ),
)
@deprecated_arg("mask_var", Deprecation("1.13.0", "Use `mask` instead."))
@deprecated_arg("layer", Deprecation("1.13.0", "Use `use` instead."))
@deprecated_arg("use_raw", DEPR_RAW)
@deprecated_copy
def rank_genes_groups(  # noqa: PLR0913
    adata: AnnData,
    groupby: AdRef | str,
    *,
    mask: Mask | None = None,
    use_raw: bool | None = None,
    groups: Literal["all"] | Iterable[str] = "all",
    reference: str = "rest",
    n_genes: int | None = None,
    rankby_abs: bool = False,
    pts: bool = False,
    method: DETest | Default = Default(preset=("rank_genes_groups", "method")),
    corr_method: _CorrMethod = "benjamini-hochberg",
    tie_correct: bool | Default = Default(preset=("rank_genes_groups", "tie_correct")),
    use: LayerAcc | str | None = None,
    mean_in_log_space: bool | Default = Default(
        preset=("rank_genes_groups", "mean_in_log_space")
    ),
    out: bool = False,
    key_added: str | None = None,
    # deprecated
    layer: str | None = None,
    mask_var: Mask | None = None,
    copy: bool = False,
    **kwds,
) -> AnnData | dict[str, Any] | None:
    r"""Rank genes for characterizing groups.

    Expects logarithmized data.

    .. array-support:: tl.rank_genes_groups

    ..  warning::

        Comparing between cells leads to highly inflated p-values,
        since cells are not independent observations :cite:p:`Squair2021`.
        Especially in single-cell data, consider instead to use more appropriate methods such as combining pseudobulking with :doc:`pydeseq2:index`.

        :func:`decoupler.pp.pseudobulk` or :func:`scanpy.get.aggregate` can be used to aggregate samples for pseudobulking.
        Ours is a bit more verbose, but supports :doc:`dask:index` arrays for improved performance.

    Parameters
    ----------
    adata
        Annotated data matrix.
    groupby
        The observations grouping to consider.
        Given by a reference like `A.obs['leiden']`, or by column name
        (:class:`str`\ s are :meth:`~anndata.acc.AdAcc.resolve`\ d with :attr:`~scanpy.Preset.ScanpyV2Preview`).
    {mask}
    use_raw
        Use `raw` attribute of `adata` if present. The default behavior is to use `raw` if present.
    {use}
    groups
        Subset of groups, e.g. [`'g1'`, `'g2'`, `'g3'`], to which comparison
        shall be restricted, or `'all'` (default), for all groups. Note that if
        `reference='rest'` all groups will still be used as the reference, not
        just those specified in `groups`.
    reference
        If `'rest'`, compare each group to the union of the rest of the group.
        If a group identifier, compare with respect to this group.
    n_genes
        The number of genes that appear in the returned tables.
        Defaults to all genes.
    method
        The default method is `'t-test'`,
        `'t-test_overestim_var'` overestimates variance of each group,
        `'wilcoxon'` uses Wilcoxon rank-sum,
        `'logreg'` uses logistic regression. See :cite:t:`Ntranos2019`,
        `here <https://github.com/scverse/scanpy/issues/95>`__ and `here
        <https://www.nxn.se/valent/2018/3/5/actionable-scrna-seq-clusters>`__,
        for why this is meaningful.
    corr_method
        p-value correction method.
        Used only for `'t-test'`, `'t-test_overestim_var'`, and `'wilcoxon'`.
    tie_correct
        Use tie correction for `'wilcoxon'` scores.
        Used only for `'wilcoxon'`.
    rankby_abs
        Rank genes by the absolute value of the score, not by the
        score. The returned scores are never the absolute values.
    pts
        Compute the fraction of cells expressing the genes.
    mean_in_log_space
        Whether to do :math:`\log(\operatorname{{mean}}(e^x))` (`False`)
        or :math:`\log(e^{{\operatorname{{mean}}(x)}})` (`True`).
        The former is accurate, while the latter is a faster approximation
        that underestimates this accurate result in the presence of many outliers.
    kwds
        Are passed to test methods. Currently this affects only parameters that
        are passed to :class:`sklearn.linear_model.LogisticRegression`.
        For instance, you can pass `penalty='l1'` to try to come up with a
        minimal set of genes that are good predictors (sparse solution meaning
        few non-zero fitted coefficients).
    {out}
    copy
        Whether to copy `adata` or modify it inplace.

    Returns
    -------
    Returns the results as a :class:`dict` if `out=True`, else `None`. Sets the following fields:

    `adata.uns['rank_genes_groups' | key_added]['names']` : structured :class:`numpy.ndarray` (dtype `object`)
        Structured array to be indexed by group id storing the gene
        names. Ordered according to scores.
    `adata.uns['rank_genes_groups' | key_added]['scores']` : structured :class:`numpy.ndarray` (dtype `object`)
        Structured array to be indexed by group id storing the z-score
        underlying the computation of a p-value for each gene for each
        group. Ordered according to scores.
    `adata.uns['rank_genes_groups' | key_added]['logfoldchanges']` : structured :class:`numpy.ndarray` (dtype `object`)
        Structured array to be indexed by group id storing the log2
        fold change for each gene for each group. Ordered according to
        scores. Only provided if method is 't-test' like.
        Note: if `mean_in_log_space=True`, this is an approximation calculated from mean-log values.
    `adata.uns['rank_genes_groups' | key_added]['pvals']` : structured :class:`numpy.ndarray` (dtype `float`)
        p-values.
    `adata.uns['rank_genes_groups' | key_added]['pvals_adj']` : structured :class:`numpy.ndarray` (dtype `float`)
        Corrected p-values.
    `adata.uns['rank_genes_groups' | key_added]['pts']` : :class:`pandas.DataFrame` (dtype `float`)
        Fraction of cells expressing the genes for each group.
    `adata.uns['rank_genes_groups' | key_added]['pts_rest']` : :class:`pandas.DataFrame` (dtype `float`)
        Only if `reference` is set to `'rest'`.
        Fraction of cells from the union of the rest of each group
        expressing the genes.

    Notes
    -----
    There are slight inconsistencies depending on whether sparse
    or dense data are passed. See `here <https://github.com/scverse/scanpy/blob/main/tests/test_rank_genes_groups.py>`__.

    Examples
    --------
    Visualize the top 2 genes per group:

    ..  holoviews::

        import scanpy as sc

        sc.settings.preset = sc.Preset.ScanpyV2Preview
        A = sc.pl.hv_init(FAKE_BACKEND)

        adata = sc.datasets.pbmc68k_reduced()
        use = A.layers["log_counts"]
        sc.tl.rank_genes_groups(adata, A.obs["bulk_labels"], method="wilcoxon", use=use)

        df = sc.get.rank_genes_groups_df(adata, None)
        markers = df.groupby("group", observed=True).head(2)["names"].unique()
        sc.pl.dotplot(adata[:, markers], A.obs["bulk_labels"], use=use)

    """
    key = _out_key(
        out,
        key_added,
        kind="uns",
        default="rank_genes_groups",
    )
    groupby = _obs_col(groupby, param="groupby")
    if use is not None:
        use = _resolve_layer(use)
    mask = _mask_arg(mask, mask_var, dim="var")
    if isinstance(mean_in_log_space, Default):
        mean_in_log_space = settings.preset.rank_genes_groups.mean_in_log_space
    if isinstance(tie_correct, Default):
        tie_correct = settings.preset.rank_genes_groups.tie_correct
    method = _resolve_method(method)

    mask_var = _check_mask(adata, mask, "var")

    if use_raw is True and adata.raw is None:
        msg = "Received `use_raw=True`, but `adata.raw` is empty."
        raise ValueError(msg)
    use_raw = check_use_raw(adata, use_raw, use=use, layer=layer)

    if "only_positive" in kwds:
        rankby_abs = not kwds.pop("only_positive")  # backwards compat

    start = logg.info("ranking genes")
    if method not in (avail_methods := get_literal_vals(DETest)):
        msg = f"Method must be one of {avail_methods}."
        raise ValueError(msg)

    avail_corr = {"benjamini-hochberg", "bonferroni"}
    if corr_method not in avail_corr:
        msg = f"Correction method must be one of {avail_corr}."
        raise ValueError(msg)
    _utils.sanitize_anndata(adata)
    res: dict[str, Any] = {}
    res["params"] = dict(
        groupby=groupby,
        reference=reference,
        method=method,
        use_raw=use_raw,
        **dict(layer=layer) | _use_to_uns(use, rep=False),
        corr_method=corr_method,
    )

    test_obj = _RankGenes(
        adata,
        groups,
        groupby,
        mask_var=mask_var,
        reference=reference,
        use_raw=use_raw,
        use=use,
        layer=layer,
        comp_pts=pts,
    )

    if check_nonnegative_integers(test_obj.X) and method != "logreg":
        logg.warning(
            "It seems you use rank_genes_groups on the raw count data. "
            "Please logarithmize your data before calling rank_genes_groups."
        )

    # for clarity, rename variable
    n_genes_user = n_genes
    # make sure indices are not OoB in case there are less genes than n_genes
    # defaults to all genes
    if n_genes_user is None or n_genes_user > test_obj.X.shape[1]:
        n_genes_user = test_obj.X.shape[1]

    logg.debug(f"consider {groupby!r} groups:")
    logg.debug(f"with sizes: {np.count_nonzero(test_obj.groups_masks_obs, axis=1)}")

    with _numba_thread_limit(settings.n_jobs if method == "wilcoxon" else None):
        test_obj.compute_statistics(
            method,
            corr_method=corr_method,
            n_genes_user=n_genes_user,
            rankby_abs=rankby_abs,
            tie_correct=tie_correct,
            mean_in_log_space=mean_in_log_space,
            **kwds,
        )

    res |= test_obj.to_uns()

    if key is True:
        logg.info("    finished", time=start)
        return res
    adata.uns[key] = res
    logg.info(
        "    finished",
        time=start,
        deep=(
            f"added to `.uns[{key!r}]`\n"
            "    'names', sorted np.recarray to be indexed by group ids\n"
            "    'scores', sorted np.recarray to be indexed by group ids\n"
            + (
                "    'logfoldchanges', sorted np.recarray to be indexed by group ids\n"
                "    'pvals', sorted np.recarray to be indexed by group ids\n"
                "    'pvals_adj', sorted np.recarray to be indexed by group ids"
                if method in {"t-test", "t-test_overestim_var", "wilcoxon"}
                else ""
            )
        ),
    )
    return None


def _calc_frac(x: NDArray[np.number] | CSBase, /) -> NDArray[np.float64]:
    n_nonzero = (
        x.getnnz(axis=0) if isinstance(x, CSBase) else np.count_nonzero(x, axis=0)
    )
    return n_nonzero / x.shape[0]


def _get_var_idx(
    adata: AnnData,
    var_names: pd.api.extensions.ExtensionArray,
    *,
    key: str,
    group: str,
    use_raw: bool,
) -> NDArray[np.intp]:
    """Get positions of ranked genes, raising if any are missing (see #1487).

    `get_indexer` returns -1 for missing names, which would silently select
    the last gene. `var_names` must not contain NaN (see `_expand`).
    """
    var_idx = (adata.raw if use_raw else adata).var_names.get_indexer(var_names)
    if not (missing := var_idx < 0).any():
        return var_idx
    msg = (
        f"Genes {list(var_names[missing][:5])!r} from `adata.uns[{key!r}]` "
        f"(group {group!r}) are not in `adata{'.raw' if use_raw else ''}.var_names`. "
        "Were genes removed after `rank_genes_groups`, or was it run with a different "
        "`use_raw` or layer? Rerun `rank_genes_groups` on this object, or pass the "
        "same `use_raw` / `use` it was run with."
    )
    raise KeyError(msg)


def _expand(
    values: NDArray[np.number], present: NDArray[np.bool]
) -> NDArray[np.floating]:
    """Put `values` at the `present` positions and NaN elsewhere.

    NaN names (from an already filtered result) get NaN, so they stay filtered out.
    """
    out = np.full(len(present), np.nan)
    out[present] = values
    return out


@_doc_params(
    use=doc_use(
        "Which matrix to compute fractions and fold changes from. "
        "Defaults to `A.X` (or `adata.raw`, see `use_raw`).",
        legacy=(),
        layers_only=True,
    ),
    out=doc_out_key(
        "the filtered results",
        default="`.uns['rank_genes_groups_filtered']`",
        key_added=(
            "Name of the :attr:`~anndata.AnnData.uns` entry to write to instead "
            "(until there are `.uns` accessors)."
        ),
    ),
)
@deprecated_arg("use_raw", DEPR_RAW)
def filter_rank_genes_groups(  # noqa: PLR0913
    adata: AnnData,
    *,
    key: str | None = None,
    groupby: AdRef | str | None = None,
    use: LayerAcc | str | None = None,
    use_raw: bool | None = None,
    min_in_group_fraction: float = 0.25,
    min_fold_change: float = 1,
    max_out_group_fraction: float = 0.5,
    compare_abs: bool = False,
    out: bool = False,
    key_added: str | None = None,
) -> dict[str, Any] | None:
    """Filter out genes based on two criteria.

    1. log fold change and
    2. fraction of genes expressing the
       gene within and outside the `groupby` categories.

    See :func:`~scanpy.tl.rank_genes_groups`.

    Results are stored in `adata.uns['rank_genes_groups_filtered']` (see `out`).

    To preserve the original structure of adata.uns['rank_genes_groups'],
    filtered genes are set to `NaN`.

    The log2 fold changes and fractions of expressing cells are taken from
    the :func:`~scanpy.tl.rank_genes_groups` results if they are stored there
    (`'logfoldchanges'`, and `'pts'` and `'pts_rest'` if `pts=True` was passed),
    `groupby`, `use_raw`, and the selected layer are the same as for that call,
    and it compared each group to `reference='rest'`.
    Otherwise, they are computed from the expression values,
    comparing each group to all other cells.

    Parameters
    ----------
    adata
        Annotated data matrix containing the results of
        :func:`~scanpy.tl.rank_genes_groups`.
    key
        The key in `adata.uns` where the results of
        :func:`~scanpy.tl.rank_genes_groups` are stored (its `key_added`).
        Defaults to `'rank_genes_groups'`.
    groupby
        The key of the observations grouping to consider.
        Defaults to the one used for :func:`~scanpy.tl.rank_genes_groups`.
    {use}
        Unlike `use_raw`, it is not taken from the results.
    use_raw
        Use `raw` attribute of `adata` when fractions or fold changes are computed.
        Defaults to the value used for :func:`~scanpy.tl.rank_genes_groups`,
        or to `False` if `use` is specified.
    min_in_group_fraction
        Only keep genes expressed (i.e. with a non-zero value) in more than
        this fraction of the cells in the group.
    min_fold_change
        Only keep genes whose log2 fold change between the group and
        all other cells is greater than this. See `compare_abs`.
    max_out_group_fraction
        Only keep genes expressed in less than this fraction of the cells
        outside the group.
    compare_abs
        If `True`, compare absolute values of log fold change with `min_fold_change`.
    {out}

    Returns
    -------
    Same output as :func:`scanpy.tl.rank_genes_groups` but with filtered genes names set to `nan`.
    Returned as a :class:`dict` if `out=True`, else `None`.

    Examples
    --------
    Visualize the top 2 remaining genes per group:

    ..  holoviews::

        import scanpy as sc

        sc.settings.preset = sc.Preset.ScanpyV2Preview
        A = sc.pl.hv_init(FAKE_BACKEND)

        adata = sc.datasets.pbmc68k_reduced()
        use = A.layers["log_counts"]
        sc.tl.rank_genes_groups(adata, A.obs["bulk_labels"], method="wilcoxon", use=use)
        sc.tl.filter_rank_genes_groups(adata, min_fold_change=3, use=use)

        df = sc.get.rank_genes_groups_df(adata, None, key="rank_genes_groups_filtered")
        markers = (
            df
            .dropna(subset="names")
            .groupby("group", observed=True)
            .head(2)["names"]
            .unique()
        )
        sc.pl.dotplot(adata[:, markers], A.obs["bulk_labels"], use=use)

    """
    key_out = _out_key(
        out,
        key_added,
        kind="uns",
        default="rank_genes_groups_filtered",
    )
    key = "rank_genes_groups" if key is None else key
    groupby = _obs_col(groupby, param="groupby")
    if groupby is None:
        groupby = adata.uns[key]["params"]["groupby"]

    use = _resolve_layer(use)
    if use_raw is None:
        use_raw = adata.uns[key]["params"]["use_raw"] if use is None else False

    x = _get_arr(adata, use, use_raw=use_raw)

    same_params = (
        adata.uns[key]["params"]["groupby"] == groupby
        and adata.uns[key]["params"]["reference"] == "rest"
        and adata.uns[key]["params"]["use_raw"] == use_raw
        and adata.uns[key]["params"].get("layer")
        == _use_to_uns(use, rep=False).get("layer")
    )

    use_logfolds = same_params and "logfoldchanges" in adata.uns[key]
    use_fraction = same_params and "pts_rest" in adata.uns[key]

    # convert structured numpy array into DataFrame
    gene_names = pd.DataFrame(adata.uns[key]["names"])

    fraction_in_cluster_matrix = pd.DataFrame(
        np.zeros(gene_names.shape),
        columns=gene_names.columns,
        index=gene_names.index,
    )
    fraction_out_cluster_matrix = pd.DataFrame(
        np.zeros(gene_names.shape),
        columns=gene_names.columns,
        index=gene_names.index,
    )

    if use_logfolds:
        fold_change_matrix = pd.DataFrame(adata.uns[key]["logfoldchanges"])
    else:
        fold_change_matrix = pd.DataFrame(
            np.zeros(gene_names.shape),
            columns=gene_names.columns,
            index=gene_names.index,
        )
        expm1_func = _expm1_func(adata)

    logg.info(
        f"Filtering genes using: "
        f"min_in_group_fraction: {min_in_group_fraction} "
        f"min_fold_change: {min_fold_change}, "
        f"max_out_group_fraction: {max_out_group_fraction}"
    )

    for cluster in gene_names.columns:
        # iterate per column
        var_names = gene_names[cluster].array
        # names are NaN where a previous filter removed them
        present = pd.notna(var_names)

        if not use_logfolds or not use_fraction:
            sub_x = x[
                :,
                _get_var_idx(
                    adata, var_names[present], key=key, group=cluster, use_raw=use_raw
                ),
            ]
            in_group = (adata.obs[groupby] == cluster).to_numpy()
            x_in = sub_x[in_group]
            x_out = sub_x[~in_group]

        if use_fraction:
            frac_in, frac_out = (
                adata.uns[key][k][cluster].loc[var_names[present]]
                for k in ("pts", "pts_rest")
            )
        else:
            frac_in, frac_out = _calc_frac(x_in), _calc_frac(x_out)
        fraction_in_cluster_matrix.loc[:, cluster] = _expand(frac_in, present)
        fraction_out_cluster_matrix.loc[:, cluster] = _expand(frac_out, present)

        if not use_logfolds:
            # compute mean value
            mean_in_cluster = np.ravel(x_in.mean(0))
            mean_out_cluster = np.ravel(x_out.mean(0))
            # compute fold change
            fold_change_matrix.loc[:, cluster] = _expand(
                np.log2(
                    (expm1_func(mean_in_cluster) + 1e-9)
                    / (expm1_func(mean_out_cluster) + 1e-9)
                ),
                present,
            )

    if compare_abs:
        fold_change_matrix = fold_change_matrix.abs()
    # filter original_matrix
    gene_names = gene_names[
        (fraction_in_cluster_matrix > min_in_group_fraction)
        & (fraction_out_cluster_matrix < max_out_group_fraction)
        & (fold_change_matrix > min_fold_change)
    ]
    res = adata.uns[key].copy()
    res["names"] = gene_names.to_records(index=False)
    if key_out is True:
        return res
    adata.uns[key_out] = res
    return None
