from __future__ import annotations

import threading
from collections.abc import Mapping
from functools import singledispatch, wraps
from typing import TYPE_CHECKING, NamedTuple, TypedDict

import numba
import numpy as np
import pandas as pd
from fast_array_utils import stats
from fast_array_utils.numba import njit
from numba.extending import register_jitable
from scipy import sparse
from scverse_misc import Deprecation, deprecated_arg

from scanpy.get._out import _out_dests, _write_dests
from scanpy.get._types import AdRef, MultiAcc
from scanpy.get._use import (
    _get_arr,
    _get_vec,
    _ref_names,
    _resolve_layer,
    _resolve_ref,
)
from scanpy.preprocessing._distributed import materialize_as_ndarray

from .._compat import CSBase, CSRBase, DaskArray, warn
from .._docs import DEPR_RAW
from .._settings import Default, settings
from .._utils import _doc_params, axis_nnz
from ._docs import (
    doc_adata_basic,
    doc_expr_reps,
    doc_obs_qc_args,
    doc_obs_qc_returns,
    doc_qc_metric_naming,
    doc_var_qc_returns,
)

if TYPE_CHECKING:
    from collections.abc import Collection

    from anndata import AnnData
    from numpy._typing._array_like import NDArray

    from ..get._out import OutKind
    from ..get._types import LayerAcc


type QcVars = (
    Mapping[str, AdRef | str] | MultiAcc | Collection[AdRef | str] | AdRef | str
)


def _qc_masks(adata: AnnData, qc_vars: QcVars) -> dict[str, NDArray[np.bool]]:
    """Get the boolean `.var` masks `qc_vars` points to, by the name of their metrics."""
    if isinstance(qc_vars, Mapping):
        return {
            name: np.asarray(_get_vec(adata, ref, dim="var"))
            for name, ref in qc_vars.items()
        }
    if isinstance(qc_vars, MultiAcc):
        masks = _get_arr(adata, qc_vars, dim="var")
        if isinstance(masks, pd.DataFrame):
            return {str(k): col.to_numpy() for k, col in masks.items()}
        return {str(i): np.asarray(col) for i, col in enumerate(np.asarray(masks).T)}
    refs = _resolve_ref([qc_vars] if isinstance(qc_vars, AdRef | str) else qc_vars)
    if not refs:
        return {}
    masks = _get_vec(adata, refs, dim="var", compat=True)
    return {
        name: np.asarray(mask)
        for name, mask in zip(_ref_names(refs), masks, strict=True)
    }


@_doc_params(
    doc_adata_basic=doc_adata_basic,
    doc_expr_reps=doc_expr_reps,
    doc_obs_qc_args=doc_obs_qc_args,
    doc_qc_metric_naming=doc_qc_metric_naming,
    doc_obs_qc_returns=doc_obs_qc_returns,
)
def describe_obs(  # noqa: PLR0913
    adata: AnnData,
    *,
    expr_type: str = "counts",
    var_type: str = "genes",
    qc_vars: QcVars = (),
    percent_top: Collection[int] | None = (50, 100, 200, 500),
    use: LayerAcc | str | None = None,
    layer: str | None = None,
    use_raw: bool = False,
    log1p: bool | None = True,
    inplace: bool = False,
    x=None,
    parallel=None,
) -> pd.DataFrame | None:
    """Describe observations of anndata.

    Calculates a number of qc metrics for observations in AnnData object. See
    section `Returns` for a description of those metrics.

    Note that this method can take a while to compile on the first call. That
    result is then cached to disk to be used later.

    Params
    ------
    {doc_adata_basic}
    {doc_qc_metric_naming}
    {doc_obs_qc_args}
    {doc_expr_reps}
    log1p
        Add `log1p` transformed metrics.
    inplace
        Whether to place calculated metrics in `adata.obs`.
    X
        Matrix to calculate values on. Meant for internal usage.

    Returns
    -------
    QC metrics for observations in adata. If inplace, values are placed into
    the AnnData's `.obs` dataframe.

    {doc_obs_qc_returns}

    """
    if parallel is not None:
        msg = "Argument `parallel` is deprecated, and currently has no effect."
        warn(msg, FutureWarning)
    # Handle whether X is passed
    if x is None:
        x = _get_arr(adata, _resolve_layer(use), use_raw=use_raw, layer=layer)
        if isinstance(x, CSBase):
            x.eliminate_zeros()
    obs_metrics = pd.DataFrame(index=adata.obs_names)
    obs_metrics[f"n_{var_type}_by_{expr_type}"] = materialize_as_ndarray(
        axis_nnz(x, axis=1)
    )
    if log1p:
        obs_metrics[f"log1p_n_{var_type}_by_{expr_type}"] = np.log1p(
            obs_metrics[f"n_{var_type}_by_{expr_type}"]
        )
    obs_metrics[f"total_{expr_type}"] = stats.sum(x, axis=1)
    if log1p:
        obs_metrics[f"log1p_total_{expr_type}"] = np.log1p(
            obs_metrics[f"total_{expr_type}"]
        )
    if percent_top:
        percent_top = sorted(percent_top)
        proportions = top_segment_proportions(x, percent_top)
        for i, n in enumerate(percent_top):
            obs_metrics[f"pct_{expr_type}_in_top_{n}_{var_type}"] = (
                proportions[:, i] * 100
            )
    for qc_var, mask in _qc_masks(adata, qc_vars).items():
        obs_metrics[f"total_{expr_type}_{qc_var}"] = stats.sum(x[:, mask], axis=1)
        if log1p:
            obs_metrics[f"log1p_total_{expr_type}_{qc_var}"] = np.log1p(
                obs_metrics[f"total_{expr_type}_{qc_var}"]
            )
        obs_metrics[f"pct_{expr_type}_{qc_var}"] = (
            obs_metrics[f"total_{expr_type}_{qc_var}"]
            / obs_metrics[f"total_{expr_type}"]
            * 100
        )
    if inplace:
        adata.obs[obs_metrics.columns] = obs_metrics
    else:
        return obs_metrics
    return None


@_doc_params(
    doc_adata_basic=doc_adata_basic,
    doc_expr_reps=doc_expr_reps,
    doc_qc_metric_naming=doc_qc_metric_naming,
    doc_var_qc_returns=doc_var_qc_returns,
)
def describe_var(
    adata: AnnData,
    *,
    expr_type: str = "counts",
    var_type: str = "genes",
    use: LayerAcc | str | None = None,
    layer: str | None = None,
    use_raw: bool = False,
    inplace: bool = False,
    log1p: bool = True,
    x: CSBase | np.ndarray | None = None,
) -> pd.DataFrame | None:
    """Describe variables of anndata.

    Calculates a number of qc metrics for variables in AnnData object. See
    section `Returns` for a description of those metrics.

    Params
    ------
    {doc_adata_basic}
    {doc_qc_metric_naming}
    {doc_expr_reps}
    inplace
        Whether to place calculated metrics in `adata.var`.
    X
        Matrix to calculate values on. Meant for internal usage.

    Returns
    -------
    QC metrics for variables in adata. If inplace, values are placed into the
    AnnData's `.var` dataframe.

    {doc_var_qc_returns}

    """
    # Handle whether X is passed
    if x is None:
        x = _get_arr(adata, _resolve_layer(use), use_raw=use_raw, layer=layer)
        if isinstance(x, CSBase):
            x.eliminate_zeros()
    var_metrics = pd.DataFrame(index=adata.var_names)
    var_metrics[f"n_cells_by_{expr_type}"], var_metrics[f"mean_{expr_type}"] = (
        materialize_as_ndarray((axis_nnz(x, axis=0), stats.mean(x, axis=0)))
    )
    if log1p:
        var_metrics[f"log1p_mean_{expr_type}"] = np.log1p(
            var_metrics[f"mean_{expr_type}"]
        )
    var_metrics[f"pct_dropout_by_{expr_type}"] = (
        1 - var_metrics[f"n_cells_by_{expr_type}"] / x.shape[0]
    ) * 100
    var_metrics[f"total_{expr_type}"] = stats.sum(x, axis=0)
    if log1p:
        var_metrics[f"log1p_total_{expr_type}"] = np.log1p(
            var_metrics[f"total_{expr_type}"]
        )
    if inplace:
        adata.var[var_metrics.columns] = var_metrics
        return None
    return var_metrics


class QcMetricsResult(NamedTuple):
    """Outputs of :func:`~scanpy.pp.calculate_qc_metrics`."""

    obs: pd.DataFrame
    """Per-observation metrics, see :func:`~scanpy.pp.calculate_qc_metrics`."""
    var: pd.DataFrame
    """Per-variable metrics, see :func:`~scanpy.pp.calculate_qc_metrics`."""


class QcMetricsOut(TypedDict, total=False):
    """Where a mapping `out` of :func:`~scanpy.pp.calculate_qc_metrics` writes each output, see :class:`~scanpy.pp.QcMetricsResult`."""

    obs: MultiAcc | str
    var: MultiAcc | str


QC_METRICS_KINDS: QcMetricsResult[set[OutKind], set[OutKind]] = QcMetricsResult(
    {"obsm"}, {"varm"}
)
"""Where a mapping `out` can write the outputs of `pp.calculate_qc_metrics`."""


@_doc_params(
    doc_adata_basic=doc_adata_basic,
    doc_expr_reps=doc_expr_reps,
    doc_obs_qc_args=doc_obs_qc_args,
    doc_qc_metric_naming=doc_qc_metric_naming,
    doc_obs_qc_returns=doc_obs_qc_returns,
    doc_var_qc_returns=doc_var_qc_returns,
)
@deprecated_arg("layer", Deprecation("1.13.0", "Use `use` instead."))
@deprecated_arg("use_raw", DEPR_RAW)
@deprecated_arg(
    "inplace", Deprecation("1.13.0", "Use `out=False` instead of `inplace=True`.")
)
def calculate_qc_metrics(  # noqa: PLR0913
    adata: AnnData,
    *,
    expr_type: str = "counts",
    var_type: str = "genes",
    qc_vars: QcVars = (),
    percent_top: Collection[int] | None = (50, 100, 200, 500),
    use: LayerAcc | str | None = None,
    out: MultiAcc | str | QcMetricsOut | bool | Default = Default(
        preset=("calculate_qc_metrics", "out")
    ),
    log1p: bool = True,
    parallel: bool | None = None,
    # deprecated
    layer: str | None = None,
    use_raw: bool = False,
    inplace: bool | None = None,
) -> QcMetricsResult | None:
    r"""Calculate quality control metrics.

    Calculates a number of qc metrics for an AnnData object, see section
    `Returns` for specifics. Largely based on `calculateQCMetrics` from scater
    :cite:p:`McCarthy2017`. Currently is most efficient on a sparse CSR or dense matrix.

    Note that this method can take a while to compile on the first call. That
    result is then cached to disk to be used later.

    .. array-support:: pp.calculate_qc_metrics

    Parameters
    ----------
    {doc_adata_basic}
    {doc_qc_metric_naming}
    {doc_obs_qc_args}
    {doc_expr_reps}
    out
        Where to write the metrics.
        If :data:`False`, they are written as columns of `.obs` and `.var` (see below).
        An accessor like `A.obsm['qc']` writes the metrics tables as whole :class:`~pandas.DataFrame`\ s
        to `.obsm['qc']` and `.varm['qc']` instead.
        A mapping writes only the tables it names, e.g. `{{'obs': A.obsm['qc']}}`.
        :class:`str`\ s are :meth:`anndata.acc.AdAcc.resolve`\ d.
        If :data:`True`, they are returned as a :class:`~scanpy.pp.QcMetricsResult` instead of written.
        The default depends on :attr:`scanpy.settings.preset`:
        :data:`True` for :attr:`~scanpy.Preset.ScanpyV1`, :data:`False` for :attr:`~scanpy.Preset.ScanpyV2Preview`.
    log1p
        Set to `False` to skip computing `log1p` transformed annotations.
    inplace
        Whether to place calculated metrics in `adata`'s `.obs` and `.var`.

    Returns
    -------
    Returns the calculated metrics (as :class:`~scanpy.pp.QcMetricsResult`) if `out=True`, else `None`.
    With `out=False`, sets the following columns of `adata.obs` and `adata.var`
    (an accessor or mapping writes them as tables instead, see `out`):

    {doc_obs_qc_returns}

    {doc_var_qc_returns}

    Example
    -------
    Calculate qc metrics for visualization.

    ..  exec-jupyter::

        import scanpy as sc
        import seaborn as sns

        pbmc = sc.datasets.pbmc3k()
        pbmc.var["mito"] = pbmc.var_names.str.startswith("MT-")
        sc.pp.calculate_qc_metrics(pbmc, qc_vars=["mito"], out=False)
        sns.jointplot(
            data=pbmc.obs,
            x="log1p_total_counts",
            y="log1p_n_genes_by_counts",
            kind="hex",
        )

    ..  exec-jupyter::

        sns.histplot(pbmc.obs["pct_counts_mito"])

    """
    if parallel is not None:
        msg = "Argument `parallel` is deprecated, and currently has no effect."
        warn(msg, FutureWarning)
    if isinstance(out, Default):
        out = (
            settings.preset.calculate_qc_metrics.out if inplace is None else not inplace
        )
    elif inplace is not None:
        msg = "Pass either `out` or `inplace`, not both."
        raise TypeError(msg)
    # Pass X so I only have to do it once
    x = _get_arr(adata, _resolve_layer(use), use_raw=use_raw, layer=layer)
    if isinstance(x, CSBase):
        x.eliminate_zeros()

    obs_metrics = describe_obs(
        adata,
        expr_type=expr_type,
        var_type=var_type,
        qc_vars=qc_vars,
        percent_top=percent_top,
        inplace=False,
        x=x,
        log1p=log1p,
    )
    var_metrics = describe_var(
        adata,
        expr_type=expr_type,
        var_type=var_type,
        inplace=False,
        x=x,
        log1p=log1p,
    )

    vals = QcMetricsResult(obs_metrics, var_metrics)
    match out:
        case True:
            return vals
        case False:
            for df, annot in zip(vals, [adata.obs, adata.var], strict=True):
                annot[df.columns] = df
        case _:
            _, dests = _out_dests(
                out,
                None,
                # what a single accessor names after itself (`out=False` writes columns instead)
                dests=lambda _: QcMetricsResult(dict(obsm="qc"), dict(varm="qc")),
                kinds=QC_METRICS_KINDS,
            )
            _write_dests(adata, vals, dests)
    return None


def top_proportions(
    mtx: np.ndarray | CSBase | sparse.coo_matrix | sparse.coo_array, n: int
):
    """Calculate cumulative proportions of top expressed genes.

    Parameters
    ----------
    mtx
        Matrix, where each row is a sample, each column a feature.
    n
        Rank to calculate proportions up to. Value is treated as 1-indexed,
        `n=50` will calculate cumulative proportions up to the 50th most
        expressed gene.

    """
    if isinstance(mtx, CSBase | sparse.coo_matrix | sparse.coo_array):
        if not isinstance(mtx, CSRBase):
            mtx = mtx.tocsr()
        # Allowing numba to do more
        return top_proportions_sparse_csr(mtx, np.array(n))
    else:
        return top_proportions_dense(mtx, n)


def top_proportions_dense(mtx: np.ndarray, n: int) -> NDArray[np.float64]:
    sums = mtx.sum(axis=1)
    partitioned = np.apply_along_axis(np.argpartition, 1, -mtx, n - 1)
    partitioned = partitioned[:, :n]
    values = np.zeros_like(partitioned, dtype=np.float64)
    for i in range(partitioned.shape[0]):
        vec = mtx[i, partitioned[i, :]]  # Not a view
        vec[::-1].sort()  # Sorting on a reversed view (e.g. a descending sort)
        vec = np.cumsum(vec) / sums[i]
        values[i, :] = vec
    return values


def top_proportions_sparse_csr(mtx: CSRBase, n: int) -> NDArray[np.float64]:
    values = np.zeros((mtx.indptr.size - 1, n), dtype=np.float64)
    for i in numba.prange(mtx.indptr.size - 1):
        start, end = mtx.indptr[i], mtx.indptr[i + 1]
        vec = np.zeros(n, dtype=np.float64)
        if end - start <= n:
            vec[: end - start] = mtx.data[start:end]
            total = vec.sum()
        else:
            vec[:] = -(np.partition(-mtx.data[start:end], n - 1)[:n])
            total = (mtx.data[start:end]).sum()  # Is this not just vec.sum()?
        vec[::-1].sort()
        values[i, :] = vec.cumsum() / total
    return values


def check_ns(func):
    @wraps(func)
    def check_ns_inner(
        mtx: np.ndarray | CSBase | sparse.coo_matrix | DaskArray, ns: Collection[int]
    ):
        if not (max(ns) <= mtx.shape[1] and min(ns) > 0):
            msg = "Positions outside range of features."
            raise IndexError(msg)
        return func(mtx, ns)

    return check_ns_inner


@singledispatch
@check_ns
def top_segment_proportions(mtx: np.ndarray, ns: Collection[int]) -> np.ndarray:
    """Calculate total percentage of counts in top ns genes.

    Parameters
    ----------
    mtx
        Matrix, where each row is a sample, each column a feature.
    ns
        Positions to calculate cumulative proportion at. Values are considered
        1-indexed, e.g. `ns=[50]` will calculate cumulative proportion up to
        the 50th most expressed gene.

    """
    # Currently ns is considered to be 1 indexed
    ns = np.sort(ns)
    sums = mtx.sum(axis=1)
    partitioned = np.apply_along_axis(np.partition, 1, mtx, mtx.shape[1] - ns)[:, ::-1][
        :, : ns[-1]
    ]
    values = np.zeros((mtx.shape[0], len(ns)))
    acc = np.zeros(mtx.shape[0])
    prev = 0
    for j, n in enumerate(ns):
        acc += partitioned[:, prev:n].sum(axis=1)
        values[:, j] = acc
        prev = n
    return values / sums[:, None]


@top_segment_proportions.register(DaskArray)
@check_ns
def _(mtx: DaskArray, ns: Collection[int]) -> DaskArray:
    if not isinstance(mtx._meta, CSRBase | np.ndarray):
        msg = f"DaskArray must have csr matrix or ndarray meta, got {mtx._meta}."
        raise ValueError(msg)
    if mtx.chunksize[1] != mtx.shape[1]:
        msg = f"{mtx} must not be chunked along the feature axis"
        raise ValueError(msg)
    return mtx.map_blocks(
        lambda x: top_segment_proportions(x, ns), meta=np.array([])
    ).compute()


@top_segment_proportions.register(CSBase)
@top_segment_proportions.register(sparse.coo_matrix)
@check_ns
def _(mtx: CSBase | sparse.coo_matrix, ns: Collection[int]) -> NDArray[np.float64]:
    is_csr = isinstance(mtx, CSRBase)
    if not is_csr:
        mtx = mtx.tocsr()
    if not mtx.has_canonical_format:
        if is_csr:
            mtx = mtx.copy()
        mtx.sum_duplicates()
    return top_segment_proportions_sparse_csr(
        mtx.data, mtx.indptr, np.asarray(ns), n_vars=mtx.shape[1]
    )


@register_jitable
def _heapsort_desc(arr: np.ndarray) -> None:
    n = arr.size
    if n < 2:
        return
    start = n // 2
    end = n
    while end > 1:
        if start > 0:
            start -= 1
            val = arr[start]
        else:
            end -= 1
            val = arr[end]
            arr[end] = arr[0]
        pos = start
        while True:
            child = 2 * pos + 1
            if child >= end:
                break
            if child + 1 < end and arr[child + 1] < arr[child]:
                child += 1
            if arr[child] < val:
                arr[pos] = arr[child]
                pos = child
            else:
                break
        arr[pos] = val


@register_jitable
def _hoare_pivot_desc(arr: np.ndarray, left: int, right: int) -> int:
    last = right - 1
    mid = (left + last) >> 1
    if arr[left] < arr[mid]:
        arr[left], arr[mid] = arr[mid], arr[left]
    if arr[left] < arr[last]:
        arr[left], arr[last] = arr[last], arr[left]
    if arr[mid] < arr[last]:
        arr[mid], arr[last] = arr[last], arr[mid]
    if right - left <= 3:
        return mid
    piv = arr[mid]
    piv_pos = last - 1
    arr[mid], arr[piv_pos] = arr[piv_pos], piv
    i = left
    j = piv_pos
    while True:
        i += 1
        while arr[i] > piv:
            i += 1
        j -= 1
        while arr[j] < piv:
            j -= 1
        if i >= j:
            break
        arr[i], arr[j] = arr[j], arr[i]
    arr[i], arr[piv_pos] = arr[piv_pos], arr[i]
    return i


@register_jitable
def _introselect_desc(arr: np.ndarray, left: int, right: int, k: int) -> None:
    bad_splits = 0
    while right - left > 1:
        if bad_splits >= 16:
            _heapsort_desc(arr[left:right])
            return
        span = right - left
        p = _hoare_pivot_desc(arr, left, right)
        if k < p:
            right = p
        elif k > p + 1:
            left = p + 1
        else:
            return
        if right - left > span - (span >> 3):
            bad_splits += 1


@numba.njit(cache=True, error_model="numpy")  # noqa: TID251
def _compute_row_proportions(
    buf: NDArray[np.float64],
    k: int,
    eff_vars: int,
    ns_sorted: NDArray[np.int64],
    out_row: NDArray[np.float64],
) -> None:
    row_sum = 0.0
    n_neg = 0
    for p in range(k):
        vf = buf[p]
        row_sum += vf
        if vf < 0.0:
            n_neg += 1
    if np.isnan(row_sum):
        out_row[:] = np.nan
        return

    n_nonneg = k - n_neg
    n_imp = max(0, eff_vars - k) if n_neg > 0 else 0
    n_ns = ns_sorted.size
    if n_ns > 16:
        nj = max(0, int(ns_sorted[n_ns - 1]))
        max_lim = min(k, max(min(nj, n_nonneg), nj - n_imp))
        if 0 < max_lim < k:
            _introselect_desc(buf, 0, k, max_lim)
        if max_lim > 1:
            _heapsort_desc(buf[:max_lim])
    else:
        right = k
        for j in range(n_ns - 1, -1, -1):
            nj = max(0, int(ns_sorted[j]))
            lim = min(k, max(min(nj, n_nonneg), nj - n_imp))
            if 0 < lim < right:
                _introselect_desc(buf, 0, right, lim)
                right = lim

    acc = 0.0
    prev = 0
    for j in range(n_ns):
        nj = max(0, int(ns_sorted[j]))
        lim = min(k, max(min(nj, n_nonneg), nj - n_imp))
        for p in range(prev, lim):
            acc += buf[p]
        out_row[j] = acc / row_sum
        prev = lim


@njit
def _top_segment_proportions_sparse_csr(
    data: np.ndarray,
    indptr: np.ndarray,
    ns: np.ndarray,
    *,
    n_chunks: int,
    n_vars: int,
) -> NDArray[np.float64]:
    ns_sorted = np.sort(ns.astype(np.int64))
    n_obs = indptr.size - 1
    n_ns = ns_sorted.size
    values = np.empty((n_obs, n_ns), dtype=np.float64)
    if n_obs == 0 or n_ns == 0:
        return values

    max_nnz = 0
    for i in range(n_obs):
        max_nnz = max(max_nnz, int(indptr[i + 1] - indptr[i]))
    if max_nnz == 0:
        values[:] = np.nan
        return values

    eff_vars = n_vars if n_vars > 0 else max(max_nnz, int(ns_sorted[n_ns - 1]))
    for t in numba.prange(n_chunks):
        buf = np.empty(max_nnz, dtype=np.float64)
        row_start = t * n_obs // n_chunks
        row_end = (t + 1) * n_obs // n_chunks
        for i in range(row_start, row_end):
            start = indptr[i]
            end = indptr[i + 1]
            k = int(end - start)
            if k == 0:
                values[i, :] = np.nan
                continue
            for p in range(k):
                buf[p] = np.float64(data[start + p])
            _compute_row_proportions(buf, k, eff_vars, ns_sorted, values[i])
    return values


def top_segment_proportions_sparse_csr(
    data: np.ndarray,
    indptr: np.ndarray,
    ns: np.ndarray,
    *,
    n_vars: int = -1,
) -> NDArray[np.float64]:
    """Calculate cumulative top-n proportions for CSR row segments."""
    n_obs = indptr.size - 1
    on_worker = threading.current_thread() is not threading.main_thread()
    n_chunks = (
        1 if on_worker else min(numba.get_num_threads() * 4, max(1, (n_obs + 15) // 16))
    )
    return _top_segment_proportions_sparse_csr(
        data, indptr, ns, n_chunks=n_chunks, n_vars=n_vars
    )
