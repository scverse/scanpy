from __future__ import annotations

from collections.abc import Mapping
from functools import singledispatch, wraps
from typing import TYPE_CHECKING, NamedTuple, TypedDict

import numba
import numpy as np
import pandas as pd
from fast_array_utils import stats
from fast_array_utils.numba import njit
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

from .._compat import CSBase, CSCBase, CSRBase, DaskArray, warn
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


@njit
def _csr_nnz_only(indptr, indices, obs_nnz, var_nnz):
    for i in range(obs_nnz.shape[0]):
        obs_nnz[i] = indptr[i + 1] - indptr[i]
    for k in range(indices.shape[0]):
        var_nnz[indices[k]] += 1


@njit
def _csr_nnz_and_qc_nonzero(
    indptr, indices, data, qc_bits, *, obs_nnz, var_nnz, qc_sums
):
    n_obs = obs_nnz.shape[0]
    n_qc = qc_sums.shape[0]
    for i in range(n_obs):
        start, end = indptr[i], indptr[i + 1]
        obs_nnz[i] = end - start
        for k in range(start, end):
            j = indices[k]
            var_nnz[j] += 1
            bits = np.uint64(qc_bits[j])
            if bits != 0:
                v = data[k]
                for q in range(n_qc):
                    if (bits >> np.uint64(q)) & np.uint64(1):
                        qc_sums[q, i] += v


@njit
def _csr_nnz_and_qc_with_zero(
    indptr, indices, data, qc_bits, *, obs_nnz, var_nnz, qc_sums
):
    n_obs = obs_nnz.shape[0]
    n_qc = qc_sums.shape[0]
    for i in range(n_obs):
        start, end = indptr[i], indptr[i + 1]
        nz = 0
        for k in range(start, end):
            v = data[k]
            if v == 0:
                continue
            j = indices[k]
            nz += 1
            var_nnz[j] += 1
            if n_qc > 0:
                bits = np.uint64(qc_bits[j])
                if bits != 0:
                    for q in range(n_qc):
                        if (bits >> np.uint64(q)) & np.uint64(1):
                            qc_sums[q, i] += v
        obs_nnz[i] = nz


def _csr_nnz_and_qc(
    indptr, indices, data, qc_bits, *, has_zero, obs_nnz, var_nnz, qc_sums
):
    if not has_zero and qc_sums.shape[0] == 0:
        _csr_nnz_only(indptr, indices, obs_nnz, var_nnz)
    elif not has_zero:
        _csr_nnz_and_qc_nonzero(
            indptr,
            indices,
            data,
            qc_bits,
            obs_nnz=obs_nnz,
            var_nnz=var_nnz,
            qc_sums=qc_sums,
        )
    else:
        _csr_nnz_and_qc_with_zero(
            indptr,
            indices,
            data,
            qc_bits,
            obs_nnz=obs_nnz,
            var_nnz=var_nnz,
            qc_sums=qc_sums,
        )


@njit
def _csc_nnz_and_qc(
    indptr, indices, data, qc_bits, *, has_zero, obs_nnz, var_nnz, qc_sums
):
    n_vars = var_nnz.shape[0]
    n_qc = qc_sums.shape[0]
    for j in range(n_vars):
        start, end = indptr[j], indptr[j + 1]
        bits = np.uint64(qc_bits[j]) if n_qc > 0 else np.uint64(0)
        if not has_zero and bits == 0:
            var_nnz[j] = end - start
            for k in range(start, end):
                obs_nnz[indices[k]] += 1
        else:
            nz = 0
            for k in range(start, end):
                v = data[k]
                if has_zero and v == 0:
                    continue
                i = indices[k]
                nz += 1
                obs_nnz[i] += 1
                if bits != 0:
                    for q in range(n_qc):
                        if (bits >> np.uint64(q)) & np.uint64(1):
                            qc_sums[q, i] += v
            var_nnz[j] = nz


def _sparse_qc_stats(x: CSRBase | CSCBase, qc_masks: dict[str, NDArray[np.bool]]):
    """Compute obs/var nnz, sums, and qc_var sums for CSR/CSC without slicing copies."""
    n_qc = len(qc_masks)
    if (
        n_qc > 64
        or not (
            np.issubdtype(x.dtype, np.integer)
            or x.dtype in (np.float32, np.float64, np.bool)
        )
        or any(not np.issubdtype(m.dtype, np.bool) for m in qc_masks.values())
    ):
        return None
    x.sum_duplicates()
    n_obs, n_vars = x.shape
    obs_sum = stats.sum(x, axis=1)
    var_sum = stats.sum(x, axis=0)
    has_zero = not bool(x.data.all())
    if n_qc == 0:
        qc_bits = np.empty(0, dtype=np.uint8)
    else:
        bits_dtype = np.uint8 if n_qc <= 8 else np.uint64
        qc_bits = np.zeros(n_vars, dtype=bits_dtype)
        for q, mask in enumerate(qc_masks.values()):
            qc_bits |= np.asarray(mask, dtype=np.bool).astype(bits_dtype) << bits_dtype(
                q
            )
    qc_sums = np.zeros((n_qc, n_obs), dtype=obs_sum.dtype)
    if isinstance(x, CSRBase):
        obs_nnz = np.empty(n_obs, dtype=x.indptr.dtype)
        var_nnz = np.zeros(n_vars, dtype=np.int32 if n_obs < 2**31 else np.int64)
        _csr_nnz_and_qc(
            x.indptr,
            x.indices,
            x.data,
            qc_bits,
            has_zero=has_zero,
            obs_nnz=obs_nnz,
            var_nnz=var_nnz,
            qc_sums=qc_sums,
        )
        var_nnz = var_nnz.astype(np.int64, copy=False)
    else:
        var_nnz = np.empty(n_vars, dtype=x.indptr.dtype)
        obs_nnz = np.zeros(n_obs, dtype=np.int32 if n_vars < 2**31 else np.int64)
        _csc_nnz_and_qc(
            x.indptr,
            x.indices,
            x.data,
            qc_bits,
            has_zero=has_zero,
            obs_nnz=obs_nnz,
            var_nnz=var_nnz,
            qc_sums=qc_sums,
        )
        obs_nnz = obs_nnz.astype(np.int64, copy=False)
    qc_totals = {name: qc_sums[q] for q, name in enumerate(qc_masks)}
    return (obs_nnz, obs_sum, qc_totals), (var_nnz, var_sum)


def _obs_counts(x, precomputed):
    if precomputed is not None:
        return precomputed
    return materialize_as_ndarray(axis_nnz(x, axis=1)), stats.sum(x, axis=1), None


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
    _precomputed=None,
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
    obs_nnz, total_counts, qc_totals = _obs_counts(x, _precomputed)
    obs_metrics[f"n_{var_type}_by_{expr_type}"] = obs_nnz
    if log1p:
        obs_metrics[f"log1p_n_{var_type}_by_{expr_type}"] = np.log1p(
            obs_metrics[f"n_{var_type}_by_{expr_type}"]
        )
    obs_metrics[f"total_{expr_type}"] = total_counts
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
    qc_iter = (
        qc_totals.items()
        if qc_totals is not None
        else (
            (qc_var, stats.sum(x[:, mask], axis=1))
            for qc_var, mask in _qc_masks(adata, qc_vars).items()
        )
    )
    for qc_var, qc_total in qc_iter:
        obs_metrics[f"total_{expr_type}_{qc_var}"] = qc_total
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
    _precomputed=None,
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
    if _precomputed is not None:
        var_nnz, total_counts = _precomputed
    else:
        var_nnz, total_counts = materialize_as_ndarray((
            axis_nnz(x, axis=0),
            stats.sum(x, axis=0),
        ))
    mean_counts = (
        total_counts / x.shape[0]
        if x.shape[0] > 0
        else materialize_as_ndarray(stats.mean(x, axis=0))
    )
    var_metrics[f"n_cells_by_{expr_type}"] = var_nnz
    var_metrics[f"mean_{expr_type}"] = mean_counts
    if log1p:
        var_metrics[f"log1p_mean_{expr_type}"] = np.log1p(
            var_metrics[f"mean_{expr_type}"]
        )
    var_metrics[f"pct_dropout_by_{expr_type}"] = (
        1 - var_metrics[f"n_cells_by_{expr_type}"] / x.shape[0]
    ) * 100
    var_metrics[f"total_{expr_type}"] = total_counts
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
    sparse_stats = None
    if isinstance(x, CSRBase | CSCBase):
        if percent_top:
            x.eliminate_zeros()
        sparse_stats = _sparse_qc_stats(x, _qc_masks(adata, qc_vars))
    elif isinstance(x, CSBase):
        x.eliminate_zeros()
    obs_pre, var_pre = sparse_stats if sparse_stats is not None else (None, None)

    obs_metrics = describe_obs(
        adata,
        expr_type=expr_type,
        var_type=var_type,
        qc_vars=qc_vars,
        percent_top=percent_top,
        inplace=False,
        x=x,
        log1p=log1p,
        _precomputed=obs_pre,
    )
    var_metrics = describe_var(
        adata,
        expr_type=expr_type,
        var_type=var_type,
        inplace=False,
        x=x,
        log1p=log1p,
        _precomputed=var_pre,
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
def _(mtx: CSBase | sparse.coo_matrix, ns: Collection[int]) -> DaskArray:
    if not isinstance(mtx, CSRBase):
        mtx = mtx.tocsr()
    return top_segment_proportions_sparse_csr(mtx.data, mtx.indptr, np.array(ns))


@njit
def top_segment_proportions_sparse_csr(data, indptr, ns):
    # work around https://github.com/numba/numba/issues/5056
    indptr = indptr.astype(np.int64)
    ns = ns.astype(np.int64)
    ns = np.sort(ns)
    maxidx = ns[-1]
    sums = np.zeros((indptr.size - 1), dtype=np.float64)
    values = np.zeros((indptr.size - 1, len(ns)), dtype=np.float64)
    # Just to keep it simple, as a dense matrix
    partitioned = np.zeros((indptr.size - 1, maxidx), dtype=data.dtype)
    for i in numba.prange(indptr.size - 1):
        start, end = indptr[i], indptr[i + 1]
        sums[i] = np.sum(data[start:end])
        if end - start <= maxidx:
            partitioned[i, : end - start] = data[start:end]
        elif (end - start) > maxidx:
            partitioned[i, :] = -(np.partition(-data[start:end], maxidx))[:maxidx]
        partitioned[i, :] = np.partition(partitioned[i, :], maxidx - ns)
    partitioned = partitioned[:, ::-1][:, : ns[-1]]
    acc = np.zeros((indptr.size - 1), dtype=np.float64)
    prev = 0
    # can’t use enumerate due to https://github.com/numba/numba/issues/2625
    for j in range(ns.size):
        acc += partitioned[:, prev : ns[j]].sum(axis=1)
        values[:, j] = acc
        prev = ns[j]
    return values / sums.reshape((indptr.size - 1, 1))
