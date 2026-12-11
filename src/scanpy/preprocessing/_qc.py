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


def _check_raw_var_names(adata: AnnData, *, use_raw: bool) -> None:
    if (
        use_raw is True
        and adata.raw is not None
        and not adata.raw.var_names.equals(adata.var_names)
    ):
        msg = (
            "`use_raw=True` requires `adata.raw.var_names` to be identical to "
            "`adata.var_names`."
        )
        raise ValueError(msg)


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
    _check_raw_var_names(adata, use_raw=use_raw)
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
    _check_raw_var_names(adata, use_raw=use_raw)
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
    _check_raw_var_names(adata, use_raw=use_raw)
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
