"""Simple Preprocessing Functions.

Compositions of these functions are found in sc.preprocess.recipes.
"""

from __future__ import annotations

import operator
from contextlib import AbstractContextManager
from dataclasses import dataclass, field
from functools import reduce, singledispatch
from typing import TYPE_CHECKING, overload

import numba
import numpy as np
import pandas as pd
from anndata import AnnData
from array_api_compat import array_namespace
from fast_array_utils import stats
from fast_array_utils.conv import to_dense
from fast_array_utils.numba import njit
from fast_array_utils.types import HasArrayNamespace
from numpy._typing._array_like import NDArray
from pandas.api.types import CategoricalDtype
from scverse_misc import Deprecation, deprecated_arg
from sklearn.utils import check_array

from .. import logging as logg
from .._compat import CSBase, CSRBase, DaskArray
from .._docs import doc_out, doc_ref_compat, doc_rng, doc_use
from .._settings import settings
from .._utils import (
    _doc_params,
    _numba_thread_limit,
    _resolve_axis,
    check_array_function_arguments,
    expose_dispatch,
    is_backed_type,
    raise_not_implemented_error_if_backed_type,
    sanitize_anndata,
    view_to_actual,
)
from .._utils.random import (
    _accepts_legacy_random_state,
    _if_legacy_apply_global,
    _LegacyRng,
)
from ..get._out import (
    _dest,
    _legacy_out,
    _out_key,
    _use_dest,
    _write_out,
    deprecated_copy,
)
from ..get._types import AdRef
from ..get._use import (
    _check_mask,
    _get_arr,
    _get_vec,
    _obs_df,
    _ref_arg,
    _resolve_obs,
)
from ._distributed import materialize_as_ndarray

if TYPE_CHECKING:
    from collections.abc import Collection, Sequence
    from numbers import Number
    from typing import Literal, Self

    from numpy.typing import NDArray

    from .._utils.random import RNGLike, SeedLike
    from ..get._types import Mask, RepAcc, VecRef


@deprecated_arg(
    "inplace", Deprecation("1.13.0", "Use `out=True` instead of `inplace=False`.")
)
def filter_cells(
    data: AnnData | CSBase | np.ndarray | DaskArray,
    *,
    min_counts: int | None = None,
    min_genes: int | None = None,
    max_counts: int | None = None,
    max_genes: int | None = None,
    out: VecRef | bool = False,
    copy: bool = False,
    # deprecated
    inplace: bool = True,
) -> AnnData | tuple[np.ndarray, np.ndarray] | None:
    """Filter cell outliers based on counts and numbers of genes expressed.

    For instance, only keep cells with at least `min_counts` counts or
    `min_genes` genes expressed. This is to filter measurement outliers,
    i.e. “unreliable” observations.

    Only provide one of the optional parameters `min_counts`, `min_genes`,
    `max_counts`, `max_genes` per call.

    Parameters
    ----------
    data
        The (annotated) data matrix of shape `n_obs` × `n_vars`.
        Rows correspond to cells and columns to genes.
    min_counts
        Minimum number of counts required for a cell to pass filtering.
    min_genes
        Minimum number of genes expressed required for a cell to pass filtering.
    max_counts
        Maximum number of counts required for a cell to pass filtering.
    max_genes
        Maximum number of genes expressed required for a cell to pass filtering.
    out
        Where to write the counts per cell (see below), e.g. `A.obs['n_genes']`.
        If :data:`True`, return the mask and counts instead of subsetting `data` and writing them.
        If :data:`False`, they are written to `.obs['n_counts']` or `.obs['n_genes']`,
        depending on what was thresholded.
    copy
        Return a filtered copy instead of subsetting `data` in place.
    inplace
        Perform computation inplace or return result.

    Returns
    -------
    Depending on `out`, returns the following arrays or directly subsets
    and annotates the data matrix:

    cells_subset
        Boolean index mask that does filtering. `True` means that the
        cell is kept. `False` means the cell is removed.
    number_per_cell
        Depending on what was thresholded (`counts` or `genes`),
        the array stores `n_counts` or `n_genes` per cell.

    .. array-support:: pp.filter_cells

    Examples
    --------
    >>> import scanpy as sc
    >>> adata = sc.datasets.krumsiek11()  # doctest: +ELLIPSIS
    UserWarning: Observation names are not unique. To make them unique, call `.obs_names_make_unique`.
        ...
    >>> adata.obs_names_make_unique()
    >>> adata.n_obs
    640
    >>> adata.var_names.tolist()  # doctest: +NORMALIZE_WHITESPACE
    ['Gata2', 'Gata1', 'Fog1', 'EKLF', 'Fli1', 'SCL',
     'Cebpa', 'Pu.1', 'cJun', 'EgrNab', 'Gfi1']
    >>> # add some true zeros
    >>> adata.X[adata.X < 0.3] = 0
    >>> # simply compute the number of genes per cell
    >>> sc.pp.filter_cells(adata, min_genes=0)
    >>> adata.n_obs
    640
    >>> int(adata.obs["n_genes"].min())
    1
    >>> # filter manually
    >>> adata_copy = adata[adata.obs["n_genes"] >= 3]
    >>> adata_copy.n_obs
    554
    >>> int(adata_copy.obs["n_genes"].min())
    3
    >>> # actually do some filtering
    >>> sc.pp.filter_cells(adata, min_genes=3)
    >>> adata.n_obs
    554
    >>> int(adata.obs["n_genes"].min())
    3

    """
    out = _legacy_out(out, "inplace", None if inplace else True)
    n_given_options = sum(
        option is not None for option in [min_genes, min_counts, max_genes, max_counts]
    )
    if n_given_options != 1:
        msg = (
            "Provide exactly one of the optional parameters `min_counts`, "
            "`min_genes`, `max_counts`, `max_genes` per call."
        )
        raise ValueError(msg)
    if isinstance(data, AnnData):
        raise_not_implemented_error_if_backed_type(data.X, "filter_cells")
        adata = data.copy() if copy else data
        cell_subset, number = materialize_as_ndarray(
            filter_cells(
                adata.X,
                min_counts=min_counts,
                min_genes=min_genes,
                max_counts=max_counts,
                max_genes=max_genes,
            ),
        )
        col = "n_counts" if min_genes is None and max_genes is None else "n_genes"
        key = _out_key(out, None, kind="obs", default=col)
        if key is True:
            return cell_subset, number
        adata.obs[key] = number
        adata._inplace_subset_obs(cell_subset)
        return adata if copy else None

    min_number = min_counts if min_genes is None else min_genes
    max_number = max_counts if max_genes is None else max_genes
    number_per_cell = stats.sum(
        data if min_genes is None and max_genes is None else data > 0, axis=1
    )
    if min_number is not None:
        cell_subset = number_per_cell >= min_number
    if max_number is not None:
        cell_subset = number_per_cell <= max_number

    s = stats.sum(~cell_subset)
    if s > 0:
        msg = f"filtered out {s} cells that have "
        if min_genes is not None or min_counts is not None:
            msg += "less than "
            msg += (
                f"{min_genes} genes expressed"
                if min_counts is None
                else f"{min_counts} counts"
            )
        if max_genes is not None or max_counts is not None:
            msg += "more than "
            msg += (
                f"{max_genes} genes expressed"
                if max_counts is None
                else f"{max_counts} counts"
            )
        logg.info(msg)
    return cell_subset, number_per_cell


def _filter_genes_array(
    data: CSBase | np.ndarray | DaskArray,
    *,
    min_number: int | None,
    max_number: int | None,
    count_cells: bool,
    batches: pd.Categorical | None = None,
) -> tuple[np.ndarray | DaskArray, np.ndarray | DaskArray]:
    x = data > 0 if count_cells else data
    if batches is None or len(batches.categories) == 0:
        number_per_gene = stats.sum(x, axis=0)
        gene_subset = (
            number_per_gene >= min_number
            if min_number is not None
            else number_per_gene <= max_number
        )
        return gene_subset, number_per_gene

    batch_numbers = [
        stats.sum(x[batches.codes == code], axis=0)
        for code in range(len(batches.categories))
    ]
    batch_masks = [
        n >= min_number if min_number is not None else n <= max_number
        for n in batch_numbers
    ]
    return reduce(operator.and_, batch_masks), reduce(operator.add, batch_numbers)


def _log_filtered_genes(
    gene_subset: np.ndarray | DaskArray,
    *,
    min_counts: int | None = None,
    min_cells: int | None = None,
    max_counts: int | None = None,
    max_cells: int | None = None,
    batch: AdRef | str | None = None,
) -> None:
    s = stats.sum(~gene_subset)
    if s > 0:
        msg = f"filtered out {s} genes that are detected "
        if min_cells is not None or min_counts is not None:
            msg += "in less than "
            msg += (
                f"{min_cells} cells" if min_counts is None else f"{min_counts} counts"
            )
        if max_cells is not None or max_counts is not None:
            msg += "in more than "
            msg += (
                f"{max_cells} cells" if max_counts is None else f"{max_counts} counts"
            )
        if batch is not None:
            msg += f" in at least one batch of {batch!r}"
        logg.info(msg)


@deprecated_arg(
    "inplace", Deprecation("1.13.0", "Use `out=True` instead of `inplace=False`.")
)
def filter_genes(
    data: AnnData | CSBase | np.ndarray | DaskArray,
    *,
    min_counts: int | None = None,
    min_cells: int | None = None,
    max_counts: int | None = None,
    max_cells: int | None = None,
    batch: AdRef | str | None = None,
    out: VecRef | bool = False,
    copy: bool = False,
    # deprecated
    inplace: bool = True,
) -> AnnData | tuple[np.ndarray, np.ndarray] | None:
    r"""Filter genes based on number of cells or counts.

    Keep genes that have at least `min_counts` counts or are expressed in at
    least `min_cells` cells or have at most `max_counts` counts or are expressed
    in at most `max_cells` cells. If `batch` is provided, the threshold must be
    satisfied in every batch.

    Only provide one of the optional parameters `min_counts`, `min_cells`,
    `max_counts`, `max_cells` per call.

    .. array-support:: pp.filter_genes

    Parameters
    ----------
    data
        An annotated data matrix of shape `n_obs` × `n_vars`. Rows correspond
        to cells and columns to genes.
    min_counts
        Minimum number of counts required for a gene to pass filtering.
    min_cells
        Minimum number of cells expressed required for a gene to pass filtering.
    max_counts
        Maximum number of counts required for a gene to pass filtering.
    max_cells
        Maximum number of cells expressed required for a gene to pass filtering.
    batch
        The annotation that differentiates among experiments/batches,
        e.g. `A.obs['batch']`.
        :class:`str`\ s are :meth:`anndata.acc.AdAcc.resolve`\ d, e.g. `'obs.batch'`.
        If provided, a gene is kept only if it satisfies the threshold in every batch.
        Only valid when `data` is an :class:`~anndata.AnnData`.
    out
        Where to write the counts per gene (see below), e.g. `A.var['n_cells']`.
        If :data:`True`, return the mask and counts instead of subsetting `data` and writing them.
        If :data:`False`, they are written to `.var['n_counts']` or `.var['n_cells']`,
        depending on what was thresholded.
    copy
        Return a filtered copy instead of subsetting `data` in place.
    inplace
        Perform computation inplace or return result.

    Returns
    -------
    Depending on `out`, returns the following arrays or directly subsets
    and annotates the data matrix

    gene_subset
        Boolean index mask that does filtering. `True` means that the
        gene is kept. `False` means the gene is removed.
    number_per_gene
        Depending on what was thresholded (`counts` or `cells`), the array stores
        `n_counts` or `n_cells` per gene.

    """
    out = _legacy_out(out, "inplace", None if inplace else True)
    n_given_options = sum(
        option is not None for option in [min_cells, min_counts, max_cells, max_counts]
    )
    if n_given_options != 1:
        msg = (
            "Provide exactly one of the optional parameters `min_counts`, "
            "`min_cells`, `max_counts`, `max_cells` per call."
        )
        raise ValueError(msg)

    min_number = min_counts if min_cells is None else min_cells
    max_number = max_counts if max_cells is None else max_cells
    count_cells = min_cells is not None or max_cells is not None

    if isinstance(data, AnnData):
        raise_not_implemented_error_if_backed_type(data.X, "filter_genes")
        batches: pd.Categorical | None = None
        if batch is not None:
            batches = pd.Categorical(
                _get_vec(data, batch, dim="obs")
            ).remove_unused_categories()
            if n_missing := int((batches.codes < 0).sum()):
                msg = (
                    f"Batch vector {batch!r} has missing values in "
                    f"{n_missing} cells. Drop those cells or assign them to a batch."
                )
                raise ValueError(msg)
        adata = data.copy() if copy else data
        gene_subset, number = materialize_as_ndarray(
            _filter_genes_array(
                adata.X,
                min_number=min_number,
                max_number=max_number,
                count_cells=count_cells,
                batches=batches,
            )
        )
        _log_filtered_genes(
            gene_subset,
            min_cells=min_cells,
            min_counts=min_counts,
            max_cells=max_cells,
            max_counts=max_counts,
            batch=batch,
        )
        col = "n_cells" if count_cells else "n_counts"
        key = _out_key(out, None, kind="var", default=col)
        if key is True:
            return gene_subset, number
        adata.var[key] = number
        adata._inplace_subset_var(gene_subset)
        return adata if copy else None

    check_array_function_arguments(batch=batch)
    gene_subset, number_per_gene = _filter_genes_array(
        data,
        min_number=min_number,
        max_number=max_number,
        count_cells=count_cells,
    )
    _log_filtered_genes(
        gene_subset,
        min_cells=min_cells,
        min_counts=min_counts,
        max_cells=max_cells,
        max_counts=max_counts,
    )
    return gene_subset, number_per_gene


@singledispatch
def _log1p(data, *, base: Number | None = None, copy: bool = False):
    """Dispatch on array kind. `AnnData` goes to `log1p_anndata`, see `log1p`."""
    return log1p_array(data, copy=copy, base=base)


@_doc_params(
    use=doc_use("Which matrix to logarithmize."),
    out=doc_out(),
)
@expose_dispatch(_log1p)
@deprecated_arg("layer", Deprecation("1.13.0", "Use `use`/`out` instead."))
@deprecated_arg("obsm", Deprecation("1.13.0", "Use `use`/`out` instead."))
@deprecated_copy
def log1p(
    data: AnnData | np.ndarray | CSBase,
    *,
    base: Number | None = None,
    use: RepAcc | str | None = None,
    out: RepAcc | str | bool = False,
    chunked: bool | None = None,
    chunk_size: int | None = None,
    # deprecated
    copy: bool = False,
    layer: str | None = None,
    obsm: str | None = None,
) -> AnnData | np.ndarray | CSBase | None:
    r"""Logarithmize the data matrix.

    Computes :math:`X = \log(X + 1)`,
    where :math:`log` denotes the natural logarithm unless a different base is given.

    .. array-support:: pp.log1p

    Parameters
    ----------
    data
        The (annotated) data matrix of shape `n_obs` × `n_vars`.
        Rows correspond to cells and columns to genes.
    base
        Base of the logarithm. Natural logarithm is used by default.
    {use}
    {out}
    chunked
        Process the data matrix in chunks, which will save memory.
        Applies only to :class:`~anndata.AnnData`.
    chunk_size
        `n_obs` of the chunks to process the data in.
    copy
        Whether to return a modified copy instead of modifying `adata` in place.

    Returns
    -------
    Returns `None` if the result was written, else the logarithmized matrix.

    """
    # validated here, before dispatch, so array input gets these messages too
    if not isinstance(data, AnnData):
        check_array_function_arguments(
            chunked=chunked, chunk_size=chunk_size, layer=layer, obsm=obsm, use=use
        )
        if out is not False:
            msg = "Argument `out` is only valid if an AnnData object is passed."
            raise TypeError(msg)
        return _log1p(data, copy=copy, base=base)
    return log1p_anndata(
        data,
        base=base,
        use=use,
        out=out,
        chunked=bool(chunked),
        chunk_size=chunk_size,
        layer=layer,
        obsm=obsm,
    )


@_log1p.register(CSBase)
def log1p_sparse(x: CSBase, *, base: Number | None = None, copy: bool = False):
    x = check_array(
        x, accept_sparse=("csr", "csc"), dtype=(np.float64, np.float32), copy=copy
    )
    x.data = _log1p(x.data, copy=False, base=base)
    return x


@_log1p.register(np.ndarray)
@_log1p.register(DaskArray)
def log1p_array(
    x: np.ndarray | DaskArray, *, base: Number | None = None, copy: bool = False
):
    # Can force arrays to be np.ndarrays, but would be useful to not
    # X = check_array(X, dtype=(np.float64, np.float32), ensure_2d=False)
    if copy:
        x = x.astype(float) if not np.issubdtype(x.dtype, np.floating) else x.copy()
    elif not (np.issubdtype(x.dtype, np.floating) or np.issubdtype(x.dtype, complex)):
        x = x.astype(float)
    np.log1p(x, out=x)
    if base is not None:
        np.divide(x, np.log(base), out=x)
    return x


@_log1p.register(HasArrayNamespace)
def log1p_array_api(x, *, base: Number | None = None, copy: bool = False):
    xp = array_namespace(x)
    result = xp.log1p(x)
    if base is not None:
        result = result / float(xp.log(base))
    return result


@_log1p.register(AnnData)
def log1p_anndata(
    adata: AnnData,
    *,
    base: Number | None = None,
    use: RepAcc | str | None = None,
    out: RepAcc | str | bool = False,
    chunked: bool = False,
    chunk_size: int | None = None,
    layer: str | None = None,
    obsm: str | None = None,
) -> np.ndarray | CSBase | None:
    use = _resolve_obs(use)
    # `uns["log1p"]` marks `adata.X` as transformed, so only warn when reading it,
    # and only set it when writing to it.
    reads_x = _use_dest(use, layer=layer, obsm=obsm) == {}
    writes_x = chunked or (
        reads_x if out is False else not isinstance(out, bool) and _dest(out) == {}
    )
    if reads_x and "log1p" in adata.uns:
        logg.warning("adata.X seems to be already log-transformed.")

    view_to_actual(adata)

    if chunked:
        if (layer is not None) or (obsm is not None) or (use is not None):
            msg = (
                "Currently cannot perform chunked operations on arrays not stored in X."
            )
            raise NotImplementedError(msg)
        if out is not False:
            msg = "Currently cannot perform chunked operations with `out`."
            raise NotImplementedError(msg)
        if adata.isbacked and adata.file._filemode != "r+":
            msg = "log1p is not implemented for backed AnnData with backed mode not r+"
            raise NotImplementedError(msg)
        for chunk, start, end in adata.chunked_X(chunk_size):
            adata.X[start:end] = _log1p(chunk, base=base, copy=False)
    else:
        x = _get_arr(adata, use, layer=layer, obsm=obsm)
        if is_backed_type(x):
            msg = f"log1p is not implemented for matrices of type {type(x)}"
            if layer is not None or use is not None:
                msg = f"{msg} from layers"
                raise NotImplementedError(msg)
            msg = f"{msg} without `chunked=True`"
            raise NotImplementedError(msg)
        # log1p is in-place, so leave the source alone unless we write back over it
        x = _log1p(x, copy=out is not False, base=base)
        if (
            unwritten := _write_out(adata, x, out=out, use=use, layer=layer, obsm=obsm)
        ) is not None:
            return unwritten

    if writes_x:
        adata.uns["log1p"] = {"base": base}
    return None


@_doc_params(
    use=doc_use("Which matrix to take the square root of.", legacy=()),
    out=doc_out(),
)
@deprecated_copy
def sqrt(
    data: AnnData | CSBase | np.ndarray,
    *,
    use: RepAcc | str | None = None,
    out: RepAcc | str | bool = False,
    chunked: bool = False,
    chunk_size: int | None = None,
    # deprecated
    copy: bool = False,
) -> AnnData | CSBase | np.ndarray | None:
    r"""Take square root of the data matrix.

    Computes :math:`X = \sqrt(X)`.

    Parameters
    ----------
    data
        The (annotated) data matrix of shape `n_obs` × `n_vars`.
        Rows correspond to cells and columns to genes.
    {use}
    {out}
    chunked
        Process the data matrix in chunks, which will save memory.
        Applies only to :class:`~anndata.AnnData`.
    chunk_size
        `n_obs` of the chunks to process the data in.
    copy
        Whether to return a modified copy instead of modifying `adata` in place.

    Returns
    -------
    Returns `None` if the result was written, else the square-rooted matrix.

    """
    if not isinstance(data, AnnData):
        check_array_function_arguments(use=use)
        if out is not False:
            msg = "Argument `out` is only valid if an AnnData object is passed."
            raise TypeError(msg)
        return data.sqrt() if isinstance(data, CSBase) else np.sqrt(data)
    use = _resolve_obs(use)
    if chunked:
        if use is not None or out is not False:
            msg = "Currently cannot perform chunked operations with `use` or `out`."
            raise NotImplementedError(msg)
        for chunk, start, end in data.chunked_X(chunk_size):
            data.X[start:end] = sqrt(chunk)
        return None
    x = sqrt(_get_arr(data, use))
    return _write_out(data, x, out=out, use=use)


@njit
def _subtract_category_means(
    x: NDArray[np.float64], /, codes: NDArray[np.integer], n_categories: int
) -> None:
    """Subtract each gene's per-category mean from `x` in place, in parallel over genes."""
    counts = np.zeros(n_categories, dtype=np.int64)
    for i in range(codes.shape[0]):
        counts[codes[i]] += 1
    for j in numba.prange(x.shape[1]):
        means = np.zeros(n_categories)
        for i in range(x.shape[0]):
            means[codes[i]] += x[i, j]
        for c in range(n_categories):
            means[c] /= max(counts[c], 1)  # unused categories stay 0
        for i in range(x.shape[0]):
            x[i, j] -= means[codes[i]]


@njit
def get_resid(
    data: np.ndarray,
    regressor: np.ndarray,
    coeff: np.ndarray,
) -> np.ndarray:
    for i in numba.prange(data.shape[0]):
        data[i] -= regressor[i] @ coeff
    return data


@dataclass
class _NormalizedRegressors:
    regressors: np.ndarray
    gram: np.ndarray = field(init=False)

    def __post_init__(self) -> None:
        self.regressors = self.regressors.astype(np.float64, order="C", copy=True)
        self.regressors[:, 1:] -= self.regressors[:, 1:].mean(axis=0)
        norms = np.linalg.norm(self.regressors, axis=0)
        self.regressors /= np.where(norms > 0, norms, 1.0)
        self.gram = self.regressors.T @ self.regressors

    def regress_out(self, data: np.ndarray | CSBase) -> np.ndarray:
        """Regress out via linear least squares."""
        # `get_resid` updates `data` in place, so it needs to be floating point.
        data = to_dense(data, order="C") if isinstance(data, CSBase) else data
        if np.issubdtype(data.dtype, np.integer):
            target_dtype = np.float32 if data.dtype.itemsize <= 4 else np.float64
            data = data.astype(target_dtype, order="C")
        coeff = np.linalg.solve(self.gram, self.regressors.T @ data)
        return get_resid(data, self.regressors, coeff)


def _regress_out_categorical(
    x: np.ndarray | CSBase, covariate: pd.Series, *, n_keys: int
) -> NDArray[np.float64]:
    """Regress on a single categorical variable: subtract each gene's per-category means."""
    if n_keys > 1:
        msg = (
            "If providing categorical variable, "
            "only a single one is allowed. For this one "
            "we regress on the mean for each category."
        )
        raise ValueError(msg)
    logg.debug("... regressing on per-gene means within categories")
    cat_array = covariate.cat.codes.to_numpy()
    if n_missing := int((cat_array < 0).sum()):
        msg = (
            f"Categorical covariate {covariate.name!r} has missing values in "
            f"{n_missing} cells. Drop those cells or give them a category."
        )
        raise ValueError(msg)
    x, res = _dense_f64(x)
    # regressing a gene on `[1, its per-category mean]` leaves exactly
    # its deviations from that mean
    _subtract_category_means(res, cat_array, len(covariate.cat.categories))
    _keep_constant_genes(res, x)
    return res


def _regress_out_ordinal(
    x: np.ndarray | CSBase, covariates: pd.DataFrame
) -> NDArray[np.floating]:
    """Regress on one or several ordinal variables (and an intercept) by linear least squares."""
    # add column of ones at index 0 (first column)
    covariates.insert(0, "ones", 1.0)
    normalized = _NormalizedRegressors(covariates.to_numpy())
    # non-singular matrix → shortcut
    if np.linalg.det(normalized.gram) != 0:
        return normalized.regress_out(x)
    # singular: least squares for all genes at once
    x, res = _dense_f64(x)
    # `lstsq` handles the singular design; the residuals are unique
    coeff = np.linalg.lstsq(normalized.regressors, res, rcond=None)[0]
    res -= normalized.regressors @ coeff
    _keep_constant_genes(res, x)
    return res


def _dense_f64(x: np.ndarray | CSBase) -> tuple[np.ndarray, NDArray[np.float64]]:
    """Densify `x` and return it with a float64 copy for the residuals."""
    x = to_dense(x, order="F") if isinstance(x, CSBase) else x
    # float64, as the per-gene GLM returned; one gene per column for the kernel
    return x, np.array(x, dtype=np.float64, order="F")


def _keep_constant_genes(res: NDArray[np.float64], x: np.ndarray) -> None:
    """Restore constant genes: the per-gene GLM skipped them, so they keep their values."""
    const = (x == x[0]).all(axis=0)
    res[:, const] = x[:, const]


@_doc_params(
    use=doc_use("Which matrix to regress on.", legacy=("layer",)),
    out=doc_out(),
    ref=doc_ref_compat,
)
@deprecated_arg("layer", Deprecation("1.13.0", "Use `use`/`out` instead."))
@deprecated_arg("keys", Deprecation("1.13.0", "Use `covariates` instead."))
@deprecated_copy
def regress_out(
    adata: AnnData,
    covariates: AdRef | str | Sequence[AdRef | str] | None = None,
    *,
    use: RepAcc | str | None = None,
    out: RepAcc | str | bool = False,
    n_jobs: int | None = None,
    # deprecated
    copy: bool = False,
    layer: str | None = None,
    keys: str | Sequence[str] | None = None,
) -> AnnData | np.ndarray | CSBase | None:
    """Regress out (mostly) unwanted sources of variation.

    Uses simple linear regression. This is inspired by Seurat's `regressOut`
    function in R :cite:p:`Satija2015`. Note that this function tends to overcorrect
    in certain circumstances as described in :issue:`526`.

    .. array-support:: pp.regress_out

    Parameters
    ----------
    adata
        The annotated data matrix.
    covariates
        Observation annotation(s) to regress on, e.g. `A.obs['n_counts']`. {ref}
        If empty, all of `.obs` is used.
    {use}
    {out}
    n_jobs
        Number of jobs for parallel computation.
        `None` means using :attr:`scanpy.settings.n_jobs`.
    copy
        Whether to return a modified copy instead of modifying `adata` in place.
    keys
        Names of `.obs` columns, i.e. `keys=['k']` is `covariates=[A.obs['k']]`.

    Returns
    -------
    Returns the corrected matrix if `out=True`, else `None`.
    By default overwrites the matrix `use` reads from (see `out` for others).

    """
    # `covariates` was positional before being renamed from `keys`, so keep its strings’ meaning
    keys = _ref_arg(
        covariates, keys, name="covariates", legacy_name="keys", compat=True
    )
    if keys is None:
        msg = "regress_out() missing required argument: 'covariates'"
        raise TypeError(msg)
    start = logg.info(f"regressing out {keys}")
    use = _resolve_obs(use)

    sanitize_anndata(adata)

    view_to_actual(adata)

    if isinstance(keys, str | AdRef):
        keys = [keys]
    # selected keys (if given), else all of `.obs`
    covariates = _obs_df(adata, keys) if keys else adata.obs.copy()

    x = _get_arr(adata, use, layer=layer)
    raise_not_implemented_error_if_backed_type(x, "regress_out")
    if out is not False:
        # regression is partly in-place,
        # so leave the source alone unless we write back over it
        x = x.copy()

    if isinstance(x, CSBase):
        logg.info("    sparse input is densified and may lead to high memory use")

    with _numba_thread_limit(settings.n_jobs if n_jobs is None else n_jobs):
        if keys and isinstance(
            (first := covariates.iloc[:, 0]).dtype, CategoricalDtype
        ):
            res = _regress_out_categorical(x, first, n_keys=len(keys))
        else:
            res = _regress_out_ordinal(x, covariates)

    logg.info("    finished", time=start)
    if (unwritten := _write_out(adata, res, out=out, use=use, layer=layer)) is not None:
        return unwritten
    return None


def _sample_size(
    fraction: float | None,
    n: int | None,
    *,
    old_n: int,
    replace: bool,
    axis_name: str,
) -> int:
    """Validate that exactly one of `fraction` and `n` is given, and return the number to sample."""
    match (fraction, n):
        case (None, None):
            msg = "Either `fraction` or `n` must be set."
            raise TypeError(msg)
        case (None, _):
            pass
        case (_, None):
            if fraction < 0:
                msg = f"`{fraction=}` needs to be nonnegative."
                raise ValueError(msg)
            if not replace and fraction > 1:
                msg = f"If `replace=False`, `{fraction=}` needs to be within [0, 1]."
                raise ValueError(msg)
            n = int(fraction * old_n)
            logg.debug(f"... sampled to {n} {axis_name}")
        case _:
            msg = "Providing both `fraction` and `n` is not allowed."
            raise TypeError(msg)
    return n


@overload
def sample(
    data: AnnData,
    fraction: float | None = None,
    *,
    n: int | None = None,
    rng: RNGLike | SeedLike | None = None,
    copy: Literal[False] = False,
    replace: bool = False,
    axis: Literal["obs", 0, "var", 1] = "obs",
    p: Mask | NDArray[np.floating] | None = None,
) -> None: ...
@overload
def sample(
    data: AnnData,
    fraction: float | None = None,
    *,
    n: int | None = None,
    rng: RNGLike | SeedLike | None = None,
    copy: Literal[True],
    replace: bool = False,
    axis: Literal["obs", 0, "var", 1] = "obs",
    p: Mask | NDArray[np.floating] | None = None,
) -> AnnData: ...
@overload
def sample[A: np.ndarray | CSBase | DaskArray](
    data: A,
    fraction: float | None = None,
    *,
    n: int | None = None,
    rng: RNGLike | SeedLike | None = None,
    copy: bool = False,
    replace: bool = False,
    axis: Literal["obs", 0, "var", 1] = "obs",
    p: Mask | NDArray[np.floating] | None = None,
) -> tuple[A, NDArray[np.int64]]: ...


@_doc_params(rng=doc_rng, ref=doc_ref_compat)
def sample(
    data: AnnData | np.ndarray | CSBase | DaskArray,
    fraction: float | None = None,
    *,
    n: int | None = None,
    rng: RNGLike | SeedLike | None = None,
    copy: bool = False,
    replace: bool = False,
    axis: Literal["obs", 0, "var", 1] = "obs",
    p: Mask | NDArray[np.floating] | None = None,
) -> AnnData | tuple[np.ndarray | CSBase | DaskArray, NDArray[np.int64]] | None:
    r"""Sample observations or variables with or without replacement.

    .. array-support:: pp.sample

    Parameters
    ----------
    data
        The (annotated) data matrix of shape `n_obs` × `n_vars`.
        Rows correspond to cells and columns to genes.
    fraction
        Sample to this `fraction` of the number of observations or variables.
        (All of them, even if there are `0`\ s/`False`\ s in `p`.)
        This can be larger than 1.0, if `replace=True`.
        See `axis` and `replace`.
    n
        Sample to this number of observations or variables. See `axis`.
    {rng}
    copy
        If an :class:`~anndata.AnnData` is passed,
        determines whether a copy is returned.
    replace
        If True, samples are drawn with replacement.
    axis
        Sample `obs`\ ervations (axis 0) or `var`\ iables (axis 1).
    p
        Drawing probabilities (floats) or mask (bools).
        Either an `axis`-sized array, or a reference to one, e.g. `A.obs['is_control']`.
        {ref}
        If `p` is an array of probabilities, it must sum to 1.

    Returns
    -------
    If `isinstance(data, AnnData)` and `copy=False`,
    this function returns `None`. Otherwise:

    `data[indices, :]` | `data[:, indices]` (depending on `axis`)
        If `data` is array-like or `copy=True`, returns the subset.
    `indices` : numpy.ndarray
        If `data` is array-like, also returns the indices into the original.

    """
    # parameter validation
    if not copy and isinstance(data, AnnData) and data.isbacked:
        msg = "Inplace sampling (`copy=False`) is not implemented for backed objects."
        raise NotImplementedError(msg)
    axis, axis_name = _resolve_axis(axis)
    p = _check_mask(data, p, dim=axis_name, allow_probabilities=True)
    if p is not None and p.dtype == bool:
        p = p.astype(np.float64) / p.sum()
    old_n = data.shape[axis]
    n = _sample_size(fraction, n, old_n=old_n, replace=replace, axis_name=axis_name)
    del fraction

    # actually do subsampling
    rng = np.random.default_rng(rng)
    indices = rng.choice(old_n, size=n, replace=replace, p=p)
    return _subset_sampled(data, indices, axis_name=axis_name, copy=copy)


def _subset_sampled(
    data: AnnData | np.ndarray | CSBase | DaskArray,
    indices: NDArray[np.int64],
    *,
    axis_name: Literal["obs", "var"],
    copy: bool,
) -> AnnData | tuple[np.ndarray | CSBase | DaskArray, NDArray[np.int64]] | None:
    """Subset `data` to the sampled `indices` as the overloads of :func:`sample` say."""
    # overload 1: inplace AnnData subset
    if not copy and isinstance(data, AnnData):
        if axis_name == "obs":
            data._inplace_subset_obs(indices)
        else:
            data._inplace_subset_var(indices)
        return None

    subset = data[indices] if axis_name == "obs" else data[:, indices]

    # overload 2: copy AnnData subset
    if copy and isinstance(data, AnnData):
        assert isinstance(subset, AnnData)
        return subset.to_memory() if data.isbacked else subset.copy()

    # overload 3: return array and indices
    assert isinstance(subset, np.ndarray | CSBase | DaskArray | HasArrayNamespace), (
        type(subset)
    )
    if copy:
        subset = subset.copy()
    return subset, indices


@_accepts_legacy_random_state(0)
@_doc_params(
    rng=doc_rng,
    use=doc_use("Which count matrix to downsample.", legacy=()),
    out=doc_out(),
)
@deprecated_copy
def downsample_counts(
    adata: AnnData,
    counts_per_cell: int | Collection[int] | AdRef | str | None = None,
    total_counts: int | None = None,
    *,
    rng: SeedLike | RNGLike | None = None,
    replace: bool = False,
    use: RepAcc | str | None = None,
    out: RepAcc | str | bool = False,
    # deprecated
    copy: bool = False,
) -> AnnData | np.ndarray | CSBase | None:
    r"""Downsample counts from count matrix.

    If `counts_per_cell` is specified, each cell will downsampled.
    If `total_counts` is specified, expression matrix will be downsampled to
    contain at most `total_counts`.

    .. array-support:: pp.downsample_counts

    Parameters
    ----------
    adata
        Annotated data matrix.
    counts_per_cell
        Target total counts per cell. If a cell has more than 'counts_per_cell',
        it will be downsampled to this number. Resulting counts can be specified
        on a per cell basis by passing an array.Should be an integer or integer
        ndarray with same length as number of obs, or a reference to one,
        e.g. `A.obs['target']`. :class:`str`\ s are :meth:`anndata.acc.AdAcc.resolve`\ d,
        e.g. `'obs.target'`.
    total_counts
        Target total counts. If the count matrix has more than `total_counts`
        it will be downsampled to have this number.
    {rng}
    replace
        Whether to sample the counts with replacement.
    {use}
    {out}
    copy
        Whether to return a modified copy instead of modifying `adata` in place.

    Returns
    -------
    Returns `None` if the result was written, else the downsampled count matrix.

    """
    use = _resolve_obs(use)
    x = _get_arr(adata, use)
    raise_not_implemented_error_if_backed_type(x, "downsample_counts")
    # This logic is all dispatch
    rng = np.random.default_rng(rng)
    if (total_counts is not None) is (counts_per_cell is not None):
        msg = "Must specify exactly one of `total_counts` or `counts_per_cell`."
        raise ValueError(msg)
    if out is not False:  # downsampling is in-place, so leave the source alone
        x = x.copy()
    if total_counts is not None:
        x = _downsample_total_counts(x, total_counts, rng=rng, replace=replace)
    elif counts_per_cell is not None:
        if isinstance(counts_per_cell, AdRef | str):
            counts_per_cell = _get_vec(adata, counts_per_cell, dim="obs")
        x = _downsample_per_cell(x, counts_per_cell, rng=rng, replace=replace)
    return _write_out(adata, x, out=out, use=use)


def _downsample_per_cell[T: (np.ndarray, CSBase)](
    x: T,
    /,
    counts_per_cell: int | Collection[int],
    *,
    rng: np.random.Generator,
    replace: bool,
) -> T:
    n_obs = x.shape[0]
    counts_per_cell = (
        np.full(n_obs, counts_per_cell)
        if isinstance(counts_per_cell, int)
        else np.asarray(counts_per_cell, np.int_)
    )
    if counts_per_cell.shape != (n_obs,):
        msg = (
            "If provided, 'counts_per_cell' must be either an integer, or "
            "coercible to an `np.ndarray` of length as number of observations"
            " by `np.asarray(counts_per_cell)`."
        )
        raise ValueError(msg)
    with sparse_as_csr(x) as spc:
        x = spc.x  # we only mutate x, so spc.x receives the changes
        rows = np.split(x.data, x.indptr[1:-1]) if isinstance(x, CSRBase) else x
        totals = stats.sum(x, axis=1)
        under_target = np.flatnonzero(totals > counts_per_cell)
        # when parallelizing this, the results will change due to having to spawn `rngs` (e.g. per thread)
        for rowidx in under_target:
            _downsample_array(
                rows[rowidx],
                counts_per_cell[rowidx],
                rng=rng,
                replace=replace,
                inplace=True,
            )
    return spc.x  # use x that was converted back


def _downsample_total_counts[T: (np.ndarray, CSBase)](
    x: T,
    /,
    total_counts: int,
    *,
    rng: np.random.Generator,
    replace: bool,
) -> T:
    total_counts = int(total_counts)
    total = x.sum(dtype=np.float64 if x.dtype.kind == "f" else None)
    if total < total_counts:
        return x
    with sparse_as_csr(x) as spc:
        x = spc.x  # we only mutate x, so spc.x receives the changes
        v = x.data if isinstance(x, CSBase) else x.reshape(-1)
        _downsample_array(v, total_counts, rng=rng, replace=replace, inplace=True)
        if isinstance(x, np.ndarray) and not np.shares_memory(v, x):
            x[...] = v.reshape(x.shape)
    return spc.x  # use x that was converted back


def _downsample_array(
    col: np.ndarray,
    target: int,
    *,
    rng: np.random.Generator,
    replace: bool = True,
    inplace: bool = False,
) -> np.ndarray:
    """Evenly reduce counts in cell to target amount.

    This is an internal function and has some restrictions:

    * total counts in cell must be less than target
    """
    # legacy RNGs keep sampling the retained counts for reproducibility
    complement = not replace and not isinstance(rng, _LegacyRng)
    rng = _if_legacy_apply_global(rng)
    # float32 running sums lose integer precision above 2**24
    cumcounts = col.cumsum(dtype=np.float64 if col.dtype.kind == "f" else None)
    total = np.int_(cumcounts[-1])
    if complement and target > total // 2:
        # the complement of a uniform sample without replacement is uniform too,
        # and drawing the smaller set is much cheaper
        sample = rng.choice(total, total - target, replace=False)
        sample.sort()
        discarded = _downsample_array_inner(col, cumcounts, sample, inplace=False)
        if inplace:
            col -= discarded
            return col
        return col - discarded
    sample = rng.choice(total, target, replace=replace)
    sample.sort()
    return _downsample_array_inner(col, cumcounts, sample, inplace=inplace)


# TODO: can/should this be parallelized?
@numba.njit(cache=True)  # noqa: TID251
def _downsample_array_inner(
    col: np.ndarray, cumcounts: np.ndarray, sample: np.ndarray, *, inplace: bool
) -> np.ndarray:
    if inplace:
        col[:] = 0
    else:
        col = np.zeros_like(col)
    geneptr = 0
    for count in sample:
        while count >= cumcounts[geneptr]:
            geneptr += 1
        col[geneptr] += 1
    return col


@dataclass
class sparse_as_csr[T: (np.ndarray | CSBase)](AbstractContextManager):  # noqa: N801
    """Context manager that converts to CSR while active."""

    x: T
    _original_type: type[T] = field(init=False)

    def __post_init__(self) -> None:
        self._original_type = type(self.x)
        if isinstance(self.x, CSBase) and not isinstance(self.x, CSRBase):
            self.x = self.x.tocsr()

    def __enter__(self) -> Self:
        return self

    def __exit__(self, *args: object) -> bool | None:
        if isinstance(self.x, CSBase):
            self.x.eliminate_zeros()
            if not issubclass(self._original_type, CSRBase):
                self.x = self._original_type(self.x)
