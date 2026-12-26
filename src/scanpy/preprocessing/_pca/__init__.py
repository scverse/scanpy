from __future__ import annotations

from functools import partial
from typing import TYPE_CHECKING, Literal, NamedTuple, TypedDict, overload

import numpy as np
from anndata import AnnData
from scverse_misc import Deprecation, deprecated_arg

from ... import logging as logg
from ..._compat import CSBase, DaskArray, warn
from ..._docs import DEPR_KEY_ADDED, doc_out_multi, doc_rng, doc_use
from ..._keys import _embedding_keys
from ..._settings import Default, settings
from ..._utils import _doc_params, get_literal_vals, is_backed_type
from ..._utils.random import _accepts_legacy_random_state, _legacy_random_state
from ...get._out import _dest_key, _out_dests, _write_dests, deprecated_copy
from ...get._uns import _ref_to_uns, _use_to_uns
from ...get._use import (
    _check_mask,
    _get_arr,
    _is_multi,
    _mask_arg,
    _mask_hvg,
    _resolve_obs,
)
from .._docs import doc_mask_var
from ._compat import _pca_compat_sparse

if TYPE_CHECKING:
    from collections.abc import Container
    from collections.abc import Set as AbstractSet
    from typing import LiteralString

    import dask_ml.decomposition as dmld
    import sklearn.decomposition as skld
    from numpy.typing import DTypeLike

    from ..._utils.random import RNGLike, SeedLike
    from ...get._out import OutKind
    from ...get._types import Mask, MultiAcc, RepAcc, _SetRep
    from ._dask import PCAEighDask


type MethodDaskML = type[dmld.PCA | dmld.IncrementalPCA | dmld.TruncatedSVD]
type MethodSklearn = type[skld.PCA | skld.TruncatedSVD]

type SvdSolvPCADaskML = Literal["auto", "full", "tsqr", "randomized"]
type SvdSolvTruncatedSVDDaskML = Literal["tsqr", "randomized"]
type SvdSolvDaskML = SvdSolvPCADaskML | SvdSolvTruncatedSVDDaskML

type SvdSolvPCASparseSklearn = Literal["arpack", "covariance_eigh"]
type SvdSolvPCADenseSklearn = (
    Literal["auto", "full", "randomized"] | SvdSolvPCASparseSklearn
)
type SvdSolvTruncatedSVDSklearn = Literal["arpack", "randomized"]
type SvdSolvSkearn = (
    SvdSolvPCADenseSklearn | SvdSolvPCASparseSklearn | SvdSolvTruncatedSVDSklearn
)

type _Estimator = (
    skld.PCA
    | skld.IncrementalPCA
    | skld.TruncatedSVD
    | dmld.PCA
    | dmld.IncrementalPCA
    | dmld.TruncatedSVD
    | PCAEighDask
)

type SvdSolvPCACustom = Literal["covariance_eigh"]
type SvdSolver = SvdSolvDaskML | SvdSolvSkearn | SvdSolvPCACustom


class PcaResult[E = np.ndarray | DaskArray, L = np.ndarray](NamedTuple):
    """Outputs of :func:`~scanpy.pp.pca`."""

    embedding: E
    """PCA representation (coordinates) of the observations, shape `(n_obs, n_comps)`."""
    loadings: L
    """The principal components containing the loadings, shape `(n_vars, n_comps)`.

    If `mask` was used, rows of variables not selected by it are zero.
    If `use` is an `.obsm` array, its shape is `(n_columns, n_comps)` instead,
    and it isn’t written to `.varm` by default.
    """


class PcaOut(TypedDict, total=False):
    """Where a mapping `out` of :func:`~scanpy.pp.pca` writes each output, see :class:`~scanpy.pp.PcaResult`."""

    embedding: MultiAcc | str
    loadings: MultiAcc | str


class SvdSolverKwargs(TypedDict, total=False):
    """Additional keyword arguments forwarded to the underlying SVD solver in :func:`~scanpy.pp.pca`."""

    tol: float
    """Tolerance for singular values computed by ``svd_solver='arpack'``."""
    iterated_power: int | Literal["auto"]
    """Number of iterations for the power method computed by ``svd_solver='randomized'`` (``PCA``)."""
    n_iter: int
    """Number of iterations for randomized SVD solver (``TruncatedSVD`` when ``zero_center=False``)."""
    n_oversamples: int
    """Additional number of random vectors to sample the range of the matrix (``svd_solver='randomized'``)."""
    power_iteration_normalizer: Literal["auto", "QR", "LU", "none"]
    """Power iteration normalizer for randomized SVD solver."""


PCA_KINDS: PcaResult[set[OutKind], set[OutKind]] = PcaResult({"obsm"}, {"varm"})
"""Where `out` can write the outputs of `pp.pca`."""


def _pca_dests(
    key_added: str | Default | None, *, multi: bool = False
) -> PcaResult[_SetRep | None, _SetRep | None]:
    """Where `key_added` put the outputs of `pp.pca`.

    If `multi` (PCA ran on an `.obsm` array), the loadings went to `.uns` instead.
    """
    keys = _embedding_keys("pca", key_added)
    return PcaResult(dict(obsm=keys.obsm), None if multi else dict(varm=keys.varm))


@_doc_params(
    mask=doc_mask_var,
    rng=doc_rng,
    use=doc_use("Which matrix to run PCA on."),
    out=doc_out_multi(
        dict(
            embedding=(
                "The PCA representation. "
                "By default written to `A.obsm['X_pca']` "
                "(`A.obsm['pca']` if :attr:`scanpy.settings.preset` is "
                ":attr:`~scanpy.Preset.ScanpyV2Preview`)."
            ),
            loadings=(
                "The principal components containing the loadings. "
                "By default written to `A.varm['PCs']` "
                "(`A.varm['pca']` if :attr:`scanpy.settings.preset` is "
                ":attr:`~scanpy.Preset.ScanpyV2Preview`). "
                "If `use` points to `.obsm`, stored in the `.uns` entry instead."
            ),
        ),
        example="{'embedding': A.obsm['pca']}",
        returns=":class:`~scanpy.pp.PcaResult`",
        uns=True,
        key_added=(
            "`key_added='k'` is `out={'embedding': A.obsm['k'], 'loadings': A.varm['k']}`."
        ),
    ),
)
@_accepts_legacy_random_state(0)
@deprecated_arg("mask_var", Deprecation("1.13.0", "Use `mask` instead."))
@deprecated_arg("layer", Deprecation("1.13.0", "Use `use` instead."))
@deprecated_arg("obsm", Deprecation("1.13.0", "Use `use` instead."))
@deprecated_arg("key_added", DEPR_KEY_ADDED)
@deprecated_copy
def pca(  # noqa: PLR0913
    data: AnnData | np.ndarray | CSBase,
    n_comps: int | None = None,
    *,
    use: RepAcc | str | None = None,
    zero_center: bool = True,
    svd_solver: SvdSolver | None = None,
    svd_solver_kwargs: SvdSolverKwargs | None = None,
    chunked: bool = False,
    chunk_size: int | None = None,
    rng: SeedLike | RNGLike | None = None,
    return_info: bool = False,
    mask: Mask | Default | None = Default("adata.var.get('highly_variable')"),
    dtype: DTypeLike = "float32",
    out: MultiAcc | str | PcaOut | bool = False,
    # deprecated
    key_added: str | None = None,
    copy: bool = False,
    layer: str | None = None,
    obsm: str | None = None,
    mask_var: Mask | None = None,
) -> AnnData | PcaResult | np.ndarray | CSBase | None:
    r"""Principal component analysis :cite:p:`Pedregosa2011`.

    Computes PCA coordinates, loadings and variance decomposition.
    Uses the following implementations (and defaults for `svd_solver`):

    .. list-table::
       :header-rows: 1
       :stub-columns: 1

       - -
         - :class:`~numpy.ndarray`, :class:`~scipy.sparse.spmatrix`, or :class:`~scipy.sparse.sparray`
         - :class:`dask.array.Array`
       - - `chunked=False`, `zero_center=True`
         - sklearn :class:`~sklearn.decomposition.PCA` (`'arpack'`)
         - - *dense*: dask-ml :class:`~dask_ml.decomposition.PCA`\ [#high-mem]_ (`'auto'`)
           - *sparse* or `svd_solver='covariance_eigh'`: custom implementation (`'covariance_eigh'`)
       - - `chunked=False`, `zero_center=False`
         - sklearn :class:`~sklearn.decomposition.TruncatedSVD` (`'randomized'`)
         - dask-ml :class:`~dask_ml.decomposition.TruncatedSVD`\ [#dense-only]_ (`'tsqr'`)
       - - `chunked=True` (`zero_center` ignored)
         - sklearn :class:`~sklearn.decomposition.IncrementalPCA` (`'auto'`)
         - dask-ml :class:`~dask_ml.decomposition.IncrementalPCA`\ [#densifies]_ (`'auto'`)

    .. [#high-mem] Consider `svd_solver='covariance_eigh'` to reduce memory usage (see :issue:`dask/dask-ml#985`).
    .. [#dense-only] This implementation can not handle sparse chunks, try manually densifying them.
    .. [#densifies] This implementation densifies sparse chunks and therefore has increased memory usage.

    .. array-support:: pp.pca

    Parameters
    ----------
    data
        The (annotated) data matrix of shape `n_obs` × `n_vars`.
        Rows correspond to cells and columns to genes.
    n_comps
        Number of principal components to compute. Defaults to 50,
        or 1 - minimum dimension size of selected representation.
    {use}
    zero_center
        If `True`, compute (or approximate) PCA from covariance matrix.
        If `False`, performa a truncated SVD instead of PCA.

        Our default PCA algorithms (see `svd_solver`) support implicit zero-centering,
        and therefore efficiently operating on sparse data.
    svd_solver
        SVD solver to use.
        See table above to see which solver class is used based on `chunked` and `zero_center`,
        as well as the default solver for each class when `svd_solver=None`.

        Efficient computation of the principal components of a sparse matrix
        currently only works with the `'arpack`' or `'covariance_eigh`' solver.

        `None`
            Choose automatically based on solver class (see table above).
        `'arpack'`
            ARPACK wrapper in SciPy (:func:`~scipy.sparse.linalg.svds`).
            Not available for *dask* arrays.
        `'covariance_eigh'`
            Classic eigendecomposition of the covariance matrix, suited for tall-and-skinny matrices.
            With dask, array must be CSR or dense and chunked as `(N, adata.shape[1])`.
        `'randomized'`
            Randomized algorithm from :cite:t:`Halko2009`.
            For *dask* arrays, this will use :func:`~dask.array.linalg.svd_compressed`.
        `'auto'`
            Choose automatically depending on the size of the problem:
            Will use `'full'` for small shapes and `'randomized'` for large shapes.
        `'tsqr'`
            “tall-and-skinny QR” algorithm from :cite:t:`Benson2013`.
            Only available for dense *dask* arrays.

        .. versionchanged:: 1.9.3
           Default value changed from `'arpack'` to None.
        .. versionchanged:: 1.4.5
           Default value changed from `'auto'` to `'arpack'`.
    svd_solver_kwargs
        Additional keyword arguments forwarded to the underlying SVD solver
        (e.g., `iterated_power`, `n_oversamples`, `power_iteration_normalizer`,
        `n_iter`, `tol`). Ignored with a warning when `chunked=True` or when
        using a custom solver without solver-specific parameters.
    chunked
        If `True`, perform an incremental PCA on segments of `chunk_size`.
        Automatically zero centers and ignores settings of `zero_center`, `random_seed` and `svd_solver`.
        If `False`, perform a full PCA/truncated SVD (see `svd_solver` and `zero_center`).
        See table above for which solver class is used.
    chunk_size
        Number of observations to include in each chunk.
        Required if `chunked=True` was passed.
    {rng}
    return_info
        Only relevant when not passing an :class:`~anndata.AnnData`:
        see “Returns”.
    {mask}
    dtype
        Numpy data type string to which to convert the result.
    {out}

        Only valid if `data` is an :class:`~anndata.AnnData`.
        With `out=True`, the `.uns` entry (including the variance) is neither written nor returned,
        use array input with `return_info=True` to get it.
    copy
        If an :class:`~anndata.AnnData` is passed, determines whether a copy
        is returned. Is ignored otherwise.

    Returns
    -------
    If `data` is array-like and `return_info=False` was passed,
    this function returns the PCA representation of `data` as an
    array of the same type as the input array.
    If `return_info=True` was passed, it returns a tuple of
    the PCA representation, components, variance ratio and variance.

    Otherwise, it returns the outputs as a :class:`~scanpy.pp.PcaResult` if `out=True`, else `None`.
    By default sets the following fields (see `out` for others):

    `.obsm['X_pca']` : :class:`~scipy.sparse.csr_matrix` | :class:`~scipy.sparse.csc_matrix` | :class:`~numpy.ndarray` (shape `(adata.n_obs, n_comps)`)
        PCA representation of data.
    `.varm['PCs']` : :class:`~numpy.ndarray` (shape `(adata.n_vars, n_comps)`)
        The principal components containing the loadings *unless `use` points to `.obsm`*.
    `.uns['pca']['components']` : :class:`~numpy.ndarray` (shape `(adata.obsm[...].shape[1], n_comps)`)
        The principal components containing the loadings *when `use` points to `.obsm`*.
    `.uns['pca']['variance_ratio']` : :class:`~numpy.ndarray` (shape `(n_comps,)`)
        Ratio of explained variance.
    `.uns['pca']['variance']` : :class:`~numpy.ndarray` (shape `(n_comps,)`)
        Explained variance, equivalent to the eigenvalues of the
        covariance matrix.

    """
    logg_start = logg.info("computing PCA")
    if use is not None:
        use = _resolve_obs(use, rep=True)
    # `.obsm` columns aren’t variables, so the loadings can’t go to `.varm`
    multi = obsm is not None or _is_multi(use)
    rng = np.random.default_rng(rng)
    if (layer is not None or obsm is not None or use is not None) and chunked:
        # Current chunking implementation relies on pca being called on X
        msg = "Cannot use `use`/`layer`/`obsm` and `chunked` at the same time."
        raise NotImplementedError(msg)

    # chunked calculation is not randomized, anyways
    if svd_solver in {"auto", "randomized"} and not chunked:
        logg.info(
            "Note that scikit-learn's randomized PCA might not be exactly "
            "reproducible across different computational platforms. For exact "
            "reproducibility, choose `svd_solver='arpack'`."
        )
    return_anndata = isinstance(data, AnnData)
    adata, dests = _input_adata(
        data,
        out=out,
        key_added=key_added,
        multi=multi,
        uses_x=layer is None and obsm is None and use is None,
        chunked=chunked,
    )

    mask = _mask_arg(mask, mask_var, dim="var")
    if not isinstance(mask, Default) and mask is not None and multi:
        # `mask` selects variables, which an `.obsm` array’s columns aren’t
        msg = "Argument `mask` is incompatible with `.obsm` arrays."
        raise ValueError(msg)
    mask = None if multi and isinstance(mask, Default) else _mask_hvg(adata, mask)
    mask_param, mask_var = mask, _check_mask(adata, mask, "var")
    adata_comp = adata[:, mask_var] if mask_var is not None else adata

    x = _get_arr(adata_comp, use, layer=layer, obsm=obsm)
    if n_comps is None:
        min_dim = min(x.shape)
        n_comps = min_dim - 1 if min_dim <= settings.N_PCS else settings.N_PCS

    logg.info(f"    with {n_comps=}")

    if is_backed_type(x) and (layer is not None or obsm is not None or use is not None):
        msg = f"PCA is not implemented for matrices of type {type(x)} from layers/obsm"
        raise NotImplementedError(msg)

    x_pca, pca_ = _fit(
        adata_comp,
        x,
        n_comps,
        chunked=chunked,
        zero_center=zero_center,
        svd_solver=svd_solver,
        svd_solver_kwargs=svd_solver_kwargs,
        rng=rng,
        chunk_size=chunk_size,
    )

    if x_pca.dtype.descr != np.dtype(dtype).descr:
        x_pca = x_pca.astype(dtype)

    if not return_anndata:
        logg.info("    finished", time=logg_start)
        if return_info:
            return (
                x_pca,
                pca_.components_,
                pca_.explained_variance_ratio_,
                pca_.explained_variance_,
            )
        return x_pca

    loadings = pca_.components_.T
    if mask_var is not None and not multi:
        loadings = np.zeros(shape=(adata.n_vars, n_comps))
        loadings[mask_var] = pca_.components_.T
    vals = PcaResult(x_pca, loadings)
    if dests is True:
        logg.info("    finished", time=logg_start)
        return vals
    key, dests = dests
    keys = _embedding_keys("pca", key)
    adata.uns[keys.uns] = dict(
        params=dict(
            zero_center=zero_center,
            mask_var=_ref_to_uns(mask_param, mask_var),
            **(dict(layer=layer) if layer is not None else {}),
            **(dict(obsm=obsm) if obsm is not None else {}),
            **_use_to_uns(use, rep=False),
        ),
        variance=pca_.explained_variance_,
        variance_ratio=pca_.explained_variance_ratio_,
        **(dict(components=pca_.components_.T) if multi else {}),
    )
    _write_dests(adata, vals, dests)

    logg.info("    finished", time=logg_start)
    logg.debug(
        "and added\n"
        f"    {_dest_key(dests.embedding)!r}, the PCA coordinates (adata.obsm)\n"
        f"    {_dest_key(dests.loadings)!r}, the loadings (adata.varm)\n"
        f"    'pca_variance', the variance / eigenvalues (adata.uns[{keys.uns!r}])\n"
        f"    'pca_variance_ratio', the variance ratio (adata.uns[{keys.uns!r}])"
    )
    return None


def _input_adata(
    data: AnnData | np.ndarray | CSBase,
    *,
    out: MultiAcc | str | PcaOut | bool,
    key_added: str | None,
    multi: bool,
    uses_x: bool,
    chunked: bool,
) -> tuple[
    AnnData,
    tuple[str | Default | None, PcaResult[_SetRep | None, _SetRep | None]]
    | Literal[True]
    | None,
]:
    """Validate ``data`` and ``out``, return the AnnData to run on and the destinations (``None`` for array input)."""
    if not isinstance(data, AnnData):
        if out is not False:
            msg = "Argument `out` is only valid if an AnnData object is passed."
            raise TypeError(msg)
        return AnnData(data), None
    if uses_x and not chunked and is_backed_type(data.X):
        msg = f"PCA is not implemented for matrices of type {type(data.X)} with chunked as False"
        raise NotImplementedError(msg)
    dests = _out_dests(
        out,
        key_added,
        dests=partial(_pca_dests, multi=multi),
        kinds=PCA_KINDS,
        uns=True,
        default=Default(),
    )
    return data, dests


def _fit(
    adata_comp: AnnData,
    x: np.ndarray | CSBase | DaskArray,
    n_comps: int,
    *,
    chunked: bool,
    zero_center: bool,
    svd_solver: SvdSolver | None,
    svd_solver_kwargs: SvdSolverKwargs | None = None,
    rng: np.random.Generator,
    chunk_size: int,
) -> tuple[np.ndarray | DaskArray, _Estimator]:
    """Fit the PCA model and return the PCA representation of ``x`` and the fitted model."""
    if chunked:
        return _fit_chunked(
            adata_comp,
            x,
            n_comps,
            svd_solver=svd_solver,
            svd_solver_kwargs=svd_solver_kwargs,
            zero_center=zero_center,
            chunk_size=chunk_size,
        )
    if zero_center:
        return _fit_centered(
            x,
            n_comps,
            svd_solver=svd_solver,
            svd_solver_kwargs=svd_solver_kwargs,
            rng=rng,
        )
    return _fit_uncentered(
        x,
        n_comps,
        svd_solver=svd_solver,
        svd_solver_kwargs=svd_solver_kwargs,
        rng=rng,
    )


def _fit_chunked(
    adata_comp: AnnData,
    x: np.ndarray | CSBase | DaskArray,
    n_comps: int,
    *,
    svd_solver: SvdSolver | None,
    svd_solver_kwargs: SvdSolverKwargs | None = None,
    zero_center: bool,
    chunk_size: int,
) -> tuple[np.ndarray | DaskArray, _Estimator]:
    """Fit an incremental PCA chunk by chunk and transform ``adata_comp.X``."""
    if not zero_center or svd_solver not in {None, "arpack"}:
        logg.debug("Ignoring zero_center, rng, svd_solver")
    if svd_solver_kwargs:
        msg = f"Ignoring {svd_solver_kwargs=} when chunked=True"
        warn(msg, UserWarning)

    incremental_pca_kwargs = dict()
    if isinstance(x, DaskArray):
        from dask.array import zeros
        from dask_ml.decomposition import IncrementalPCA

        incremental_pca_kwargs["svd_solver"] = _handle_dask_ml_args(
            svd_solver, IncrementalPCA
        )
    else:
        from numpy import zeros
        from sklearn.decomposition import IncrementalPCA

    x_pca = zeros((x.shape[0], n_comps), x.dtype)

    pca_ = IncrementalPCA(n_components=n_comps, **incremental_pca_kwargs)

    for chunk, _, _ in adata_comp.chunked_X(chunk_size):
        chunk_dense = chunk.toarray() if isinstance(chunk, CSBase) else chunk
        pca_.partial_fit(chunk_dense)

    for chunk, start, end in adata_comp.chunked_X(chunk_size):
        chunk_dense = chunk.toarray() if isinstance(chunk, CSBase) else chunk
        x_pca[start:end] = pca_.transform(chunk_dense)
    return x_pca, pca_


def _fit_centered(
    x: np.ndarray | CSBase | DaskArray,
    n_comps: int,
    *,
    svd_solver: SvdSolver | None,
    svd_solver_kwargs: SvdSolverKwargs | None = None,
    rng: np.random.Generator,
) -> tuple[np.ndarray | DaskArray, _Estimator]:
    """Fit a PCA with the implicitly or explicitly zero-centered data and transform ``x``."""
    solver_kwargs = dict(svd_solver_kwargs) if svd_solver_kwargs is not None else {}
    if isinstance(x, CSBase) and svd_solver == "lobpcg":
        msg = (
            f"{svd_solver=} for sparse relies on legacy code and will not be supported in the future. "
            "Also the lobpcg solver has been observed to be inaccurate. Please use 'arpack' instead."
        )
        warn(msg, FutureWarning)
        if solver_kwargs:
            warn(f"Ignoring {svd_solver_kwargs=} when using {svd_solver=}", UserWarning)
        return _pca_compat_sparse(x, n_comps, solver=svd_solver, rng=rng)
    if not isinstance(x, DaskArray):
        from sklearn.decomposition import PCA

        svd_solver = _handle_sklearn_args(svd_solver, PCA, sparse=isinstance(x, CSBase))
        pca_ = PCA(
            n_components=n_comps,
            svd_solver=svd_solver,
            random_state=_legacy_random_state(rng),
            **solver_kwargs,
        )
    elif isinstance(x._meta, CSBase) or svd_solver == "covariance_eigh":
        from ._dask import PCAEighDask

        if svd_solver not in {None, "covariance_eigh"}:
            msg = f"Ignoring {svd_solver=} when using a sparse dask array"
            warn(msg, UserWarning)
        if solver_kwargs:
            msg = f"Ignoring {svd_solver_kwargs=} when using PCAEighDask"
            warn(msg, UserWarning)
        pca_ = PCAEighDask(n_components=n_comps)
    else:
        from dask_ml.decomposition import PCA

        svd_solver = _handle_dask_ml_args(svd_solver, PCA)
        pca_ = PCA(
            n_components=n_comps,
            svd_solver=svd_solver,
            random_state=_legacy_random_state(rng),
            **solver_kwargs,
        )
    return pca_.fit_transform(x), pca_


def _fit_uncentered(
    x: np.ndarray | CSBase | DaskArray,
    n_comps: int,
    *,
    svd_solver: SvdSolver | None,
    svd_solver_kwargs: SvdSolverKwargs | None = None,
    rng: np.random.Generator,
) -> tuple[np.ndarray | DaskArray, _Estimator]:
    """Fit a truncated SVD (PCA without zero-centering) and transform ``x``."""
    solver_kwargs = dict(svd_solver_kwargs) if svd_solver_kwargs is not None else {}
    if isinstance(x, DaskArray):
        if isinstance(x._meta, CSBase):
            msg = (
                "`zero_center=False` is not supported for sparse Dask arrays (yet). "
                "See <https://github.com/dask/dask-ml/issues/123>."
            )
            raise TypeError(msg)
        from dask_ml.decomposition import TruncatedSVD

        svd_solver = _handle_dask_ml_args(svd_solver, TruncatedSVD)
    else:
        from sklearn.decomposition import TruncatedSVD

        svd_solver = _handle_sklearn_args(svd_solver, TruncatedSVD)

    logg.debug(
        "    without zero-centering: \n"
        "    the explained variance does not correspond to the exact statistical definition\n"
        "    the first component, e.g., might be heavily influenced by different means\n"
        "    the following components often resemble the exact PCA very closely"
    )
    pca_ = TruncatedSVD(
        n_components=n_comps,
        random_state=_legacy_random_state(rng),
        algorithm=svd_solver,
        **solver_kwargs,
    )
    return pca_.fit_transform(x), pca_


@overload
def _handle_dask_ml_args(
    svd_solver: str | None, method: type[dmld.PCA | dmld.IncrementalPCA]
) -> SvdSolvPCADaskML: ...
@overload
def _handle_dask_ml_args(
    svd_solver: str | None, method: type[dmld.TruncatedSVD]
) -> SvdSolvTruncatedSVDDaskML: ...
def _handle_dask_ml_args(svd_solver: str | None, method: MethodDaskML) -> SvdSolvDaskML:
    import dask_ml.decomposition as dmld

    args: AbstractSet[SvdSolvDaskML]
    default: SvdSolvDaskML
    match method:
        case dmld.PCA | dmld.IncrementalPCA:
            args = get_literal_vals(SvdSolvPCADaskML)
            default = "auto"
        case dmld.TruncatedSVD:
            args = get_literal_vals(SvdSolvTruncatedSVDDaskML)
            default = "tsqr"
        case _:
            msg = f"Unknown {method=} in _handle_dask_ml_args"
            raise ValueError(msg)
    return _handle_x_args(svd_solver, method, args, default)


@overload
def _handle_sklearn_args(
    svd_solver: str | None, method: type[skld.TruncatedSVD], *, sparse: None = None
) -> SvdSolvTruncatedSVDSklearn: ...
@overload
def _handle_sklearn_args(
    svd_solver: str | None, method: type[skld.PCA], *, sparse: Literal[False]
) -> SvdSolvPCADenseSklearn: ...
@overload
def _handle_sklearn_args(
    svd_solver: str | None, method: type[skld.PCA], *, sparse: Literal[True]
) -> SvdSolvPCASparseSklearn: ...
def _handle_sklearn_args(
    svd_solver: str | None, method: MethodSklearn, *, sparse: bool | None = None
) -> SvdSolvSkearn:
    import sklearn.decomposition as skld

    args: AbstractSet[SvdSolvSkearn]
    default: SvdSolvSkearn
    suffix = ""
    match (method, sparse):
        case (skld.TruncatedSVD, None):
            args = get_literal_vals(SvdSolvTruncatedSVDSklearn)
            default = "randomized"
        case (skld.PCA, False):
            args = get_literal_vals(SvdSolvPCADenseSklearn)
            default = "arpack"
        case (skld.PCA, True):
            args = get_literal_vals(SvdSolvPCASparseSklearn)
            default = "arpack"
            suffix = " (with sparse input)"
        case _:
            msg = f"Unknown {method=} ({sparse=}) in _handle_sklearn_args"
            raise ValueError(msg)

    return _handle_x_args(svd_solver, method, args, default, suffix=suffix)


def _handle_x_args[T: LiteralString](
    svd_solver: str | None,
    method: type,
    args: Container[T],
    default: T,
    *,
    suffix: str = "",
) -> T:
    if svd_solver in args:
        return svd_solver
    if svd_solver is not None:
        msg = (
            f"Ignoring {svd_solver=} and using {default}, "
            f"{method.__module__}.{method.__qualname__}{suffix} only supports {args}."
        )
        warn(msg, UserWarning)
    return default
