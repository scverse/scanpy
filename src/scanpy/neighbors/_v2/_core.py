"""The :attr:`~scanpy.Preset.ScanpyV2Preview` version of :func:`~scanpy.pp.neighbors`."""

from __future__ import annotations

from collections.abc import Mapping
from functools import partial
from typing import TYPE_CHECKING

import numpy as np
from scipy import sparse

from ... import logging as logg
from ..._compat import fullname
from ..._utils import _doc_params
from ..._utils._doctests import doctest_needs
from ...get._out import _out_dests, _write_dests
from ...get._uns import _use_to_uns
from ...get._use import _get_arr, _resolve_obs
from .._common import NEIGHBORS_KINDS, _metadata, _neighbors_dests
from .._doc import doc_out, doc_refine, doc_returns, doc_use_search
from .._types import NeighborsResult
from . import _refine as refiners
from . import _search as searches
from ._graph import _knn_graph

if TYPE_CHECKING:
    from datetime import datetime
    from typing import Literal

    from anndata import AnnData

    from ..._compat import CSRBase, SpBase
    from ...get._types import GraphAcc, RepAcc, _SetRep
    from .._types import (
        KnnTransformerLike,
        NeighborsOut,
        NeighborsParams,
        _Refine,
        _RefineFn,
        _Search,
    )


@doctest_needs("scanpy2")
@_doc_params(use=doc_use_search, refine=doc_refine, out=doc_out, returns=doc_returns)
def neighbors(
    adata: AnnData,
    *,
    use: RepAcc | str | None = None,
    distances: np.ndarray | SpBase | None = None,
    search: KnnTransformerLike | _Search | None = None,
    refine: _Refine | _RefineFn | None = "binary",
    out: GraphAcc | str | NeighborsOut | bool = False,
) -> NeighborsResult | None:
    r"""Compute a neighborhood graph of observations.

    First, `search` finds each observation’s nearest neighbors in `use`,
    unless their `distances` are given.
    These distances form a kNN graph without self-loops,
    with any number of neighbors per observation.
    Then, `refine` derives connectivities from that graph.

    Parameters
    ----------
    adata
        Annotated data matrix.
    {use}
        Required unless `distances` are given.
    distances
        Precomputed distances between observations, an `n_obs` × `n_obs` matrix
        whose stored (if sparse) or off-diagonal (if dense) entries are the neighbors.
    search
        kNN search following the API of :class:`~sklearn.neighbors.KNeighborsTransformer`,
        e.g. from :mod:`scanpy.neighbors.search`, see :doc:`/how-to/knn-transformers`.
        Each stored entry of its result is a neighbor, including zero distances,
        and observations may have any number of neighbors.
        A name means the function in :mod:`scanpy.neighbors.search` with its defaults:
        `'sklearn'`.
        If `None`, `'sklearn'`.
    {refine}
        If `None`, skip it: there are no connectivities,
        so tools that need them, e.g. :func:`~scanpy.tl.leiden`, can’t use the graph.
        :func:`~scanpy.tl.umap` derives its own connectivities from the distances.
    {out}

    Returns
    -------
    {returns}

    Examples
    --------
    >>> import scanpy as sc
    >>> from anndata.acc import A
    >>> sc.settings.preset = sc.Preset.ScanpyV2Preview
    >>> adata = sc.datasets.pbmc68k_reduced()
    >>> sc.pp.neighbors(adata, use=A.obsm["pca"])
    >>> # 30 nearest neighbors by cosine distance, and Seurat’s shared nearest neighbor graph
    >>> search = sc.neighbors.search.sklearn(30, metric="cosine")
    >>> sc.pp.neighbors(adata, use=A.obsm["pca"], search=search, refine="seurat")

    See Also
    --------
    :doc:`/how-to/knn-transformers`

    """
    # check arguments
    refine_fn = _refine_fn(refine)
    dests = _out_dests(
        out, None, dests=_neighbors_dests, kinds=NEIGHBORS_KINDS, uns=True
    )

    start = logg.info("computing neighbors")

    # search, or take the given distances, and normalize them to a kNN graph
    if distances is None:
        search = "sklearn" if search is None else search
        transformer = _transformer(search)

        if use is None:
            msg = "Pass `use`, e.g. `use=A.obsm['pca']`, or `distances`."
            raise TypeError(msg)
        use = _resolve_obs(use, rep=True)

        d = _knn_graph(transformer.fit_transform(_get_arr(adata, use)))
    else:
        if use is not None or search is not None:
            msg = "`use` and `search` can’t be passed if `distances` are given."
            raise TypeError(msg)
        if distances.shape != (adata.n_obs, adata.n_obs):
            msg = f"`distances` need to have shape {(adata.n_obs, adata.n_obs)}, got {distances.shape}."
            raise ValueError(msg)
        transformer, d = None, _knn_graph(distances)

    # refine
    vals = _result(None if refine_fn is None else refine_fn(d), d)

    params: NeighborsParams = dict(
        n_neighbors=int(np.diff(d.indptr).max(initial=0)),
        **_described("search", search, transformer),
        **_described("refine", refine, refine_fn),
        **_metric(transformer),
        **_use_to_uns(use, rep=True),
    )
    return _write(adata, vals, dests, start=start, params=params)


def _transformer(
    search: KnnTransformerLike | _Search, /, *args: int
) -> KnnTransformerLike:
    """Get the search named `search`, created with `args`, or `search` itself."""
    if not isinstance(search, str):
        return search
    if search not in searches.__all__:
        msg = f"`search` needs to be one of {searches.__all__} or a transformer, got {search!r}."
        raise ValueError(msg)
    return getattr(searches, search)(*args)


def _refine_fn(refine: _Refine | _RefineFn | None, /) -> _RefineFn | None:
    """Get the refiner named `refine`, or `refine` itself."""
    if refine is None or callable(refine):
        return refine
    if refine not in refiners.__all__:
        msg = f"`refine` needs to be one of {refiners.__all__} or a callable, got {refine!r}."
        raise ValueError(msg)
    return getattr(refiners, refine)


def _result(
    connectivities: SpBase | None, distances: CSRBase, /
) -> NeighborsResult[CSRBase | None]:
    """Get the outputs as float32 CSR arrays, keeping the order of `distances`’ rows."""
    if connectivities is not None:
        connectivities = sparse.csr_array(connectivities, dtype=np.float32)  # noqa: TID251
        # a weight of 0, e.g. after rounding to float32, is no edge
        if not connectivities.data.all():
            connectivities = connectivities.copy()
            connectivities.eliminate_zeros()
    return NeighborsResult(
        connectivities,
        sparse.csr_array(  # noqa: TID251
            (distances.data.astype(np.float32), distances.indices, distances.indptr),
            shape=distances.shape,
        ),
    )


def _write[P: NeighborsParams](
    adata: AnnData,
    vals: NeighborsResult[CSRBase | None],
    dests: tuple[str | None, NeighborsResult[_SetRep | None]] | Literal[True],
    *,
    start: datetime,
    params: P,
) -> NeighborsResult | None:
    """Return `vals` if `out=True`, else write them and `params` to `adata`."""
    if dests is True:
        logg.info("    finished", time=start)
        return vals
    key, dests = dests
    if vals.connectivities is None:
        dests = dests._replace(connectivities=None)
    key, neighbors_dict = _metadata(key, dests, params)
    adata.uns[key] = neighbors_dict
    _write_dests(adata, vals, dests)

    logg.info(
        "    finished",
        time=start,
        deep=(
            f"added to `.uns[{key!r}]`\n"
            f"    `.obsp[{neighbors_dict.get('distances_key')!r}]`, distances for each pair of neighbors\n"
            f"    `.obsp[{neighbors_dict.get('connectivities_key')!r}]`, weighted adjacency matrix"
        ),
    )
    return None


def _described(kind: str, given: object, obj: object) -> dict[str, object]:
    """Describe `search` or `refine` for `.uns`: its name, and its settings if available."""
    if given is None:
        return {}
    if isinstance(obj, partial):
        settings = obj.keywords
    elif hasattr(obj, "get_params"):
        settings = obj.get_params(deep=False)
    else:
        settings = {}
    return {
        kind: _name(given),
        **({f"{kind}_params": _storable(settings)} if settings else {}),
    }


def _metric(transformer: KnnTransformerLike | None) -> dict[str, object]:
    """Get the search’s metric for `.uns`, as read by e.g. :func:`~scanpy.tl.umap`."""
    return (
        {"metric": _storable(transformer.metric)}
        if hasattr(transformer, "metric")
        else {}
    )


def _name(obj: object) -> str:
    """Get a string to store for `search` or `refine` in `.uns`."""
    if isinstance(obj, str):
        return obj
    if isinstance(obj, partial):
        obj = obj.func
    if getattr(refiners, getattr(obj, "__name__", ""), None) is obj:
        return obj.__name__
    return fullname(obj if hasattr(obj, "__qualname__") else type(obj))


def _storable(value: object) -> object:
    """Get a setting in a form that can be written to `.uns`: callables by name, other objects by `repr`."""
    if value is None or isinstance(value, str | int | float | np.generic):
        return value
    if isinstance(value, Mapping):
        return {k: _storable(v) for k, v in value.items()}
    return _name(value) if callable(value) else repr(value)
