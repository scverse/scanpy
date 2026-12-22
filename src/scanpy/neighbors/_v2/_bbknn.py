"""The :attr:`~scanpy.Preset.ScanpyV2Preview` version of :func:`~scanpy.pp.bbknn`."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from scipy import sparse

from ... import logging as logg
from ..._utils import _doc_params
from ..._utils._doctests import doctest_needs
from ...get._out import _out_dests
from ...get._uns import _ref_to_uns, _use_to_uns
from ...get._use import _get_arr, _resolve_obs
from .._bbknn import _trim
from .._common import NEIGHBORS_KINDS, _neighbors_dests
from .._doc import doc_out, doc_refine, doc_returns, doc_use_search
from ._core import _described, _metric, _refine_fn, _result, _transformer, _write
from ._graph import _knn_graph, _nearest

if TYPE_CHECKING:
    from anndata import AnnData
    from anndata.acc import AdRef

    from ...get._types import GraphAcc, RepAcc
    from .._types import (
        BbknnParams,
        KnnTransformerLike,
        NeighborsOut,
        NeighborsResult,
        _Refine,
        _RefineFn,
        _Search,
    )


@doctest_needs("scanpy2")
@_doc_params(use=doc_use_search, refine=doc_refine, out=doc_out, returns=doc_returns)
def bbknn(
    adata: AnnData,
    *,
    use: RepAcc | str,
    batch: AdRef | str,
    neighbors_within_batch: int = 3,
    search: KnnTransformerLike | _Search | None = None,
    refine: _Refine | _RefineFn | None = "binary",
    trim: int | None = None,
    out: GraphAcc | str | NeighborsOut | bool = False,
) -> NeighborsResult | None:
    r"""Compute a batch balanced neighborhood graph of observations :cite:p:`Polanski2019`.

    First, `search` finds each observation’s `neighbors_within_batch` nearest neighbors
    in each batch of `use`.
    Together, their distances form a kNN graph without self-loops.
    Then, `refine` derives connectivities from that graph,
    and `trim` keeps each observation’s strongest connectivities.

    Parameters
    ----------
    adata
        Annotated data matrix.
    {use}
    batch
        The batch of each observation, e.g. `A.obs['batch']`.
        :class:`str`\ s are :meth:`~anndata.acc.AdAcc.resolve`\ d, e.g. `'obs.batch'`.
    neighbors_within_batch
        Number of neighbors of each observation in each batch,
        not counting the observation itself.
        Each batch needs to have more observations than this.
    search
        kNN search following the API of :class:`~sklearn.neighbors.KNeighborsTransformer`,
        e.g. from :mod:`scanpy.neighbors.search`.
        A copy made by :func:`sklearn.base.clone` is fitted on each batch
        and queried with all observations.
        It needs to find at least `neighbors_within_batch` neighbors.
        A name means the function in :mod:`scanpy.neighbors.search`
        with `neighbors_within_batch`: `'sklearn'`.
        If `None`, `'sklearn'`.
    {refine}
        If `None`, skip it: there are no connectivities to trim,
        so tools that need them, e.g. :func:`~scanpy.tl.leiden`, can’t use the graph.
        :func:`~scanpy.tl.umap` derives its own connectivities from the distances.
    trim
        Keep each observation’s this many strongest connectivities:
        an edge is removed if it is weaker than either observation’s `trim`-th strongest one.
        If `None`, 10 times the number of neighbors of each observation.
        If 0, keep all.
    {out}

    Returns
    -------
    {returns}

    Examples
    --------
    >>> import scanpy as sc
    >>> sc.settings.preset = sc.Preset.ScanpyV2Preview
    >>> adata = sc.datasets.pbmc68k_reduced()
    >>> sc.pp.bbknn(adata, use="obsm.pca", batch="obs.phase")
    >>> sc.tl.umap(adata)

    """
    from anndata.acc import A, AdRef
    from sklearn.base import clone

    # check arguments
    refine_fn = _refine_fn(refine)
    if neighbors_within_batch < 1:
        msg = "`neighbors_within_batch` needs to be at least 1."
        raise ValueError(msg)
    dests = _out_dests(
        out, None, dests=_neighbors_dests, kinds=NEIGHBORS_KINDS, uns=True
    )
    use = _resolve_obs(use, rep=True)
    search = "sklearn" if search is None else search
    transformer = _transformer(search, neighbors_within_batch)
    if not isinstance(batch, AdRef):
        batch = A.resolve(batch, vec=True)
    if batch not in adata:
        msg = f"Batch {batch!r} not found."
        raise KeyError(msg)
    labels = np.asarray(adata[batch])
    if pd.isna(labels).any():
        msg = f"Batch {batch!r} has missing values."
        raise ValueError(msg)
    batches, sizes = np.unique(labels, return_counts=True)
    if len(too_small := batches[sizes <= neighbors_within_batch]):
        msg = (
            f"Not all batches have more than `neighbors_within_batch = "
            f"{neighbors_within_batch}` observations: {list(too_small)}."
        )
        raise ValueError(msg)

    start = logg.info("computing batch balanced neighbors")

    # search each batch, keeping each observation’s nearest neighbors in it
    x = _get_arr(adata, use)
    n_obs = adata.n_obs
    edges = []
    for label in batches:
        idx = np.flatnonzero(labels == label)
        found = sparse.coo_array(clone(transformer).fit(x[idx]).transform(x))
        found = sparse.coo_array(
            (found.data, (found.row, idx[found.col])), shape=(n_obs, n_obs)
        )
        edges.append(_nearest(_knn_graph(found), neighbors_within_batch).tocoo())
        logg.debug(f"    computed neighbors within batch {label!r}")

    # merge the batches into one kNN graph
    d = _knn_graph(
        sparse.coo_array(
            (
                np.concatenate([e.data for e in edges]),
                (
                    np.concatenate([e.row for e in edges]),
                    np.concatenate([e.col for e in edges]),
                ),
            ),
            shape=(n_obs, n_obs),
        )
    )

    # refine, and trim
    n_neighbors = int(np.diff(d.indptr).max(initial=0))
    trim = 10 * n_neighbors if trim is None else trim
    connectivities = None
    if refine_fn is not None:
        connectivities = sparse.csr_array(refine_fn(d))  # noqa: TID251
        if trim > 0:
            connectivities = _trim(connectivities, trim)
    vals = _result(connectivities, d)

    params: BbknnParams = dict(
        n_neighbors=n_neighbors,
        **_described("search", search, transformer),
        **_described("refine", refine, refine_fn),
        **_metric(transformer),
        **_use_to_uns(use, rep=True),
        batch=_ref_to_uns(batch, labels),
        neighbors_within_batch=neighbors_within_batch,
        trim=trim,
    )
    return _write(adata, vals, dests, start=start, params=params)
