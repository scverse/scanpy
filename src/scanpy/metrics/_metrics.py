"""Metrics which don't quite deserve their own file."""

from __future__ import annotations

from typing import TYPE_CHECKING, overload

import numpy as np
import pandas as pd
from anndata import AnnData
from natsort import natsorted
from pandas.api.types import CategoricalDtype
from scverse_misc import deprecated_arg

from .._docs import DEPR_NEIGHBORS_KEY, doc_ref_compat
from .._settings import Default
from .._utils import _doc_params, dim_acc, get_igraph_from_adjacency
from ..get._types import AdRef
from ..get._use import _get_vec, _obs_col
from ..neighbors._common import _use_graph
from ..tools._docs import doc_use_neighbors

if TYPE_CHECKING:
    from collections.abc import Sequence
    from typing import Literal

    if TYPE_CHECKING:
        from pandas.api.typing.aliases import AnyArrayLike
    else:  # sphinx-autodoc-typehints will execute the outer block, but end up here:
        AnyArrayLike = type(
            "AnyArrayLike", (), dict(__module__="pandas.api.typing.aliases")
        )

    from .._compat import SpBase
    from ..get._types import GraphAcc


def confusion_matrix(
    orig: pd.Series | np.ndarray | Sequence,
    new: pd.Series | np.ndarray | Sequence,
    data: pd.DataFrame | None = None,
    *,
    normalize: bool = True,
) -> pd.DataFrame:
    """Given an original and new set of labels, create a labelled confusion matrix.

    Parameters `orig` and `new` can either be entries in data or categorical arrays
    of the same size.

    Params
    ------
    orig
        Original labels.
    new
        New labels.
    data
        Optional dataframe to fill entries from.
    normalize
        Should the confusion matrix be normalized?


    Examples
    --------

    ..  exec-jupyter::

        import scanpy as sc; import seaborn as sns
        pbmc = sc.datasets.pbmc68k_reduced()
        cmtx = sc.metrics.confusion_matrix("bulk_labels", "louvain", pbmc.obs)
        sns.heatmap(cmtx)

    """
    from sklearn.metrics import confusion_matrix as _confusion_matrix

    if data is not None:
        if isinstance(orig, str):
            orig = data[orig]
        if isinstance(new, str):
            new = data[new]

    # Coercing so I don't have to deal with it later
    orig, new = pd.Series(orig), pd.Series(new)
    assert len(orig) == len(new)

    unique_labels = pd.unique(np.concatenate((orig.to_numpy(), new.to_numpy())))

    # Compute
    mtx = _confusion_matrix(orig, new, labels=unique_labels)
    if normalize:
        sums = mtx.sum(axis=1)[:, np.newaxis]
        mtx = mtx.astype(np.float64)
        np.divide(mtx, sums, where=sums != 0, out=mtx)

    # Label
    orig_name = "Original labels" if orig.name is None else orig.name
    new_name = "New Labels" if new.name is None else new.name
    df = pd.DataFrame(
        mtx,
        index=pd.Index(unique_labels, name=orig_name),
        columns=pd.Index(unique_labels, name=new_name),
    )

    # Filter
    if isinstance(orig.dtype, CategoricalDtype):
        orig_idx = pd.Series(orig).cat.categories
    else:
        orig_idx = natsorted(pd.unique(orig))
    if isinstance(new.dtype, CategoricalDtype):
        new_idx = pd.Series(new).cat.categories
    else:
        new_idx = natsorted(pd.unique(new))
    df = df.loc[np.array(orig_idx), np.array(new_idx)]

    return df


@overload
def modularity(
    connectivities: AnyArrayLike | SpBase, /, labels: AnyArrayLike, *, is_directed: bool
) -> float: ...


@overload
def modularity(
    adata: AnnData,
    /,
    labels: AdRef | str | AnyArrayLike | Default = Default("A.obs['leiden']"),
    *,
    use: GraphAcc | str | None = None,
    mode: Literal["calculate", "update", "retrieve"] = "calculate",
    neighbors_key: str | None = None,
) -> float: ...


@_doc_params(use=doc_use_neighbors(), ref=doc_ref_compat)
@deprecated_arg("neighbors_key", DEPR_NEIGHBORS_KEY)
def modularity(
    adata_or_connectivities: AnnData | AnyArrayLike | SpBase,
    /,
    labels: AdRef | str | AnyArrayLike | Default = Default("A.obs['leiden']"),
    *,
    use: GraphAcc | str | None = None,
    is_directed: bool | None = None,
    mode: Literal["calculate", "update", "retrieve"] = "calculate",
    # deprecated
    neighbors_key: str | None = None,
) -> float:
    """Compute the modularity of a graph given its connectivities and labels.

    Parameters
    ----------
    adata_or_connectivities
        The AnnData object containing the data or a weighted adjacency matrix representing the graph.
    labels
        Cluster labels for each node in the graph.
        When `AnnData` is provided, this can be a reference to the clustering labels, e.g. `A.obs['leiden']` (the default).
        {ref}
    {use}
        Only used when `AnnData` is provided.
    is_directed
        Whether the connectivities are directed or undirected.
        Always `False` if `AnnData` is provided, as connectivities are derived from (symmetric) neighbors.
    mode
        When `AnnData` is provided,
        this controls if the stored modularity is retrieved,
        or if we should calculate it (and optionally update it in `adata.uns[labels]`).
    neighbors_key
        When `AnnData` is provided, the key in `adata.uns` naming the connectivities.

    Returns
    -------
    The modularity of the graph based on the provided clustering.
    """
    if isinstance(adata_or_connectivities, AnnData):
        if is_directed:
            msg = f"Connectivities stored in `AnnData` are undirected, can’t specify `{is_directed=!r}`"
            raise ValueError(msg)
        return modularity_adata(
            adata_or_connectivities,
            labels=labels,
            use=use,
            neighbors_key=neighbors_key,
            mode=mode,
        )
    if isinstance(labels, AdRef | str | Default):
        msg = "`labels` must be provided as array when passing a connectivities array"
        raise TypeError(msg)
    if is_directed is None:
        msg = "`is_directed` must be provided when passing a connectivities array"
        raise TypeError(msg)
    return modularity_array(
        adata_or_connectivities, labels=labels, is_directed=is_directed
    )


def modularity_adata(
    adata: AnnData,
    /,
    *,
    labels: AdRef | str | AnyArrayLike | Default,
    use: GraphAcc | str | None,
    neighbors_key: str | None,
    mode: Literal["calculate", "update", "retrieve"],
) -> float:
    if isinstance(labels, Default):
        labels = dim_acc("leiden", dim="obs")
    is_ref = isinstance(labels, AdRef | str)
    if mode in {"retrieve", "update"}:
        if not is_ref:
            msg = (
                "`labels` must be a reference when `mode` is `'retrieve'` or `'update'`"
            )
            raise ValueError(msg)
        key = _obs_col(labels, param="labels")
    if mode == "retrieve":
        return adata.uns[key]["modularity"]

    labels_vec = _get_vec(adata, labels, dim="obs", compat=True) if is_ref else labels
    connectivities = _use_graph(adata, use, neighbors_key=neighbors_key)

    # distances are treated as symmetric, so connectivities as well
    m = modularity(connectivities, labels_vec, is_directed=False)
    if mode == "update":
        adata.uns[key]["modularity"] = m
    return m


def modularity_array(
    connectivities: AnyArrayLike | SpBase, /, *, labels: AnyArrayLike, is_directed: bool
) -> float:
    try:
        import igraph  # noqa: F401
    except ImportError as e:  # pragma: no cover
        e.add_note(
            "`igraph` is required for computing modularity. "
            "Please install `igraph` and try again."
        )
        raise
    graph = get_igraph_from_adjacency(connectivities, directed=is_directed)
    return graph.modularity(_codes(labels), "weight")


def _codes(labels: AnyArrayLike) -> AnyArrayLike:
    """Convert cluster labels to integer codes as required by igraph."""
    if isinstance(labels, pd.Series):
        labels = labels.astype("category").array
    if not isinstance(labels, pd.Categorical):
        labels = pd.Categorical(labels)
    return labels.codes
