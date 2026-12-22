from __future__ import annotations

from .._docs import doc_out_multi

doc_neighbors_key = """\
neighbors_key
    Where to look for neighbors connectivities.
    If not specified, this retrieves ``.obsp['connectivities']`` for connectivities
    (default storage place for :func:`~scanpy.pp.neighbors`).
    If specified, this retrieves
    ``.obsp[.uns[neighbors_key]['connectivities_key']]`` for connectivities.
"""

doc_use = r"""use
    Use the indicated representation:
    a :class:`~anndata.acc.LayerAcc` (e.g. `A.X`, `A.layers[...]`) or
    :class:`~anndata.acc.MultiAcc` (e.g. `A.obsm[...]`).
    :class:`str`\ s are :meth:`~anndata.acc.AdAcc.resolve`\ d, e.g. `'obsm.pca'`.

    If `None`, the representation is chosen automatically:
    For `.n_vars` < :attr:`~scanpy.settings.N_PCS` (default: 50), `.X` is used, otherwise the PCA
    representation (`.obsm['X_pca']`, or `.obsm['pca']` if it was computed under
    :attr:`~scanpy.Preset.ScanpyV2Preview`).
    If it is not present, it’s computed with default parameters or `n_pcs` if present."""

doc_use_rep = f"""\
{doc_use}
use_rep
    `'X'` or a key of :attr:`~anndata.AnnData.obsm`,
    i.e. `use_rep='k'` is `use=A.obsm['k']` and `use_rep='X'` is `use=A.X`."""

doc_n_pcs = """\
n_pcs
    Use this many PCs. If `n_pcs==0` use `.X` if `use is None`.\
"""

doc_use_search = r"""use
    Data to search:
    a :class:`~anndata.acc.LayerAcc` (e.g. `A.X`, `A.layers[...]`) or
    :class:`~anndata.acc.MultiAcc` (e.g. `A.obsm[...]`).
    :class:`str`\ s are :meth:`~anndata.acc.AdAcc.resolve`\ d, e.g. `'obsm.pca'`."""

doc_refine = """\
refine
    Derives connectivities from the kNN distances
    (a :class:`~scipy.sparse.csr_array` without self-loops, each row sorted by distance).
    A callable, or the name of a function in :mod:`scanpy.neighbors.refine`:
    `'binary'`, `'umap'`, `'gauss'`, `'phenograph'`, or `'seurat'`.
    Configure one with :func:`functools.partial`,
    e.g. `partial(sc.neighbors.refine.umap, local_connectivity=2)`.
    If `None`, skip it: there are no connectivities to trim,
    so tools that need them, e.g. :func:`~scanpy.tl.leiden`, can’t use the graph.
    :func:`~scanpy.tl.umap` derives its own connectivities from the distances."""

doc_returns = """\
Returns the outputs if `out=True`, else `None`.
By default sets the following fields (see `out` for others):

`adata.obsp['connectivities']` : :class:`scipy.sparse.csr_array` (dtype `float32`)
    Weighted adjacency matrix of the neighborhood graph.
`adata.obsp['distances']` : :class:`scipy.sparse.csr_array` (dtype `float32`)
    Distances to each observation’s neighbors, each row sorted by distance.
`adata.uns['neighbors']` : :class:`dict`
    neighbors parameters, and the `.obsp` keys the matrices were written to.
    The parameters include the settings of `search` (from its `get_params`)
    and of `refine` (from a :func:`functools.partial`)."""

_doc_outs = dict(
    connectivities=(
        "The weighted adjacency matrix. "
        "By default written to `A.obsp['connectivities']`."
    ),
    distances=("The distance matrix. By default written to `A.obsp['distances']`."),
)

doc_out = doc_out_multi(
    _doc_outs,
    example="{'connectivities': A.obsp['conns']}",
    returns=":class:`~scanpy.pp.NeighborsResult`",
    uns=True,
)

doc_out_key_added = doc_out_multi(
    _doc_outs,
    example="{'connectivities': A.obsp['conns']}",
    returns=":class:`~scanpy.pp.NeighborsResult`",
    uns=True,
    key_added=(
        "`key_added='k'` wrote `.obsp['k_connectivities']`, `.obsp['k_distances']`, "
        "and `.uns['k']`. `out=A.obsp['k']` writes `.obsp['k']`, `.obsp['k_distances']`, "
        "and `.uns['k']` instead."
    ),
)
