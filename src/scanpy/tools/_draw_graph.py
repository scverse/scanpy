from __future__ import annotations

from importlib.util import find_spec
from typing import TYPE_CHECKING, Literal, cast

import numpy as np
from scverse_misc import Deprecation, deprecated_arg

from .. import _utils
from .. import logging as logg
from .._compat import warn
from .._docs import (
    DEPR_ADJACENCY,
    DEPR_NEIGHBORS_KEY,
    DEPR_OBSP_GRAPH,
    doc_out_key,
    doc_rng,
)
from .._keys import _embedding_keys
from .._settings import Default, Preset, settings
from .._utils import _doc_params, get_literal_vals
from .._utils.random import (
    _accepts_legacy_random_state,
    _if_legacy_apply_global,
    _LegacyRng,
    _set_igraph_rng,
)
from ..get._out import _out_key, deprecated_copy
from ..get._types import ItemAcc
from ..get._use import _resolve_obsm
from ..neighbors._common import _use_graph
from ._docs import doc_use_neighbors
from ._utils import get_init_pos_from_paga

if TYPE_CHECKING:
    from contextlib import AbstractContextManager
    from typing import LiteralString

    from anndata import AnnData
    from colour.hints import NDArray

    from .._compat import CSBase
    from .._utils.random import RNGLike, SeedLike
    from ..get._types import GraphAcc, MultiAcc


type _Layout = Literal["fr", "drl", "kk", "grid_fr", "lgl", "rt", "rt_circular", "fa"]


@_doc_params(
    rng=doc_rng,
    use=doc_use_neighbors(),
    out=doc_out_key(
        "the embedding",
        example="A.obsm['fa']",
        default=(
            "`.obsm['X_draw_graph_{layout}']` and `.uns['draw_graph']` "
            "(`.obsm['graph_{layout}']` and `.uns['graph_{layout}']` "
            "if :attr:`scanpy.settings.preset` is "
            ":attr:`~scanpy.Preset.ScanpyV2Preview`)"
        ),
    ),
)
@_accepts_legacy_random_state(0)
@deprecated_arg("adjacency", DEPR_ADJACENCY)
@deprecated_arg("neighbors_key", DEPR_NEIGHBORS_KEY)
@deprecated_arg("obsp", DEPR_OBSP_GRAPH)
@deprecated_arg(
    "key_added_ext",
    Deprecation("1.13.0", "Use `out` instead, e.g. `out=A.obsm['k']`."),
)
@deprecated_copy
def draw_graph(  # noqa: PLR0913
    adata: AnnData,
    layout: _Layout = "fa",
    *,
    init_pos: MultiAcc | ItemAcc | str | bool | None = None,
    root: int | None = None,
    rng: SeedLike | RNGLike | None = None,
    n_jobs: int | None = None,
    use: GraphAcc | str | None = None,
    out: MultiAcc | str | bool = False,
    # deprecated
    adjacency: CSBase | None = None,
    neighbors_key: str | None = None,
    obsp: str | None = None,
    copy: bool = False,
    key_added_ext: str | None = None,
    **kwds,
) -> AnnData | np.ndarray | None:
    r"""Force-directed graph drawing :cite:p:`Islam2011,Jacomy2014,Chippada2018`.

    An alternative to tSNE that often preserves the topology of the data
    better. This requires running :func:`~scanpy.pp.neighbors`, first.

    The default layout ('fa', `ForceAtlas2`, :cite:t:`Jacomy2014`) uses the package |fa2-modified|_
    :cite:p:`Chippada2018`, which can be installed via `pip install fa2-modified`.

    `Force-directed graph drawing`_ describes a class of long-established
    algorithms for visualizing graphs.
    It was suggested for visualizing single-cell data by :cite:t:`Islam2011`.
    Many other layouts as implemented in igraph :cite:p:`Csardi2006` are available.
    Similar approaches have been used by :cite:t:`Zunder2015` or :cite:t:`Weinreb2017`.

    .. |fa2-modified| replace:: `fa2-modified`
    .. _fa2-modified: https://github.com/AminAlam/fa2_modified
    .. _Force-directed graph drawing: https://en.wikipedia.org/wiki/Force-directed_graph_drawing

    .. array-support:: tl.draw_graph

    Parameters
    ----------
    adata
        Annotated data matrix.
    layout
        'fa' (`ForceAtlas2`) or any valid `igraph layout
        <https://igraph.org/c/doc/igraph-Layout.html>`__. Of particular interest
        are 'fr' (Fruchterman Reingold), 'grid_fr' (Grid Fruchterman Reingold,
        faster than 'fr'), 'kk' (Kamadi Kawai', slower than 'fr'), 'lgl' (Large
        Graph, very fast), 'drl' (Distributed Recursive Layout, pretty fast) and
        'rt' (Reingold Tilford tree layout).
    root
        Root for tree layouts.
    {rng}

        Applies to layouts with random initialization like `'fr'`.
    init_pos
        `'paga'`, `None`, a 2d `.obsm` entry, e.g. `A.obsm['umap']`,
        or a `.uns` item holding a :func:`~scanpy.tl.paga` result (see its `out`),
        e.g. `A.uns['paga_leiden']`, which works like `'paga'`.
        If :attr:`scanpy.settings.preset` is :attr:`~scanpy.Preset.ScanpyV1`,
        it can also be a key of `.obsm`.
        Use precomputed coordinates for initialization.
        If `None` (the default), initialize randomly.
        The deprecated `True` and `False` mean `'paga'` and `None`.
    {use}
    {out}
    adjacency
        Sparse adjacency matrix of the graph, defaults to neighbors connectivities.
    neighbors_key
        If not specified, draw_graph looks at `.obsp['connectivities']` for connectivities
        (default storage place for pp.neighbors).
        If specified, draw_graph looks at
        `.obsp[.uns[neighbors_key]['connectivities_key']]` for connectivities.
    obsp
        Use `.obsp[obsp]` as adjacency. You can't specify both
        `obsp` and `neighbors_key` at the same time.
    copy
        Return a copy instead of writing to adata.
    key_added_ext
        Replaces `layout` in the default key, i.e. writes `.obsm['X_draw_graph_{{key_added_ext}}']`.
    **kwds
        Parameters of chosen igraph layout. See e.g.
        :meth:`~igraph.GraphBase.layout_fruchterman_reingold` :cite:p:`Fruchterman1991`.
        One of the most important ones is `maxiter`.

    Returns
    -------
    Returns the embedding if `out=True`, else `None`.
    By default sets the following fields (see `out` for others):

    `adata.obsm['X_draw_graph_{{layout}}']` : :class:`numpy.ndarray` (dtype `float`)
        Coordinates of graph layout. E.g. for `layout='fa'` (the default),
        the field is called `'X_draw_graph_fa'`.
    `adata.uns['draw_graph']`: :class:`dict`
        `draw_graph` parameters.

    """
    start = logg.info(f"drawing single-cell graph using layout {layout!r}")
    layout = coerce_fa2_layout(layout)
    key = _out_key(
        out,
        None,
        kind="obsm",
        default=Default(),
    )
    if isinstance(key, str):
        key = key.replace("{", "{{").replace("}", "}}")  # keys from `out` are literal
    keys = (
        None
        if key is True
        else _embedding_keys(
            "draw_graph", key, layout=layout, key_added_ext=key_added_ext
        )
    )
    rng = np.random.default_rng(rng)
    meta_random_state = (
        dict(random_state=rng.arg) if isinstance(rng, _LegacyRng) else {}
    )
    if layout not in (layouts := get_literal_vals(_Layout)):
        msg = f"Provide a valid layout, one of {layouts}."
        raise ValueError(msg)
    adjacency = _use_graph(
        adata, use, adjacency=adjacency, obsp=obsp, neighbors_key=neighbors_key
    )
    init_coords = _init_coords(adata, init_pos=init_pos, adjacency=adjacency, rng=rng)
    # actual drawing
    if layout == "fa":
        positions = np.array(fa2_positions(adjacency, init_coords, **kwds))
    else:
        positions = _igraph_positions(
            adjacency, layout, init_coords, root=root, rng=rng, **kwds
        )
    if keys is None:
        logg.info("    finished", time=start)
        return positions
    adata.uns[keys.uns] = {}
    adata.uns[keys.uns]["params"] = dict(layout=layout, **meta_random_state)
    adata.obsm[keys.obsm] = positions
    logg.info(
        "    finished",
        time=start,
        deep="added"
        f"\n    {keys.obsm!r}, draw_graph coordinates (adata.obsm)"
        f"\n    {keys.uns!r}, draw_graph parameters (adata.uns)",
    )
    return None


def _init_coords(
    adata: AnnData,
    *,
    init_pos: MultiAcc | ItemAcc | str | bool | None,
    adjacency: CSBase,
    rng: np.random.Generator,
) -> NDArray[np.floating]:
    if isinstance(init_pos, bool):
        new = "'paga'" if init_pos else "None"
        msg = f"Passing `init_pos={init_pos}` is deprecated, use `init_pos={new}` instead."
        warn(msg, FutureWarning)
        init_pos = "paga" if init_pos else None
    if init_pos is None:
        _if_legacy_apply_global(rng)
        return rng.random((adjacency.shape[0], 2))
    if isinstance(init_pos, ItemAcc):
        return get_init_pos_from_paga(
            adata, adjacency=adjacency, rng=rng, paga=init_pos
        )
    if not isinstance(init_pos, str):
        return cast("NDArray[np.floating]", adata[_resolve_obsm(init_pos)])
    v1 = settings.preset is Preset.ScanpyV1
    if v1 and init_pos in adata.obsm:
        return cast("NDArray[np.floating]", adata.obsm[init_pos])
    if init_pos == "paga":
        return get_init_pos_from_paga(adata, adjacency=adjacency, rng=rng)
    msg = f"Unknown `init_pos` {init_pos!r}, expected 'paga', None, or an accessor like `A.obsm['umap']`."
    if v1:
        msg += " Or a key of `.obsm`."
    raise ValueError(msg)


def _igraph_positions(
    adjacency: CSBase,
    layout: _Layout,
    init_coords: NDArray[np.floating],
    *,
    root: int | None,
    rng: np.random.Generator,
    **kwds,
) -> np.ndarray:
    g = _utils.get_igraph_from_adjacency(adjacency, directed=False)
    with _igraph_rng_compat(rng):
        if layout in {"fr", "drl", "kk", "grid_fr"}:
            ig_layout = g.layout(layout, seed=init_coords.tolist(), **kwds)
        elif "rt" in layout:
            ig_layout = g.layout(layout, root=None if root is None else [root], **kwds)
        else:
            ig_layout = g.layout(layout, **kwds)
    return np.array(ig_layout.coords)


def fa2_positions(
    adjacency: CSBase | np.ndarray, init_coords: np.ndarray, **kwds
) -> list[tuple[float, float]]:
    from fa2_modified import ForceAtlas2

    forceatlas2 = ForceAtlas2(
        # Behavior alternatives
        outboundAttractionDistribution=False,  # Dissuade hubs
        linLogMode=False,  # NOT IMPLEMENTED
        adjustSizes=False,  # Prevent overlap (NOT IMPLEMENTED)
        edgeWeightInfluence=1.0,
        # Performance
        jitterTolerance=1.0,  # Tolerance
        barnesHutOptimize=True,
        barnesHutTheta=1.2,
        multiThreaded=False,  # NOT IMPLEMENTED
        # Tuning
        scalingRatio=2.0,
        strongGravityMode=False,
        gravity=1.0,
        # Log
        verbose=False,
    )
    if "maxiter" in kwds:
        iterations = kwds["maxiter"]
    elif "iterations" in kwds:
        iterations = kwds["iterations"]
    else:
        iterations = 500
    return forceatlas2.forceatlas2(adjacency, pos=init_coords, iterations=iterations)


def coerce_fa2_layout[S: LiteralString](layout: S) -> S | Literal["fa", "fr"]:
    # see whether fa2 is installed
    if layout != "fa":
        return layout

    if find_spec("fa2_modified") is None:
        logg.warning(
            "Package 'fa2-modified' is not installed, falling back to layout 'fr'."
            "To use the faster and better ForceAtlas2 layout, "
            "install package 'fa2-modified' (`pip install fa2-modified`)."
        )
        return "fr"

    return "fa"


def _igraph_rng_compat(rng: SeedLike | RNGLike | None) -> AbstractContextManager[None]:
    """Context manager that sets the igraph RNG to the given RNG.

    For legacy code, this just calls `random.seed()`.
    """
    import random
    from contextlib import nullcontext

    if isinstance(rng, _LegacyRng):
        random.seed(rng.arg)
        return nullcontext()
    return _set_igraph_rng(rng)
