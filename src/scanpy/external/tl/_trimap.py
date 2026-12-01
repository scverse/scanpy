"""Embed high-dimensional data using TriMap."""

from __future__ import annotations

from typing import TYPE_CHECKING

from scverse_misc import Deprecation, deprecated

from ... import logging as logg
from ..._compat import CSBase
from ..._keys import _existing_preset_keys
from ..._settings import settings
from ..._utils._doctests import doctest_needs

if TYPE_CHECKING:
    from typing import Literal

    from anndata import AnnData


@deprecated(
    Deprecation(
        "1.13.0",
        "Use the `trimap <https://github.com/eamid/trimap>`_ package directly, or its "
        "`JAX implementation <https://github.com/google-research/google-research/tree/master/trimap>`_.",
    )
)
@doctest_needs("trimap")
def trimap(  # noqa: PLR0913
    adata: AnnData,
    n_components: int = 2,
    *,
    n_inliers: int = 10,
    n_outliers: int = 5,
    n_random: int = 5,
    metric: Literal["angular", "euclidean", "hamming", "manhattan"] = "euclidean",
    weight_adj: float = 500.0,
    lr: float = 1000.0,
    n_iters: int = 400,
    verbose: bool | int | None = None,
    copy: bool = False,
) -> AnnData | None:
    """TriMap: Large-scale Dimensionality Reduction Using Triplets :cite:p:`Amid2019`.

    TriMap is a dimensionality reduction method that uses triplet constraints
    to form a low-dimensional embedding of a set of points. The triplet
    constraints are of the form "point i is closer to point j than point k".
    The triplets are sampled from the high-dimensional representation of the
    points and a weighting scheme is used to reflect the importance of each
    triplet.

    TriMap provides a significantly better global view of the data than the
    other dimensionality reduction methods such t-SNE, LargeVis, and UMAP.
    The global structure includes relative distances of the clusters, multiple
    scales in the data, and the existence of possible outliers. We define a
    global score to quantify the quality of an embedding in reflecting the
    global structure of the data.

    Parameters
    ----------
    adata
        Annotated data matrix.
    n_components
        Number of dimensions of the embedding.
    n_inliers
        Number of inlier points for triplet constraints.
    n_outliers
        Number of outlier points for triplet constraints.
    n_random
        Number of random triplet constraints per point.
    metric
        Distance measure: 'angular', 'euclidean', 'hamming', 'manhattan'.
    weight_adj
        Adjusting the weights using a non-linear transformation.
    lr
        Learning rate.
    n_iters
        Number of iterations.
    verbose
        If `True`, print the progress report.
        If `None`, `sc.settings.verbosity` is used.
    copy
        Return a copy instead of writing to `adata`.

    Returns
    -------
    Depending on `copy`, returns or updates `adata` with the following fields.

    **X_trimap** : :class:`~numpy.ndarray`, (:attr:`~anndata.AnnData.obsm`, shape=(n_samples, n_components), dtype `float`)
        TriMap coordinates of data.

    Example
    -------

    >>> import scanpy as sc
    >>> import scanpy.external as sce
    >>> pbmc = sc.datasets.pbmc68k_reduced()
    >>> pbmc = sce.tl.trimap(pbmc, copy=True)
    FutureWarning: The function trimap is deprecated and will be removed in the future. Use the `trimap <https://github.com/eamid/trimap>`_ package directly, or its `JAX implementation <https://github.com/google-research/google-research/tree/master/trimap>`_.
        pbmc = sce.tl.trimap(pbmc, copy=True)
    >>> sce.pl.trimap(pbmc, color=["bulk_labels"], s=10)  # doctest: +SKIP
    FutureWarning: The function trimap is deprecated and will be removed in the future. Use :func:`scanpy.pl.embedding` with ``basis='trimap'`` instead.
        sce.pl.trimap(pbmc, color=["bulk_labels"], s=10)

    """
    try:
        from trimap import TRIMAP
    except ImportError as e:
        e.add_note("Please install `trimap` and try again.")
        raise
    adata = adata.copy() if copy else adata
    start = logg.info("computing TriMap")
    adata = adata.copy() if copy else adata
    verbosity = settings.verbosity if verbose is None else verbose
    verbose = verbosity if isinstance(verbosity, bool) else verbosity > 0

    if keys := _existing_preset_keys(adata, "pca"):
        n_dim_pca = adata.obsm[keys.obsm].shape[1]
        x = adata.obsm[keys.obsm][:, : min(n_dim_pca, 100)]
    else:
        x = adata.X
        if isinstance(x, CSBase):
            msg = (
                "trimap currently does not support sparse matrices. Please"
                "use a dense matrix or apply pca first."
            )
            raise ValueError(msg)
        logg.warning("`pca`/`X_pca` not found. Run `sc.pp.pca` first for speedup.")
    x_trimap = TRIMAP(
        n_dims=n_components,
        n_inliers=n_inliers,
        n_outliers=n_outliers,
        n_random=n_random,
        lr=lr,
        distance=metric,
        weight_adj=weight_adj,
        n_iters=n_iters,
        verbose=verbose,
    ).fit_transform(x)
    adata.obsm["X_trimap"] = x_trimap
    logg.info(
        "    finished",
        time=start,
        deep="added\n    'X_trimap', TriMap coordinates (adata.obsm)",
    )
    return adata if copy else None
