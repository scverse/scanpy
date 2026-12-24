from __future__ import annotations

import contextlib
from collections.abc import MutableMapping
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from fast_array_utils.stats import mean
from scverse_misc import Deprecation, deprecated_arg
from sklearn.utils import check_random_state

from .. import logging as logg
from .._compat import CSBase
from .._docs import doc_rng
from .._keys import _existing_preset_keys
from .._settings import Default, settings
from .._utils import (
    NeighborsView,
    _doc_params,
    raise_not_implemented_error_if_backed_type,
)
from .._utils._doctests import doctest_skipif
from .._utils.random import _legacy_random_state, _LegacyRng
from ..get._types import MultiAcc
from ..get._uns import _use_from_uns
from ..get._use import _check_mask, _mask_arg
from ._utils import _choose_representation_compat

if TYPE_CHECKING:
    from collections.abc import Iterable

    from anndata import AnnData
    from pynndescent import NNDescent
    from umap import UMAP

    from .._keys import _EmbeddingKeys
    from ..get._types import RepAcc


@doctest_skipif(reason="illustrative short example but not runnable")
@deprecated_arg(
    "inplace",
    Deprecation("1.13.0", "Copy `adata` before calling this function instead."),
)
def ingest(
    adata: AnnData,
    adata_ref: AnnData,
    *,
    obs: str | Iterable[str] | None = None,
    embedding_method: str | Iterable[str] = ("umap", "pca"),
    labeling_method: str = "knn",
    neighbors_key: str | None = None,
    # deprecated
    inplace: bool = True,
    **kwargs,
):
    """Map labels and embeddings from reference data to new data.

    :doc:`/tutorials/basics/integrating-data-using-ingest`

    Integrates embeddings and annotations of an `adata` with a reference dataset
    `adata_ref` through projecting on a PCA (or alternate
    model) that has been fitted on the reference data. The function uses a knn
    classifier for mapping labels and the UMAP package :cite:p:`McInnes2018` for mapping
    the embeddings.

    .. note::

        We refer to this *asymmetric* dataset integration as *ingesting*
        annotations from reference data to new data. This is different from
        learning a joint representation that integrates both datasets in an
        unbiased way, as CCA (e.g. in Seurat) or a conditional VAE (e.g. in
        scVI) would do.

    You need to run :func:`~scanpy.pp.neighbors` on `adata_ref` before
    passing it.

    .. array-support:: tl.ingest

    Parameters
    ----------
    adata
        The annotated data matrix of shape `n_obs` × `n_vars`. Rows correspond
        to cells and columns to genes. This is the dataset without labels and
        embeddings.
    adata_ref
        The annotated data matrix of shape `n_obs` × `n_vars`. Rows correspond
        to cells and columns to genes.
        Variables (`n_vars` and `var_names`) of `adata_ref` should be the same
        as in `adata`.
        This is the dataset with labels and embeddings
        which need to be mapped to `adata`.
    obs
        Labels' keys in `adata_ref.obs` which need to be mapped to `adata.obs`
        (inferred for observation of `adata`).
    embedding_method
        Embeddings in `adata_ref` which need to be mapped to `adata`.
        The only supported values are 'umap' and 'pca'.
    labeling_method
        The method to map labels in `adata_ref.obs` to `adata.obs`.
        The only supported value is 'knn'.
    neighbors_key
        If not specified, ingest looks at adata_ref.uns['neighbors']
        for neighbors settings and adata_ref.obsp['distances'] for
        distances (default storage places for pp.neighbors).
        If specified, ingest looks at adata_ref.uns[neighbors_key] for
        neighbors settings and
        adata_ref.obsp[adata_ref.uns[neighbors_key]['distances_key']] for distances.
    inplace
        Only works if `return_joint=False`.
        Add labels and embeddings to the passed `adata` (if `True`)
        or return a copy of `adata` with mapped embeddings and labels.

    Returns
    -------
    Returns `None`, or a modified copy for the deprecated `inplace=False`. Sets the following fields:

    `adata.obs[obs]` : :class:`pandas.Series` (dtype ``category``)
        Mapped labels.
    `adata.obsm['X_umap' | 'X_pca']` : :class:`numpy.ndarray` (dtype ``float``)
        Mapped embeddings. `'X_umap'` if `embedding_method` is `'umap'`, `'X_pca'` if `embedding_method` is `'pca'`.

    Example
    -------
    Call sequence:

    >>> import scanpy as sc
    >>> sc.pp.neighbors(adata_ref)
    >>> sc.tl.umap(adata_ref)
    >>> sc.tl.ingest(adata, adata_ref, obs="cell_type")

    """
    start = logg.info("running ingest")
    obs = [obs] if isinstance(obs, str) else obs
    embedding_method = (
        [embedding_method] if isinstance(embedding_method, str) else embedding_method
    )
    labeling_method = (
        [labeling_method] if isinstance(labeling_method, str) else labeling_method
    )

    if len(labeling_method) == 1 and len(obs or []) > 1:
        labeling_method = labeling_method * len(obs)

    ing = Ingest(adata_ref, neighbors_key)
    ing.fit(adata)

    for method in embedding_method:
        ing.map_embedding(method)

    if obs is not None:
        ing.neighbors(**kwargs)
        for i, col in enumerate(obs):
            ing.map_labels(col, labeling_method[i])

    logg.info("    finished", time=start)
    return ing.to_adata(inplace=inplace)


class _DimDict(MutableMapping):
    def __init__(self, dim, axis=0, vals=None):
        self._data = {}
        self._dim = dim
        self._axis = axis
        if vals is not None:
            self.update(vals)

    def __setitem__(self, key, value):
        if value.shape[self._axis] != self._dim:
            msg = (
                f"Value passed for key {key!r} is of incorrect shape. "
                f"Value has shape {value.shape[self._axis]} "
                f"for dimension {self._axis} while "
                f"it should have {self._dim}."
            )
            raise ValueError(msg)
        self._data[key] = value

    def __getitem__(self, key):
        return self._data[key]

    def __delitem__(self, key):
        del self._data[key]

    def __iter__(self):
        return iter(self._data)

    def __len__(self):
        return len(self._data)

    def __repr__(self):
        return f"{type(self).__name__}({self._data})"


@_doc_params(rng=doc_rng)
class Ingest:
    """Class to map labels and embeddings from existing data to new data.

    You need to run :func:`~scanpy.pp.neighbors` on `adata` before
    initializing Ingest with it.

    Parameters
    ----------
    adata
        The annotated data matrix of shape `n_obs` × `n_vars`
        with embeddings and labels.
    {rng}

    """

    # rng
    _rng: np.random.Generator | None
    # neighbors
    _rep: np.ndarray
    _use_rep: RepAcc | str
    _metric: str
    _metric_kwds: dict[str, object]
    _n_neighbors: int
    _n_pcs: int | None
    _nnd_idx: NNDescent
    # umap
    _umap: UMAP
    # pca
    _pca_centered: bool
    _pca_mask: np.ndarray | None
    _pca_basis: np.ndarray
    _pca_mean: np.ndarray | None
    # adata
    _adata_ref: AnnData
    _adata_new: AnnData | None
    _obs: pd.DataFrame | None
    _obsm: _DimDict | None
    _labels: pd.Series | None
    _indices: np.ndarray | None
    _distances: np.ndarray | None

    def _get_rng(self, params: dict[str, object]) -> np.random.Generator | None:
        if self._rng is None:  # indicates we want non-determinism
            return None
        random_state = params.get("random_state", 0)
        return _LegacyRng(random_state)

    def _init_umap(self, adata: AnnData, keys: _EmbeddingKeys, graph: CSBase) -> None:
        from umap import UMAP

        from ._umap import _resolve_compatibility_layout, _umap_layout_kw

        params = adata.uns[keys.uns]["params"]
        rng = self._get_rng(params)
        # transform with the pipeline that made the reference embedding
        compat_layout = _resolve_compatibility_layout(
            params.get("compatibility_layout", True)
        )
        self._umap = UMAP(
            **_umap_layout_kw(compatibility_layout=compat_layout),
            metric=self._metric,
            random_state=_legacy_random_state(rng),
            # the compatibility pipeline is only reproducible single-threaded
            n_jobs=1 if rng is not None and compat_layout else -1,
        )

        self._umap._initial_alpha = self._umap.learning_rate
        self._umap._raw_data = self._rep
        self._umap.knn_dists = None

        self._umap._validate_parameters()

        self._umap.embedding_ = adata.obsm[keys.obsm]
        self._umap.graph_ = graph  # umap ≥0.6.1’s `transform` needs it
        self._umap._sparse_data = isinstance(self._rep, CSBase)
        self._umap._small_data = self._rep.shape[0] < 4096
        self._umap._metric_kwds = self._metric_kwds

        self._umap._n_neighbors = self._n_neighbors
        self._umap.n_neighbors = self._n_neighbors

        self._umap._knn_search_index = self._nnd_idx

        self._umap._a = adata.uns[keys.uns]["params"]["a"]
        self._umap._b = adata.uns[keys.uns]["params"]["b"]

        self._umap._input_hash = None

    def _init_pynndescent(
        self, distances: CSBase, rng: np.random.Generator | None
    ) -> None:
        from pynndescent import NNDescent

        # each observation, then its neighbors; rows may differ in length, so pad with -1 (unknown)
        d = distances.tocsr()
        counts = np.diff(d.indptr)
        init_indices = np.full(
            (d.shape[0], counts.max(initial=0) + 1), -1, d.indices.dtype
        )
        init_indices[:, 0] = np.arange(d.shape[0])
        rows = np.repeat(np.arange(d.shape[0]), counts)
        init_indices[rows, 1 + np.arange(d.nnz) - d.indptr[rows]] = d.indices

        self._nnd_idx = NNDescent(
            data=self._rep,
            metric=self._metric,
            metric_kwds=self._metric_kwds,
            n_neighbors=self._n_neighbors,
            init_graph=init_indices,
            random_state=_legacy_random_state(rng),
        )

    def _init_neighbors(self, adata: AnnData, neighbors_key: str | None) -> None:
        neighbors = NeighborsView(adata, neighbors_key)

        # V2’s searches (with `search` in params) don’t count the observation itself, umap-learn does
        self._n_neighbors = min(
            neighbors["params"]["n_neighbors"] + ("search" in neighbors["params"]),
            adata.n_obs - 1,  # umap-learn can’t query every reference observation
        )

        if (use_rep := _use_from_uns(neighbors["params"])) is not None:
            self._use_rep = use_rep
            self._rep = _choose_representation_compat(
                adata, use_rep=self._use_rep, n_pcs=None
            )
        elif "n_pcs" in neighbors["params"]:
            self._use_rep = "X_pca"
            self._n_pcs = neighbors["params"]["n_pcs"]
            self._rep = adata.obsm["X_pca"][:, : self._n_pcs]
        elif adata.n_vars > settings.N_PCS and "X_pca" in adata.obsm:
            # Neither `use_rep` nor `n_pcs` was recorded, meaning `pp.neighbors`
            # ran with its own `n_pcs=None` default, which uses the full stored
            # PCA representation unsliced (see `_get_pca_or_small_x`). Slicing
            # to `settings.N_PCS` here would silently use a different, smaller
            # representation than the one that actually produced this
            # neighbor graph whenever more than `settings.N_PCS` components
            # were computed.
            self._use_rep = "X_pca"
            self._rep = adata.obsm["X_pca"]
            self._n_pcs = self._rep.shape[1]

        self._metric_kwds = neighbors["params"].get("metric_kwds", {})
        self._metric = neighbors["params"]["metric"]

        self._init_pynndescent(
            neighbors["distances"], rng=self._get_rng(neighbors["params"])
        )

    def _init_pca(self, adata: AnnData) -> None:
        # PCA from old scanpy versions has no `params`, use `pp.pca`’s defaults
        params = adata.uns["pca"].get("params", {})
        self._pca_centered = params.get("zero_center", True)
        self._pca_mask = _check_mask(
            adata,
            _mask_arg(None, params.get("mask_var"), dim="var"),
            "var",
        )

        keys = _existing_preset_keys(adata, "pca")
        basis = adata.varm["PCs" if keys is None else keys.varm]
        self._pca_basis = basis if self._pca_mask is None else basis[self._pca_mask]

        x = adata.X
        if self._pca_mask is not None:
            x = x[:, self._pca_mask]
        self._pca_mean = (
            np.asarray(mean(x, axis=0)).ravel() if self._pca_centered else None
        )

    def __init__(
        self,
        adata: AnnData,
        neighbors_key: str | None = None,
        *,
        rng: np.random.Generator | Default | None = Default(
            "adata.uns['umap']['params'].get('random_state', 0)"
        ),
    ) -> None:
        # assume rep is X if all initializations fail to identify it
        self._rep = adata.X
        self._use_rep = "X"

        self._rng = (
            None
            if rng is None
            else np.random.default_rng(None if isinstance(rng, Default) else rng)
        )

        self._n_pcs = None

        self._adata_ref = adata
        self._adata_new: AnnData | None = None

        if "pca" in adata.uns:
            self._init_pca(adata)

        if neighbors_key is None:
            neighbors_key = "neighbors"

        if neighbors_key in adata.uns:
            self._init_neighbors(adata, neighbors_key)
        else:
            msg = (
                f'There is no neighbors data in `adata.uns["{neighbors_key}"]`.\n'
                "Please run pp.neighbors."
            )
            raise ValueError(msg)

        if keys := _existing_preset_keys(adata, "umap"):
            neighbors = NeighborsView(adata, neighbors_key)
            # only `distances` are required; `UMAP.transform` just needs the graph’s shape
            graph = "connectivities" if "connectivities" in neighbors else "distances"
            self._init_umap(adata, keys, neighbors[graph])

        self._obsm = None
        self._obs = None
        self._labels = None

        self._indices = None
        self._distances = None

    def _pca(self, n_pcs=None):
        x = self._adata_new.X
        if self._pca_mask is not None:
            x = x[:, self._pca_mask]
        basis = self._pca_basis[:, :n_pcs]
        x_pca = np.asarray(x @ basis)
        if self._pca_mean is not None:
            x_pca -= self._pca_mean @ basis
        return x_pca

    def _same_rep(self):
        adata = self._adata_new
        if self._n_pcs is not None:
            return self._pca(self._n_pcs)
        # fall back to `.X` if the representation is missing in the new object
        with contextlib.suppress(KeyError, ValueError):
            return _choose_representation_compat(
                adata, use_rep=self._use_rep, n_pcs=None
            )
        # the reference’s PCA is missing in the new object: project onto its PCs
        if (
            "pca" in self._adata_ref.uns
            and (keys := _existing_preset_keys(self._adata_ref, "pca")) is not None
            and self._use_rep == keys.obsm
        ):
            return self._pca()
        return adata.X

    def fit(self, adata_new: AnnData) -> None:
        """Map `adata_new` to the same representation as `adata`.

        This function identifies the representation which was used to
        calculate neighbors in 'adata' and maps `adata_new` to
        this representation.
        Variables (`n_vars` and `var_names`) of `adata_new` should be the same
        as in `adata`.

        `adata` refers to the :class:`~anndata.AnnData` object
        that is passed during the initialization of an Ingest instance.
        """
        raise_not_implemented_error_if_backed_type(adata_new.X, "Ingest.fit")
        ref_var_names = self._adata_ref.var_names.str.upper()
        new_var_names = adata_new.var_names.str.upper()

        if not ref_var_names.equals(new_var_names):
            msg = (
                "Variables in the new adata are different "
                "from variables in the reference adata"
            )
            raise ValueError(msg)

        self._obs = pd.DataFrame(index=adata_new.obs.index)
        self._obsm = _DimDict(adata_new.n_obs, axis=0)

        self._adata_new = adata_new
        self._obsm["rep"] = self._same_rep()

    def neighbors(self, k=None, queue_size=5, epsilon=0.1, random_state=0):
        """Calculate neighbors of `adata_new` observations in `adata`.

        This function calculates `k` neighbors in `adata` for
        each observation of `adata_new`.
        """
        from umap.umap_ import INT32_MAX, INT32_MIN

        random_state = check_random_state(random_state)
        rng_state = random_state.randint(INT32_MIN, INT32_MAX, 3).astype(np.int64)

        test = self._obsm["rep"]

        if k is None:
            k = self._n_neighbors

        self._nnd_idx.search_rng_state = rng_state
        self._indices, self._distances = self._nnd_idx.query(test, k, epsilon)

    def _umap_transform(self):
        return self._umap.transform(self._obsm["rep"])

    def map_embedding(self, method):
        """Map embeddings of `adata` to `adata_new`.

        This function infers embeddings, specified by `method`,
        for `adata_new` from existing embeddings in `adata`.
        `method` can be 'umap' or 'pca'.
        """
        if method == "umap":
            self._obsm["X_umap"] = self._umap_transform()
        elif method == "pca":
            self._obsm["X_pca"] = self._pca()
        else:
            msg = "Ingest supports only umap and pca embeddings for now."
            raise NotImplementedError(msg)

    def _knn_classify(self, labels):
        # ensure it's categorical
        cat_array: pd.Series = self._adata_ref.obs[labels].astype("category")
        values = [cat_array.iloc[inds].mode()[0] for inds in self._indices]
        return pd.Categorical(values=values, categories=cat_array.cat.categories)

    def map_labels(self, labels, method):
        """Map labels of `adata` to `adata_new`.

        This function infers `labels` for `adata_new.obs`
        from existing labels in `adata.obs`.
        `method` can be only 'knn'.
        """
        if method == "knn":
            self._obs[labels] = self._knn_classify(labels)
        else:
            msg = "Ingest supports knn labeling for now."
            raise NotImplementedError(msg)

    def to_adata(self, *, inplace: bool = False) -> AnnData | None:
        """Return `adata_new` with mapped embeddings and labels.

        If `inplace=False` returns a copy of `adata_new`
        with mapped embeddings and labels in `obsm` and `obs` correspondingly.
        If `inplace=True` returns nothing and updates `adata_new.obsm`
        and `adata_new.obs` with mapped embeddings and labels.
        """
        adata = self._adata_new if inplace else self._adata_new.copy()

        adata.obsm.update(self._obsm)

        for key in self._obs:
            adata.obs[key] = self._obs[key]

        if not inplace:
            return adata

    def to_adata_joint(
        self, batch_key="batch", batch_categories=None, index_unique="-"
    ):
        """Return concatenated object.

        This function returns the new :class:`~anndata.AnnData` object
        with concatenated existing embeddings and labels of 'adata'
        and inferred embeddings and labels for `adata_new`.
        """
        adata = self._adata_ref.concatenate(
            self._adata_new,
            batch_key=batch_key,
            batch_categories=batch_categories,
            index_unique=index_unique,
        )

        obs_update = self._obs.copy()
        obs_update.index = adata[adata.obs[batch_key] == "1"].obs_names
        adata.obs.update(obs_update)

        for key in self._obsm:
            if key in self._adata_ref.obsm:
                adata.obsm[key] = np.vstack((
                    self._adata_ref.obsm[key],
                    self._obsm[key],
                ))

        pca_keys = _existing_preset_keys(self._adata_ref, "pca")
        skip = {"X", pca_keys.obsm if pca_keys else "X_pca"}
        match self._use_rep:
            case MultiAcc(dim="obs", k=key) | str(key) if key not in skip:
                adata.obsm[key] = np.vstack((
                    self._adata_ref.obsm[key],
                    self._obsm["rep"],
                ))

        if keys := _existing_preset_keys(self._adata_ref, "umap"):
            adata.uns[keys.uns] = self._adata_ref.uns[keys.uns]
        if keys := _existing_preset_keys(self._adata_ref, "pca"):
            adata.varm[keys.varm] = self._adata_ref.varm[keys.varm]
            adata.uns[keys.obsm] = self._adata_ref.uns[keys.obsm]

        return adata
