"""Helper functions for accessing data."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from anndata import AnnData
from scverse_misc import Deprecation, deprecated_arg

from .._compat import CSBase
from .._docs import DEPR_RAW
from ._types import AdRef, ArrAcc, LayerAcc, MultiAcc  # noqa: TC001  # Needed at runtime for autodoc / Sphinx typing.get_type_hints
from ._use import _get_arr, _ref_names, _resolve_layer, _resolve_obs

if TYPE_CHECKING:
    from collections.abc import Collection, Iterable, Mapping
    from typing import Any, Literal


# --------------------------------------------------------------------------------
# Plotting data helpers
# --------------------------------------------------------------------------------


# TODO: implement diffxpy method, make singledispatch
def rank_genes_groups_df(
    adata: AnnData,
    group: str | Iterable[str] | None,
    *,
    key: str = "rank_genes_groups",
    pval_cutoff: float | None = None,
    log2fc_min: float | None = None,
    log2fc_max: float | None = None,
    gene_symbols: str | None = None,
) -> pd.DataFrame:
    """Get :func:`scanpy.tl.rank_genes_groups` results in the form of a :class:`~pandas.DataFrame`.

    Params
    ------
    adata
        Object to get results from.
    group
        Which group (as in :func:`scanpy.tl.rank_genes_groups`'s `groupby`
        argument) to return results from. Can be a list. All groups are
        returned if groups is `None`.
    key
        Key differential expression groups were stored under.
    pval_cutoff
        Return only adjusted p-values below the  cutoff.
    log2fc_min
        Minimum logfc to return.
    log2fc_max
        Maximum logfc to return.
    gene_symbols
        Column name in `.var` DataFrame that stores gene symbols. Specifying
        this will add that column to the returned dataframe.

    Example
    -------
    >>> import scanpy as sc
    >>> pbmc = sc.datasets.pbmc68k_reduced()
    >>> sc.tl.rank_genes_groups(pbmc, groupby="louvain")
    >>> dedf = sc.get.rank_genes_groups_df(pbmc, group="0")

    """
    if isinstance(group, str):
        group = [group]
    if group is None:
        group = list(adata.uns[key]["names"].dtype.names)
    method = adata.uns[key]["params"]["method"]
    if method == "logreg":
        colnames = ["names", "scores"]
    else:
        colnames = ["names", "scores", "logfoldchanges", "pvals", "pvals_adj"]

    d = [pd.DataFrame(adata.uns[key][c])[group] for c in colnames]
    d = pd.concat(d, axis=1, names=[None, "group"], keys=colnames)
    d = d.stack(level=1, future_stack=True).reset_index()  # noqa: PD013
    d["group"] = pd.Categorical(d["group"], categories=group)
    d = d.sort_values(["group", "level_0"]).drop(columns="level_0")

    if method != "logreg":
        if pval_cutoff is not None:
            d = d[d["pvals_adj"] < pval_cutoff]
        if log2fc_min is not None:
            d = d[d["logfoldchanges"] > log2fc_min]
        if log2fc_max is not None:
            d = d[d["logfoldchanges"] < log2fc_max]
    if gene_symbols is not None:
        d = d.join(adata.var[gene_symbols], on="names")

    for pts, name in {"pts": "pct_nz_group", "pts_rest": "pct_nz_reference"}.items():
        if pts in adata.uns[key]:
            pts_df = (
                adata
                .uns[key][pts][group]
                .rename_axis(index="names")
                .reset_index()
                .melt(id_vars="names", var_name="group", value_name=name)
            )
            d = d.merge(pts_df)

    # remove group column for backward compat if len(group) == 1
    if len(group) == 1:
        del d["group"]

    return d.reset_index(drop=True)


def _check_indices(
    dim_df: pd.DataFrame,
    alt_index: pd.Index,
    *,
    dim: Literal["obs", "var"],
    keys: Iterable[str],
    alias_index: pd.Index | None = None,
    use_raw: bool = False,
) -> tuple[list[str], list[str], list[str]]:
    """Check indices for `obs_df` and `var_df`."""
    alt_repr = "adata.raw" if use_raw else "adata"

    alt_dim = ("obs", "var")[dim == "obs"]

    alias_name = None
    if alias_index is not None:
        alt_names = pd.Series(alt_index, index=alias_index)
        alias_name = alias_index.name
        alt_search_repr = f"{alt_dim}['{alias_name}']"
    else:
        alt_names = pd.Series(alt_index, index=alt_index)
        alt_search_repr = f"{alt_dim}_names"

    col_keys = []
    index_keys = []
    index_aliases = []
    not_found = []

    # check that adata.obs does not contain duplicated columns
    # if duplicated columns names are present, they will
    # be further duplicated when selecting them.
    if not dim_df.columns.is_unique:
        dup_cols = dim_df.columns[dim_df.columns.duplicated()].tolist()
        msg = (
            f"adata.{dim} contains duplicated columns. Please rename or remove "
            "these columns first.\n`"
            f"Duplicated columns {dup_cols}"
        )
        raise ValueError(msg)

    if not alt_index.is_unique:
        msg = (
            f"{alt_repr}.{alt_dim}_names contains duplicated items\n"
            f"Please rename these {alt_dim} names first for example using "
            f"`adata.{alt_dim}_names_make_unique()`"
        )
        raise ValueError(msg)

    # use only unique keys, otherwise duplicated keys will
    # further duplicate when reordering the keys later in the function
    for key in dict.fromkeys(keys):
        if key in dim_df.columns:
            col_keys.append(key)
            if key in alt_names.index:
                msg = f"The key {key!r} is found in both adata.{dim} and {alt_repr}.{alt_search_repr}."
                raise KeyError(msg)
        elif key in alt_names.index:
            val = alt_names[key]
            if isinstance(val, pd.Series):
                # while var_names must be unique, adata.var[gene_symbols] does not
                # It's still ambiguous to refer to a duplicated entry though.
                assert alias_index is not None
                msg = f"Found duplicate entries for {key!r} in {alt_repr}.{alt_search_repr}."
                raise KeyError(msg)
            index_keys.append(val)
            index_aliases.append(key)
        else:
            not_found.append(key)
    if len(not_found) > 0:
        msg = (
            f"Could not find keys {not_found!r} in columns of `adata.{dim}` or in"
            f" {alt_repr}.{alt_search_repr}."
        )
        raise KeyError(msg)

    return col_keys, index_keys, index_aliases


def _get_array_values(
    x,
    /,
    dim_names: pd.Index,
    keys: Iterable[str],
    *,
    axis: Literal[0, 1],
    backed: bool,
):
    # TODO: This should be made easier on the anndata side
    mutable_idxer = [slice(None), slice(None)]
    idx = dim_names.get_indexer(keys)

    # for backed AnnData is important that the indices are ordered
    if backed:
        idx_order = np.argsort(idx)
        rev_idxer = mutable_idxer.copy()
        mutable_idxer[axis] = idx[idx_order]
        rev_idxer[axis] = np.argsort(idx_order)
        matrix = x[tuple(mutable_idxer)][tuple(rev_idxer)]
    else:
        mutable_idxer[axis] = idx
        matrix = x[tuple(mutable_idxer)]

    if isinstance(matrix, CSBase):
        matrix = matrix.toarray()

    return matrix


def _normalize_accs(
    accs: Mapping[str, ArrAcc | AdRef | str] | Iterable[ArrAcc | AdRef | str],
) -> list[tuple[str, ArrAcc | AdRef | str]]:
    from collections.abc import Iterable, Mapping

    if isinstance(accs, Mapping):
        return list(accs.items())
    if isinstance(accs, Iterable) and not isinstance(accs, str):
        acc_list = list(accs)
        try:
            names = _ref_names(acc_list)
            return list(zip(names, acc_list, strict=True))
        except ValueError as e:
            msg = f"{e} Pass a mapping from column names to accessors to specify unique column names."
            raise ValueError(msg) from None
    msg = f"`accs` must be a Mapping or an Iterable of accessors, got {type(accs).__name__}."
    raise TypeError(msg)


def _dim_for_str_acc(adata: AnnData, acc: str) -> Literal["obs", "var"] | None:
    from ._types import AdRef, GraphAcc, MultiAcc

    try:
        from anndata.acc import A

        resolved = A.resolve(acc)
        if isinstance(resolved, AdRef):
            return next(iter(resolved.dims))
        if isinstance(resolved, MultiAcc | GraphAcc):
            return resolved.dim
    except (ValueError, KeyError, TypeError, ImportError):
        pass
    return "obs" if acc in adata.obs else "var" if acc in adata.var else None


def _dim_for_acc(
    adata: AnnData, acc: ArrAcc | AdRef | str
) -> Literal["obs", "var"] | None:
    from ._types import AdRef, GraphAcc, MultiAcc

    if isinstance(acc, str):
        return _dim_for_str_acc(adata, acc)
    if isinstance(acc, AdRef):
        return next(iter(acc.dims))
    if isinstance(acc, MultiAcc | GraphAcc):
        return acc.dim
    n_rows = (
        len(acc)
        if isinstance(acc, pd.Series | pd.DataFrame)
        else acc.shape[0]
        if isinstance(acc, np.ndarray | CSBase)
        else None
    )
    res: Literal["obs", "var"] | None = None
    if n_rows is not None:
        if hasattr(acc, "index") and acc.index.equals(adata.obs_names):
            res = "obs"
        elif hasattr(acc, "index") and acc.index.equals(adata.var_names):
            res = "var"
        elif n_rows == adata.n_obs:
            res = "obs"
        elif n_rows == adata.n_vars:
            res = "var"
    return res


def _detect_dim(
    adata: AnnData,
    named_accs: list[tuple[str, ArrAcc | AdRef | str]],
    dim: Literal["obs", "var"] | None,
) -> Literal["obs", "var"]:
    detected: set[Literal["obs", "var"]] = {
        d for _, acc in named_accs if (d := _dim_for_acc(adata, acc)) is not None
    }

    if dim is not None:
        if any(d != dim for d in detected):
            msg = f"All accessors must align along expected dimension {dim!r}, but found {detected}."
            raise ValueError(msg)
        return dim
    if len(detected) > 1:
        msg = f"All accessors must align along the same dimension ('obs' or 'var'), but found {detected}."
        raise ValueError(msg)
    if len(detected) == 1:
        return next(iter(detected))
    return "obs"


def _val_to_chunk(
    val: Any,
    name: str,
    expected_index: pd.Index,
) -> pd.Series | pd.DataFrame:
    if isinstance(val, pd.Series):
        s = val.copy()
        s.name = name
        s.index = expected_index
        return s
    if isinstance(val, pd.DataFrame):
        df_chunk = val.copy()
        df_chunk.index = expected_index
        df_chunk.columns = (
            [name]
            if df_chunk.shape[1] == 1
            else [f"{name}_{c}" for c in df_chunk.columns]
        )
        return df_chunk
    if isinstance(val, CSBase):
        val = val.toarray()

    arr = np.asarray(val)
    if arr.ndim > 2:
        msg = f"Unsupported array dimensionality {arr.ndim}."
        raise ValueError(msg)
    if arr.ndim == 1 or (arr.ndim == 2 and arr.shape[1] == 1):
        return pd.Series(np.ravel(arr), index=expected_index, name=name)
    if arr.ndim == 2:
        cols = [f"{name}_{i}" for i in range(arr.shape[1])]
        return pd.DataFrame(arr, index=expected_index, columns=cols)
    msg = f"Unsupported array dimensionality {arr.ndim}."
    raise ValueError(msg)


def _extract_chunk(
    adata: AnnData,
    name: str,
    acc: ArrAcc | AdRef | str,
    target_dim: Literal["obs", "var"],
    expected_index: pd.Index,
) -> pd.Series | pd.DataFrame:
    if isinstance(acc, pd.Series | pd.DataFrame | np.ndarray | CSBase):
        val = acc
    elif isinstance(acc, str):
        if target_dim == "obs" and acc in adata.obs:
            val = adata.obs[acc]
        elif target_dim == "var" and acc in adata.var:
            val = adata.var[acc]
        else:
            try:
                from anndata.acc import A
            except ImportError:
                msg = "anndata>=0.13.3 is required for anndata.acc accessor extraction"
                raise ImportError(msg) from None

            val = adata[A.resolve(acc)]
    else:
        val = adata[acc]

    return _val_to_chunk(val, name, expected_index)


def df(
    adata: AnnData,
    accs: Mapping[str, ArrAcc | AdRef | str] | Iterable[ArrAcc | AdRef | str],
    *,
    dim: Literal["obs", "var"] | None = None,
) -> pd.DataFrame:
    r"""Extract a DataFrame from AnnData using `anndata.acc` accessors.

    Parameters
    ----------
    adata
        AnnData object to extract values from.
    accs
        Accessors or references to extract. Can be:
        - A :class:`~collections.abc.Mapping` of column names to accessors or references, e.g.
          `{"cluster": A.obs["louvain"], "CD8A": A.var["CD8A"], "umap_0": A.obsm["X_umap"][:, 0]}`.
        - An :class:`~collections.abc.Iterable` of accessors or references. If all references
          point into the same source (e.g. `[A.var["CD8A"], A.var["CD8B"]]`), column names are
          inferred from the index (`['CD8A', 'CD8B']`). If references point into different sources
          or have multiple columns, names must be explicitly provided via a mapping.
    dim
        Expected alignment dimension (``"obs"`` or ``"var"``). If ``None``,
        inferred from the accessors. All extracted values must align along the same dimension.

    Returns
    -------
    A DataFrame with `adata.obs_names` (if observation-aligned) or
    `adata.var_names` (if variable-aligned) as its index.
    """
    named_accs = _normalize_accs(accs)
    target_dim = _detect_dim(adata, named_accs, dim)
    expected_index = adata.obs_names if target_dim == "obs" else adata.var_names

    chunks = [
        _extract_chunk(adata, name, acc, target_dim, expected_index)
        for name, acc in named_accs
    ]

    # Collision check
    col_names: list[str] = []
    for c in chunks:
        if isinstance(c, pd.Series):
            col_names.append(str(c.name))
        else:
            col_names.extend(str(col) for col in c.columns)

    if len(col_names) != len(set(col_names)):
        duplicates = sorted({x for x in col_names if col_names.count(x) > 1})
        msg = f"Duplicate column name(s) in result: {duplicates}. Pass a mapping with unique column names."
        raise ValueError(msg)

    return pd.concat(chunks, axis=1) if chunks else pd.DataFrame(index=expected_index)


@deprecated_arg("layer", Deprecation("1.13.0", "Use `use` instead."))
@deprecated_arg("use_raw", DEPR_RAW)
def obs_df(
    adata: AnnData,
    keys: Collection[str] = (),
    obsm_keys: Iterable[tuple[str, int]] = (),
    *,
    use: LayerAcc | str | None = None,
    gene_symbols: str | None = None,
    # deprecated
    layer: str | None = None,
    use_raw: bool = False,
) -> pd.DataFrame:
    r"""Return values for observations in adata.

    Params
    ------
    adata
        AnnData object to get values from.
    keys
        Keys from either `.var_names`, `.var[gene_symbols]`, or `.obs.columns`.
    obsm_keys
        Tuples of `(key from obsm, column index of obsm[key])`.
    use
        Which layer of `adata` to use as expression values, e.g. `A.layers['counts']`.
        :class:`str`\ s are :meth:`~anndata.acc.AdAcc.resolve`\ d, e.g. `'layers.counts'`.
    gene_symbols
        Column of `adata.var` to search for `keys` in.
    layer
        A key of :attr:`~anndata.AnnData.layers`, i.e. `layer='k'` is `use=A.layers['k']`.
    use_raw
        Whether to get expression values from `adata.raw`.

    Returns
    -------
    A dataframe with `adata.obs_names` as index, and values specified by `keys`
    and `obsm_keys`.

    Examples
    --------
    Getting value for plotting:

    >>> import scanpy as sc
    >>> pbmc = sc.datasets.pbmc68k_reduced()
    >>> plotdf = sc.get.obs_df(
    ...     pbmc, keys=["CD8B", "n_genes"], obsm_keys=[("X_umap", 0), ("X_umap", 1)]
    ... )
    >>> plotdf.columns.astype("string")
    Index(['CD8B', 'n_genes', 'X_umap-0', 'X_umap-1'], dtype='string')
    >>> plotdf.plot.scatter("X_umap-0", "X_umap-1", c="CD8B")  # doctest: +SKIP
    <Axes: xlabel='X_umap-0', ylabel='X_umap-1'>

    Calculating mean expression for marker genes by cluster:

    >>> pbmc = sc.datasets.pbmc68k_reduced()
    >>> marker_genes = ["CD79A", "MS4A1", "CD8A", "CD8B", "LYZ"]
    >>> genedf = sc.get.obs_df(pbmc, keys=["louvain", *marker_genes])
    >>> grouped = genedf.groupby("louvain", observed=True)
    >>> mean, var = grouped.mean(), grouped.var()

    """
    if isinstance(keys, str):
        keys = [keys]
    if use_raw:
        assert layer is None, (
            "Cannot specify use_raw=True and a layer at the same time."
        )
        var = adata.raw.var
    else:
        var = adata.var
    alias_index = pd.Index(var[gene_symbols]) if gene_symbols is not None else None

    obs_cols, var_idx_keys, var_symbols = _check_indices(
        adata.obs,
        var.index,
        dim="obs",
        keys=keys,
        alias_index=alias_index,
        use_raw=use_raw,
    )

    # Make df
    df = pd.DataFrame(index=adata.obs_names)

    # add var values
    if len(var_idx_keys) > 0:
        matrix = _get_array_values(
            _get_arr(adata, _resolve_layer(use), layer=layer, use_raw=use_raw),
            var.index,
            var_idx_keys,
            axis=1,
            backed=adata.isbacked,
        )
        df = pd.concat(
            [df, pd.DataFrame(matrix, columns=var_symbols, index=adata.obs_names)],
            axis=1,
        )

    # add obs values
    if len(obs_cols) > 0:
        df = pd.concat([df, adata.obs[obs_cols]], axis=1)

    # reorder columns to given order (including duplicates keys if present)
    if keys:
        df = df[keys]

    for k, idx in obsm_keys:
        added_k = f"{k}-{idx}"
        val = adata.obsm[k]
        if isinstance(val, np.ndarray):
            df[added_k] = np.ravel(val[:, idx])
        elif isinstance(val, CSBase):
            df[added_k] = np.ravel(val[:, idx].toarray())
        elif isinstance(val, pd.DataFrame):
            df[added_k] = val.loc[:, idx]

    return df


@deprecated_arg("layer", Deprecation("1.13.0", "Use `use` instead."))
def var_df(
    adata: AnnData,
    keys: Collection[str] = (),
    varm_keys: Iterable[tuple[str, int]] = (),
    *,
    use: LayerAcc | str | None = None,
    # deprecated
    layer: str | None = None,
) -> pd.DataFrame:
    r"""Return values for observations in adata.

    Params
    ------
    adata
        AnnData object to get values from.
    keys
        Keys from either `.obs_names`, or `.var.columns`.
    varm_keys
        Tuples of `(key from varm, column index of varm[key])`.
    use
        Which layer of `adata` to use as expression values, e.g. `A.layers['counts']`.
        :class:`str`\ s are :meth:`~anndata.acc.AdAcc.resolve`\ d, e.g. `'layers.counts'`.
    layer
        A key of :attr:`~anndata.AnnData.layers`, i.e. `layer='k'` is `use=A.layers['k']`.

    Returns
    -------
    A dataframe with `adata.var_names` as index, and values specified by `keys`
    and `varm_keys`.

    """
    # Argument handling
    if isinstance(keys, str):
        keys = [keys]
    var_cols, obs_idx_keys, _ = _check_indices(
        adata.var, adata.obs_names, dim="var", keys=keys
    )

    # initialize df
    df = pd.DataFrame(index=adata.var.index)

    if len(obs_idx_keys) > 0:
        matrix = _get_array_values(
            _get_arr(adata, _resolve_layer(use), layer=layer),
            adata.obs_names,
            obs_idx_keys,
            axis=0,
            backed=adata.isbacked,
        ).T
        df = pd.concat(
            [df, pd.DataFrame(matrix, columns=obs_idx_keys, index=adata.var_names)],
            axis=1,
        )

    # add obs values
    if len(var_cols) > 0:
        df = pd.concat([df, adata.var[var_cols]], axis=1)

    # reorder columns to given order
    if keys:
        df = df[keys]

    for k, idx in varm_keys:
        added_k = f"{k}-{idx}"
        val = adata.varm[k]
        if isinstance(val, np.ndarray):
            df[added_k] = np.ravel(val[:, idx])
        elif isinstance(val, CSBase):
            df[added_k] = np.ravel(val[:, idx].toarray())
        elif isinstance(val, pd.DataFrame):
            df[added_k] = val.loc[:, idx]
    return df


def pca(adata: AnnData, *, use: MultiAcc | str | None = None) -> AnnData:
    r"""Return PCA results as an :class:`~anndata.AnnData` indexed by component.

    The principal components (not the genes) become the variables,
    so per-component quantities like the variance ratio become `.var` columns.
    Useful for feeding into functions that expect an axis to rank over,
    e.g. :func:`~scanpy.pl.ranking`.

    Parameters
    ----------
    adata
        Annotated data matrix with PCA computed, e.g. via :func:`~scanpy.pp.pca`.
    use
        Where :func:`~scanpy.pp.pca` wrote the embedding, i.e. the `out` passed to it,
        e.g. `A.obsm['p']` (with its `.uns` entry `'p'`).
        :class:`str`\ s are :meth:`~anndata.acc.AdAcc.resolve`\ d.
        If :data:`None`, the default places.

    Returns
    -------
    An :class:`~anndata.AnnData` with:

    `.X`
        the PCA embedding (e.g. `adata.obsm['X_pca']`), observations × components.
    `.obs`
        `adata.obs`, unchanged.
    `.var`
        one row per principal component (named `PC1`, `PC2`, …),
        with `variance` and `variance_ratio` columns
        taken from the `.uns` entry (e.g. `adata.uns['pca']`).

    Examples
    --------

    ..  exec-jupyter::

        import scanpy as sc
        sc.settings.preset = sc.Preset.ScanpyV2Preview
        adata = sc.datasets.pbmc68k_reduced()
        sc.get.pca(adata)

    """
    from .._keys import _embedding_keys
    from .._settings import Default
    from ..preprocessing._pca import PCA_KINDS, _pca_dests
    from ._out import _out_dests

    # find the `.uns` entry the way `pp.pca(out=use)` named it
    key, _ = _out_dests(
        False if use is None else _resolve_obs(use),
        None,
        dests=_pca_dests,
        kinds=PCA_KINDS,
        uns=True,
        default=Default(),
    )
    keys = _embedding_keys("pca", key)
    info = adata.uns[keys.uns]
    x = adata.obsm[keys.obsm]
    n_comps = x.shape[1]
    var = pd.DataFrame(
        {"variance": info["variance"], "variance_ratio": info["variance_ratio"]},
        index=[f"PC{i + 1}" for i in range(n_comps)],
    )
    return AnnData(X=x, obs=adata.obs, var=var)
