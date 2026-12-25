"""Computes a dendrogram based on a given categorical observation."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from pandas.api.types import CategoricalDtype
from scverse_misc import Deprecation, deprecated_arg

from .. import logging as logg
from .._docs import DEPR_KEY_ADDED, DEPR_RAW, doc_out_key
from .._utils import (
    _doc_params,
    check_use_raw,
    own_deprecations,
    raise_not_implemented_error_if_backed_type,
)
from ..get import obs_df
from ..get._out import _legacy_out, _out_uns, _set_uns
from ..get._types import AdRef
from ..get._uns import _use_to_uns
from ..get._use import _obs_col, _resolve_obs
from ..neighbors._doc import doc_n_pcs, doc_use_rep
from ._utils import _choose_representation_compat

if TYPE_CHECKING:
    from collections.abc import Sequence
    from typing import Any

    from anndata import AnnData

    from ..get._types import ItemAcc, RepAcc


@_doc_params(
    n_pcs=doc_n_pcs,
    use_rep=doc_use_rep,
    out=doc_out_key(
        "the dendrogram information",
        example="A.uns['dendro']",
        default="`.uns[f'dendrogram_{groupby}']` (with `groupby` joined by `_`)",
        key_added="`key_added='k'` is `out=A.uns['k']`.",
    ),
)
@deprecated_arg("key_added", DEPR_KEY_ADDED)
@deprecated_arg("use_rep", Deprecation("1.13.0", "Use `use` instead."))
@deprecated_arg("use_raw", DEPR_RAW)
@deprecated_arg(
    "inplace", Deprecation("1.13.0", "Use `out=True` instead of `inplace=False`.")
)
def dendrogram(  # noqa: PLR0913
    adata: AnnData,
    groupby: AdRef | str | Sequence[AdRef | str],
    *,
    n_pcs: int | None = None,
    use: RepAcc | str | None = None,
    var_names: Sequence[str] | None = None,
    use_raw: bool | None = None,
    cor_method: str = "pearson",
    linkage_method: str = "complete",
    optimal_ordering: bool = False,
    out: ItemAcc | str | bool = False,
    # deprecated
    key_added: str | None = None,
    use_rep: str | None = None,
    inplace: bool = True,
) -> dict[str, Any] | None:
    r"""Compute a hierarchical clustering for the given `groupby` categories.

    By default, the PCA representation is used unless `.X`
    has less than 50 variables.

    Alternatively, a list of `var_names` (e.g. genes) can be given.

    Average values of either `var_names` or components are used
    to compute a correlation matrix.

    The hierarchical clustering can be visualized using
    :func:`scanpy.pl.dendrogram` or multiple other visualizations
    that can include a dendrogram: :func:`~scanpy.pl.matrixplot`,
    :func:`~scanpy.pl.heatmap`, :func:`~scanpy.pl.dotplot`,
    and :func:`~scanpy.pl.stacked_violin`.

    .. note::
        The computation of the hierarchical clustering is based on predefined
        groups and not per cell. The correlation matrix is computed using by
        default pearson but other methods are available.

    .. array-support:: tl.dendrogram

    Parameters
    ----------
    adata
        Annotated data matrix
    groupby
        The observations grouping(s) to cluster.
        Given by references like `A.obs['leiden']`, or by column names
        (:class:`str`\ s are :meth:`~anndata.acc.AdAcc.resolve`\ d with :attr:`~scanpy.Preset.ScanpyV2Preview`).
    {n_pcs}
    {use_rep}
    var_names
        List of var_names to use for computing the hierarchical clustering.
        If `var_names` is given, then `use` and `n_pcs` are ignored.
    use_raw
        Only when `var_names` is not None.
        Use `raw` attribute of `adata` if present.
    cor_method
        Correlation method to use.
        Options are 'pearson', 'kendall', and 'spearman'
    linkage_method
        Linkage method to use. See :func:`scipy.cluster.hierarchy.linkage`
        for more information.
    optimal_ordering
        Same as the optimal_ordering argument of :func:`scipy.cluster.hierarchy.linkage`
        which reorders the linkage matrix so that the distance between successive
        leaves is minimal.
    {out}
    inplace
        `inplace=False` is `out=True`.

    Returns
    -------
    Returns a `dict` with dendrogram information if `out=True`, else `None`.
    By default sets the following field (see `out` for others):

    `adata.uns[f'dendrogram_{{groupby}}']` : :class:`dict`
        Dendrogram information.

    Examples
    --------
    Order a dot plot’s groups by the dendrogram:

    ..  holoviews::

        import scanpy as sc

        sc.settings.preset = sc.Preset.ScanpyV2Preview
        A = sc.pl.hv_init(FAKE_BACKEND)

        adata = sc.datasets.pbmc68k_reduced()
        sc.tl.dendrogram(adata, A.obs["bulk_labels"])

        order = adata.uns["dendrogram_bulk_labels"]["categories_ordered"]
        adata.obs["bulk_labels"] = adata.obs["bulk_labels"].cat.reorder_categories(order)
        markers = ["C1QA", "PSAP", "CD79A", "CD79B", "CST3", "LYZ"]
        sc.pl.dotplot(adata[:, markers], A.obs["bulk_labels"])

    """
    out = _legacy_out(out, "inplace", None if inplace else True)
    if isinstance(groupby, str | AdRef):
        groupby = [groupby]
    groupby = [_obs_col(g, param="groupby") for g in groupby]
    default = f"dendrogram_{'_'.join(groupby)}"
    dest = _out_uns(out, key_added, default=default)
    raise_not_implemented_error_if_backed_type(adata.X, "dendrogram")
    if use is not None:
        use = _resolve_obs(use, rep=True)
    for group in groupby:
        if group not in adata.obs:
            msg = (
                "groupby has to be a valid observation. "
                f"Given value: {group}, valid observations: {adata.obs.columns.tolist()}"
            )
            raise ValueError(msg)
        if not isinstance(adata.obs[group].dtype, CategoricalDtype):
            msg = (
                "groupby has to be a categorical observation. "
                f"Given value: {group}, Column type: {adata.obs[group].dtype}"
            )
            raise ValueError(msg)

    if var_names is None:
        rep_df = pd.DataFrame(
            _choose_representation_compat(adata, use=use, use_rep=use_rep, n_pcs=n_pcs)
        )
    else:
        use_raw = check_use_raw(adata, use_raw)
        gene_names = (adata.raw if use_raw else adata).var_names
        # `obs_df` would also accept `.obs` columns
        if missing := [name for name in var_names if name not in gene_names]:
            msg = f"{missing} are not in `adata{'.raw' if use_raw else ''}.var_names`."
            raise KeyError(msg)
        with own_deprecations():
            rep_df = obs_df(adata, keys=list(var_names), use_raw=use_raw)

    categorical = adata.obs[groupby[0]]
    if len(groupby) > 1:
        for group in groupby[1:]:
            # create new category by merging the given groupby categories
            categorical = (
                categorical.astype(str) + "_" + adata.obs[group].astype(str)
            ).astype("category")
    categorical.name = "_".join(groupby)

    rep_df.index = categorical
    categories: pd.Index = rep_df.index.categories

    # aggregate values within categories using 'mean'.
    # Categories without observations get all-NaN rows (and correlations).
    mean_df = rep_df.groupby(level=0, observed=True).mean().reindex(categories)
    observed = categories.isin(rep_df.index.unique())
    if not observed.all():
        logg.warning(
            f"Categories {categories[~observed].tolist()} of {categorical.name!r} "
            "have no observations. They are not clustered and are placed "
            "at the end of the dendrogram."
        )

    import scipy.cluster.hierarchy as sch
    from scipy.spatial import distance

    corr_matrix = mean_df.T.corr(method=cor_method).clip(-1, 1)
    corr_observed = corr_matrix.loc[observed, observed]
    _check_correlations(corr_observed, categorical.name)
    corr_condensed = distance.squareform(1 - corr_observed)
    z_var = sch.linkage(
        corr_condensed, method=linkage_method, optimal_ordering=optimal_ordering
    )
    z_var = _add_unobserved_leaves(z_var, observed)
    dendro_info = sch.dendrogram(z_var, labels=list(categories), no_plot=True)

    dat = dict(
        linkage=z_var,
        groupby=groupby,
        **_use_to_uns(use, use_rep, rep=True),
        cor_method=cor_method,
        linkage_method=linkage_method,
        categories_ordered=dendro_info["ivl"],
        categories_idx_ordered=dendro_info["leaves"],
        dendrogram_info=dendro_info,
        correlation_matrix=corr_matrix.values,
    )

    if dest is True:
        return dat
    logg.info(f"Storing dendrogram info using `{dest!r}`")
    _set_uns(adata, dest, dat)
    return None


def _check_correlations(corr: pd.DataFrame, groupby: str) -> None:
    """Raise if any correlation is undefined (NaN), naming the categories behind it."""
    n_undefined = corr.isna().sum()
    if not n_undefined.any():
        return
    # all other categories only have NaNs in their correlations with these
    affected = n_undefined.index[n_undefined == n_undefined.max()].tolist()
    msg = (
        f"Correlations are undefined for categories {affected} of {groupby!r}: "
        "each needs at least two variables with different means. "
        "Use more variables, e.g. pass more `var_names` to `sc.tl.dendrogram`."
    )
    raise ValueError(msg)


def _add_unobserved_leaves(z_var: np.ndarray, observed: np.ndarray) -> np.ndarray:
    """Extend a linkage over the observed categories to all categories.

    `z_var` is a linkage matrix over the categories where `observed` is `True`.
    Its leaves are renumbered to their position among all categories,
    and each unobserved category is joined to the root at the root’s height,
    so it ends up after the clustered categories in the dendrogram.
    """
    if observed.all():
        return z_var
    n_obs, n_all = int(observed.sum()), len(observed)
    leaf_ids = np.flatnonzero(observed)
    ids = z_var[:, :2].astype(int)
    z_full = z_var.copy()
    z_full[:, :2] = np.where(
        ids < n_obs, leaf_ids[np.minimum(ids, n_obs - 1)], ids - n_obs + n_all
    )
    height = z_var[-1, 2]
    extra = [
        [n_all + n_obs - 2 + i, leaf, height, n_obs + i + 1]
        for i, leaf in enumerate(np.flatnonzero(~observed))
    ]
    return np.vstack([z_full, extra])
