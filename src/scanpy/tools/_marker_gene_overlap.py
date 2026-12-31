"""Calculate overlaps of rank_genes_groups marker genes with marker gene dictionaries."""

from __future__ import annotations

from collections.abc import Set as AbstractSet
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from scverse_misc import Deprecation, deprecated_arg

from .. import logging as logg
from .._utils._doctests import doctest_needs
from ..get._out import _legacy_out

if TYPE_CHECKING:
    from collections.abc import Iterable, Mapping
    from typing import Any, Literal

    from anndata import AnnData

type _Method = Literal["overlap_count", "overlap_coef", "jaccard"]


def _calc_overlap_count(markers1: dict, markers2: dict):
    """Calculate overlap count between the values of two dictionaries.

    Note: dict values must be sets
    """
    overlaps = np.zeros((len(markers1), len(markers2)))

    for j, marker_group in enumerate(markers1):
        tmp = [len(markers2[i].intersection(markers1[marker_group])) for i in markers2]
        overlaps[j, :] = tmp

    return overlaps


def _calc_overlap_coef(markers1: dict, markers2: dict):
    """Calculate overlap coefficient between the values of two dictionaries.

    Note: dict values must be sets
    """
    overlap_coef = np.zeros((len(markers1), len(markers2)))

    for j, marker_group in enumerate(markers1):
        tmp = [
            len(markers2[i].intersection(markers1[marker_group]))
            / max(min(len(markers2[i]), len(markers1[marker_group])), 1)
            for i in markers2
        ]
        overlap_coef[j, :] = tmp

    return overlap_coef


def _calc_jaccard(markers1: dict, markers2: dict):
    """Calculate jaccard index between the values of two dictionaries.

    Note: dict values must be sets
    """
    jacc_results = np.zeros((len(markers1), len(markers2)))

    for j, marker_group in enumerate(markers1):
        tmp = [
            len(markers2[i].intersection(markers1[marker_group]))
            / len(markers2[i].union(markers1[marker_group]))
            for i in markers2
        ]
        jacc_results[j, :] = tmp

    return jacc_results


def _check_adj_pval_threshold(
    rgg: Mapping[str, Any], adj_pval_threshold: float, *, top_n_markers: int | None
) -> float:
    if "pvals_adj" not in rgg:
        msg = (
            "Could not find adjusted p-value data. "
            "Please run `sc.tl.rank_genes_groups()` with a "
            "method that outputs adjusted p-values."
        )
        raise ValueError(msg)

    if adj_pval_threshold < 0:
        logg.warning(
            "`adj_pval_threshold` was set below 0. Threshold will be set to 0."
        )
        adj_pval_threshold = 0
    elif adj_pval_threshold > 1:
        logg.warning(
            "`adj_pval_threshold` was set above 1. Threshold will be set to 1."
        )
        adj_pval_threshold = 1

    if top_n_markers is not None:
        logg.warning(
            "Both `adj_pval_threshold` and `top_n_markers` is set. "
            "`adj_pval_threshold` will be ignored."
        )
    return adj_pval_threshold


def _data_markers(
    rgg: Mapping[str, Any],
    cluster_ids: Iterable[str],
    *,
    top_n_markers: int | None,
    adj_pval_threshold: float | None,
) -> dict[str, set]:
    data_markers = dict()
    for group in cluster_ids:
        if top_n_markers is not None:
            n_genes = min(top_n_markers, rgg["names"].shape[0])
            data_markers[group] = set(rgg["names"][group][:n_genes])
        elif adj_pval_threshold is not None:
            # genes are sorted by score, so significant ones can be anywhere
            significant = rgg["pvals_adj"][group] < adj_pval_threshold
            data_markers[group] = set(rgg["names"][group][significant])
            if not significant.any():
                logg.warning(
                    "No marker genes passed the significance threshold of "
                    f"{adj_pval_threshold} for cluster {group!r}."
                )
        # Use top 100 markers as default if top_n_markers = None
        else:
            data_markers[group] = set(rgg["names"][group][:100])
    return data_markers


def _calc_overlap(
    reference_markers: dict[str, set],
    data_markers: dict[str, set],
    *,
    method: _Method,
    normalize: Literal["reference", "data"] | None,
) -> np.ndarray:
    if method == "overlap_coef":
        return _calc_overlap_coef(reference_markers, data_markers)
    if method == "jaccard":
        return _calc_jaccard(reference_markers, data_markers)
    marker_match = _calc_overlap_count(reference_markers, data_markers)
    if normalize == "reference":
        # Ensure rows sum to 1
        ref_lengths = np.array([
            len(reference_markers[m_group]) for m_group in reference_markers
        ])
        return np.nan_to_num(marker_match / ref_lengths[:, np.newaxis])
    if normalize == "data":
        # Ensure columns sum to 1
        data_lengths = np.array([
            len(data_markers[dat_group]) for dat_group in data_markers
        ])
        return np.nan_to_num(marker_match / data_lengths)
    return marker_match


# writing the result was never implemented, so there’s nothing to replace these with
_DEPR_NO_WRITE = Deprecation("1.13.0", "Omit it, the result can only be returned.")


@doctest_needs("leidenalg")
@deprecated_arg("key_added", _DEPR_NO_WRITE)
@deprecated_arg("inplace", _DEPR_NO_WRITE)
def marker_gene_overlap(
    adata: AnnData,
    reference_markers: dict[str, set] | dict[str, list],
    *,
    key: str = "rank_genes_groups",
    method: _Method = "overlap_count",
    normalize: Literal["reference", "data"] | None = None,
    top_n_markers: int | None = None,
    adj_pval_threshold: float | None = None,
    out: bool = True,
    # deprecated
    key_added: str | None = None,
    inplace: bool | None = None,
) -> pd.DataFrame:
    """Calculate an overlap score between data-derived marker genes and provided markers.

    Marker gene overlap scores can be quoted as overlap counts, overlap
    coefficients, or jaccard indices. The method returns a pandas dataframe
    which can be used to annotate clusters based on marker gene overlaps.

    This function was written by Malte Luecken.

    Parameters
    ----------
    adata
        The annotated data matrix.
    reference_markers
        A marker gene dictionary object. Keys should be strings with the
        cell identity name and values are sets or lists of strings which match
        format of `adata.var_name`.
    key
        The key in `adata.uns` where the rank_genes_groups output is stored.
        By default this is `'rank_genes_groups'`.
    method
        (default: `overlap_count`)
        Method to calculate marker gene overlap. `'overlap_count'` uses the
        intersection of the gene set, `'overlap_coef'` uses the overlap
        coefficient, and `'jaccard'` uses the Jaccard index.
    normalize
        Normalization option for the marker gene overlap output. This parameter
        can only be set when `method` is set to `'overlap_count'`. `'reference'`
        normalizes the data by the total number of marker genes given in the
        reference annotation per group. `'data'` normalizes the data by the
        total number of marker genes used for each cluster.
    top_n_markers
        The number of top data-derived marker genes to use. By default the top
        100 marker genes are used. If `adj_pval_threshold` is set along with
        `top_n_markers`, then `adj_pval_threshold` is ignored.
    adj_pval_threshold
        A significance threshold on the adjusted p-values to select marker
        genes. This can only be used when adjusted p-values are calculated by
        `sc.tl.rank_genes_groups()`. If `adj_pval_threshold` is set along with
        `top_n_markers`, then `adj_pval_threshold` is ignored.
    out
        Must be :data:`True` (the default): the marker gene overlap scores are returned.
        Writing them to :attr:`~anndata.AnnData.uns` is not implemented.
    key_added
        Unused, since writing to :attr:`~anndata.AnnData.uns` is not implemented.
    inplace
        `inplace=False` is `out=True`.

    Returns
    -------
    The marker gene overlap scores as a :class:`pandas.DataFrame` (dtype `float`).

    Examples
    --------
    >>> import scanpy as sc
    >>> adata = sc.datasets.pbmc68k_reduced()
    >>> sc.pp.pca(adata, svd_solver="arpack")
    >>> sc.pp.neighbors(adata)
    >>> sc.tl.leiden(adata, flavor="igraph")
    >>> sc.tl.rank_genes_groups(adata, groupby="leiden")
    >>> marker_genes = {
    ...     "CD4 T cells": {"IL7R"},
    ...     "CD14+ Monocytes": {"CD14", "LYZ"},
    ...     "B cells": {"MS4A1"},
    ...     "CD8 T cells": {"CD8A"},
    ...     "NK cells": {"GNLY", "NKG7"},
    ...     "FCGR3A+ Monocytes": {"FCGR3A", "MS4A7"},
    ...     "Dendritic Cells": {"FCER1A", "CST3"},
    ...     "Megakaryocytes": {"PPBP"},
    ... }
    >>> marker_matches = sc.tl.marker_gene_overlap(adata, marker_genes)

    """
    # Test user inputs
    out = _legacy_out(
        out, "inplace", None if inplace is None else not inplace, default=True
    )
    if out is not True:
        msg = (
            "Writing Pandas dataframes to h5ad is currently under development."
            "\nPlease use `out=True`."
        )
        raise NotImplementedError(msg)

    if key not in adata.uns:
        msg = (
            "Could not find marker gene data. "
            "Please run `sc.tl.rank_genes_groups()` first."
        )
        raise ValueError(msg)

    if method == "enrich":
        # This would need a fisher's exact test or hypergeometric test,
        # which requires knowledge of the size of the space from which
        # the reference marker gene set was taken.
        # This is at best approximately known.
        msg = (
            "`method='enrich'` is not implemented, "
            "use one of 'overlap_count', 'overlap_coef', or 'jaccard'."
        )
        raise NotImplementedError(msg)
    avail_methods = {"overlap_count", "overlap_coef", "jaccard"}
    if method not in avail_methods:
        msg = f"Method must be one of {avail_methods}."
        raise ValueError(msg)

    if normalize == "None":
        normalize = None

    avail_norm = {"reference", "data", None}
    if normalize not in avail_norm:
        msg = f"Normalize must be one of {avail_norm}."
        raise ValueError(msg)

    if normalize is not None and method != "overlap_count":
        msg = "Can only normalize with method=`overlap_count`."
        raise ValueError(msg)

    if not all(isinstance(val, AbstractSet) for val in reference_markers.values()):
        try:
            reference_markers = {
                key: set(val) for key, val in reference_markers.items()
            }
        except Exception as e:
            msg = (
                "Please ensure that `reference_markers` contains "
                "sets or lists of markers as values."
            )
            raise ValueError(msg) from e

    if adj_pval_threshold is not None:
        adj_pval_threshold = _check_adj_pval_threshold(
            adata.uns[key], adj_pval_threshold, top_n_markers=top_n_markers
        )

    if top_n_markers is not None and top_n_markers < 1:
        logg.warning(
            "`top_n_markers` was set below 1. `top_n_markers` will be set to 1."
        )
        top_n_markers = 1

    # Get data-derived marker genes in a dictionary of sets
    cluster_ids = adata.uns[key]["names"].dtype.names
    data_markers = _data_markers(
        adata.uns[key],
        cluster_ids,
        top_n_markers=top_n_markers,
        adj_pval_threshold=adj_pval_threshold,
    )

    # Find overlaps
    marker_match = _calc_overlap(
        reference_markers, data_markers, method=method, normalize=normalize
    )

    # Create a pandas dataframe with the results
    marker_groups = list(reference_markers.keys())
    clusters = list(cluster_ids)
    marker_matching_df = pd.DataFrame(
        marker_match, index=marker_groups, columns=clusters
    )
    return marker_matching_df
