from __future__ import annotations

from functools import partial
from math import sqrt
from typing import TYPE_CHECKING

import numba
import numpy as np
import pandas as pd
from anndata import AnnData
from fast_array_utils.numba import njit
from fast_array_utils.stats import mean_var
from scverse_misc import Deprecation, deprecated_arg

from ... import logging as logg
from ..._compat import CSBase, warn
from ..._docs import DEPR_BATCH_KEY, doc_out_key
from ..._settings import Verbosity, settings
from ..._utils import _doc_params, check_nonnegative_integers, view_to_actual
from ...experimental._docs import (
    doc_adata,
    doc_batch_key,
    doc_check_values,
    doc_dist_params,
    doc_genes_batch_chunk,
    doc_inplace,
    doc_layer,
)
from ...get._out import _legacy_out
from ...get._use import _get_arr, _get_vec, _ref_arg, _resolve_layer
from ...preprocessing._distributed import materialize_as_ndarray
from ...preprocessing._highly_variable_genes import _write_hvg

if TYPE_CHECKING:
    from typing import Literal

    from numpy.typing import NDArray

    from ...get._types import AdRef, LayerAcc


@njit
def _calculate_res_sparse(
    mat: CSBase,
    *,
    sums_genes: NDArray[np.float64],
    sums_cells: NDArray[np.float64],
    sum_total: np.float64,
    clip: np.float64,
    theta: np.float64,
    n_genes: int,
    n_cells: int,
) -> NDArray[np.float64]:
    def get_value(cell: int, sparse_idx: int, stop_idx: int) -> np.float64:
        """Return the value at the specified cell location if it exists, or zero otherwise."""
        if sparse_idx < stop_idx and mat.indices[sparse_idx] == cell:
            return mat.data[sparse_idx]
        else:
            return np.float64(0.0)

    def clac_clipped_res_sparse(gene: int, cell: int, value: np.float64) -> np.float64:
        mu = sums_genes[gene] * sums_cells[cell] / sum_total
        mu_sum = value - mu
        pre_res = mu_sum / sqrt(mu + mu * mu / theta)
        res = np.float64(min(max(pre_res, -clip), clip))
        return res

    residuals = np.zeros(n_genes, dtype=np.float64)
    for gene in numba.prange(n_genes):
        start_idx = mat.indptr[gene]
        stop_idx = mat.indptr[gene + 1]

        sparse_idx = start_idx
        var_sum = np.float64(0.0)
        sum_clipped_res = np.float64(0.0)
        for cell in range(n_cells):
            value = get_value(cell, sparse_idx, stop_idx)
            clipped_res = clac_clipped_res_sparse(gene, cell, value)
            if value > 0:
                sparse_idx += 1
            sum_clipped_res += clipped_res

        mean_clipped_res = sum_clipped_res / n_cells
        sparse_idx = start_idx
        for cell in range(n_cells):
            value = get_value(cell, sparse_idx, stop_idx)
            clipped_res = clac_clipped_res_sparse(gene, cell, value)
            if value > 0:
                sparse_idx += 1
            diff = clipped_res - mean_clipped_res
            var_sum += diff * diff

        residuals[gene] = var_sum / n_cells
    return residuals


@njit
def _calculate_res_dense(
    matrix,
    *,
    sums_genes: NDArray[np.float64],
    sums_cells: NDArray[np.float64],
    sum_total: np.float64,
    clip: np.float64,
    theta: np.float64,
    n_genes: int,
    n_cells: int,
) -> NDArray[np.float64]:
    def clac_clipped_res_dense(gene: int, cell: int) -> np.float64:
        mu = sums_genes[gene] * sums_cells[cell] / sum_total
        value = matrix[cell, gene]

        mu_sum = value - mu
        pre_res = mu_sum / sqrt(mu + mu * mu / theta)
        res = np.float64(min(max(pre_res, -clip), clip))
        return res

    residuals = np.zeros(n_genes, dtype=np.float64)

    for gene in numba.prange(n_genes):
        sum_clipped_res = np.float64(0.0)
        for cell in range(n_cells):
            sum_clipped_res += clac_clipped_res_dense(gene, cell)
        mean_clipped_res = sum_clipped_res / n_cells

        var_sum = np.float64(0.0)
        for cell in range(n_cells):
            clipped_res = clac_clipped_res_dense(gene, cell)
            diff = clipped_res - mean_clipped_res
            var_sum += diff * diff

        residuals[gene] = var_sum / n_cells
    return residuals


def _check_clip(clip: float | None, *, n_cells: int) -> float:
    """Validate `clip` or derive its default from the number of cells."""
    if clip is None:
        return np.sqrt(n_cells)
    if clip < 0:
        msg = "Pearson residuals require `clip>=0` or `clip=None`."
        raise ValueError(msg)
    return clip


def _batch_residual_gene_var(
    adata_batch: AnnData,
    use: LayerAcc | str | None,
    *,
    layer: str | None,
    clip: float,
    theta: float,
) -> NDArray[np.float64]:
    """Residual variance per gene of one batch (0 for genes without counts)."""
    x_batch_prefilter = _get_arr(adata_batch, use, layer=layer)

    # Filter out zero genes
    with settings.override(verbosity=Verbosity.error):
        nonzero_genes = np.ravel(x_batch_prefilter.sum(axis=0)) != 0
    adata_subset = adata_batch[:, nonzero_genes]
    x_batch = _get_arr(adata_subset, use, layer=layer)

    if isinstance(x_batch, CSBase):
        x_batch = x_batch.tocsc()
        x_batch.eliminate_zeros()
        x_batch.sort_indices()  # The sparse kernel visits cells in increasing order.
        calculate_res = partial(_calculate_res_sparse, x_batch.astype(np.float64))
    else:
        x_batch = np.array(x_batch, dtype=np.float64, order="F")
        calculate_res = partial(_calculate_res_dense, x_batch)

    sums_genes = np.array(x_batch.sum(axis=0)).ravel()
    sums_cells = np.array(x_batch.sum(axis=1)).ravel()
    sum_total = np.sum(sums_genes)

    residual_gene_var = calculate_res(
        sums_genes=sums_genes,
        sums_cells=sums_cells,
        sum_total=np.float64(sum_total),
        clip=np.float64(clip),
        theta=np.float64(theta),
        n_genes=x_batch.shape[1],
        n_cells=x_batch.shape[0],
    )

    # Add 0 values for genes that were filtered out
    unmasked_residual_gene_var = np.zeros(len(nonzero_genes))
    unmasked_residual_gene_var[nonzero_genes] = residual_gene_var
    return unmasked_residual_gene_var


def _rank_residual_vars(
    residual_gene_vars: NDArray[np.float64], n_top_genes: int
) -> tuple[NDArray[np.int_], NDArray[np.float32]]:
    """Per gene, the number of batches it is among the top genes in, and its median rank over those."""
    # Get rank per gene within each batch
    # argsort twice gives ranks, small rank means most variable
    ranks_residual_var = np.argsort(np.argsort(-residual_gene_vars, axis=1), axis=1)
    ranks_residual_var = ranks_residual_var.astype(np.float32)
    # count in how many batches a genes was among the n_top_genes
    highly_variable_nbatches = np.sum(
        (ranks_residual_var < n_top_genes).astype(int), axis=0
    )
    # set non-top genes within each batch to nan
    ranks_residual_var[ranks_residual_var >= n_top_genes] = np.nan
    ranks_masked_array = np.ma.masked_invalid(ranks_residual_var)
    # Median rank across batches, ignoring batches in which gene was not selected
    medianrank_residual_var = np.ma.median(ranks_masked_array, axis=0).filled(np.nan)
    return highly_variable_nbatches, medianrank_residual_var


def _highly_variable_pearson_residuals(
    adata: AnnData,
    *,
    theta: float,
    clip: float | None,
    n_top_genes: int,
    batch_key: AdRef | str | None,
    check_values: bool,
    use: LayerAcc | str | None,
    layer: str | None,
    subset: bool,
    out: bool,
) -> pd.DataFrame | None:
    view_to_actual(adata)
    use = _resolve_layer(use)
    x = _get_arr(adata, use, layer=layer)
    computed_on = layer or (repr(use) if use is not None else "adata.X")

    # Check for raw counts
    if check_values and not check_nonnegative_integers(x):
        msg = "`flavor='pearson_residuals'` expects raw count data, but non-integers were found."
        warn(msg, UserWarning)
    # check theta
    if theta <= 0:
        # TODO: would "underdispersion" with negative theta make sense?
        # then only theta=0 were undefined..
        msg = "Pearson residuals require theta > 0"
        raise ValueError(msg)

    if batch_key is None:
        batch_info = np.zeros(adata.shape[0], dtype=int)
    else:
        batch_info = np.asarray(_get_vec(adata, batch_key, dim="obs", compat=True))
    batches = np.unique(batch_info)
    n_batches = len(batches)

    # the default clip is derived from the first batch’s size and used for all batches
    clip = _check_clip(clip, n_cells=np.sum(batch_info == batches[0]))

    # Get pearson residuals for each batch separately
    residual_gene_vars = []
    for batch in batches:
        residual_gene_var = _batch_residual_gene_var(
            adata[batch_info == batch], use, layer=layer, clip=clip, theta=theta
        )
        residual_gene_vars.append(residual_gene_var.reshape(1, -1))

    residual_gene_vars = np.concatenate(residual_gene_vars, axis=0)
    highly_variable_nbatches, medianrank_residual_var = _rank_residual_vars(
        residual_gene_vars, n_top_genes
    )

    means, variances = materialize_as_ndarray(mean_var(x, axis=0, correction=1))
    df = pd.DataFrame.from_dict(
        dict(
            means=means,
            variances=variances,
            residual_variances=np.mean(residual_gene_vars, axis=0),
            highly_variable_rank=medianrank_residual_var,
            highly_variable_nbatches=highly_variable_nbatches.astype(np.int64),
            highly_variable_intersection=highly_variable_nbatches == n_batches,
        )
    )
    df = df.set_index(adata.var_names)

    # Sort genes by how often they selected as hvg within each batch and
    # break ties with median rank of residual variance across batches
    df = df.sort_values(
        ["highly_variable_nbatches", "highly_variable_rank"],
        ascending=[False, True],
        na_position="last",
    )

    high_var = np.zeros(df.shape[0], dtype=bool)
    high_var[:n_top_genes] = True
    df["highly_variable"] = high_var
    df = df.loc[adata.var_names, :]

    if out is not True:
        cols = ["means", "variances", "residual_variances", "highly_variable_rank"]
        if batch_key is not None:
            cols += ["highly_variable_nbatches", "highly_variable_intersection"]
        _write_hvg(
            adata,
            df[[*cols, "highly_variable"]],
            uns={"flavor": "pearson_residuals", "computed_on": computed_on},
        )
        logg.hint(
            "added\n"
            "    'highly_variable', boolean vector (adata.var)\n"
            "    'highly_variable_rank', float vector (adata.var)\n"
            "    'highly_variable_nbatches', int vector (adata.var)\n"
            "    'highly_variable_intersection', boolean vector (adata.var)\n"
            "    'means', float vector (adata.var)\n"
            "    'variances', float vector (adata.var)\n"
            "    'residual_variances', float vector (adata.var)"
        )

        if subset:
            adata._inplace_subset_var(df["highly_variable"].to_numpy())

    else:
        if batch_key is None:
            df = df.drop(
                ["highly_variable_nbatches", "highly_variable_intersection"], axis=1
            )
        if subset:
            df = df.iloc[df["highly_variable"].to_numpy(), :]

        return df


@_doc_params(
    adata=doc_adata,
    dist_params=doc_dist_params,
    genes_batch_chunk=doc_genes_batch_chunk,
    check_values=doc_check_values,
    use=doc_layer,
    out=doc_out_key(
        "the metrics",
        default="the `.var` columns and `.uns['hvg']` listed below",
    ),
    inplace=doc_inplace,
    batch_key=doc_batch_key,
)
@deprecated_arg("layer", Deprecation("1.13.0", "Use `use` instead."))
@deprecated_arg(
    "inplace", Deprecation("1.13.0", "Use `out=True` instead of `inplace=False`.")
)
@deprecated_arg("batch_key", DEPR_BATCH_KEY)
def highly_variable_genes(  # noqa: PLR0913
    adata: AnnData,
    *,
    theta: float = 100,
    clip: float | None = None,
    n_top_genes: int | None = None,
    batch: AdRef | str | None = None,
    chunksize: int = 1000,
    flavor: Literal["pearson_residuals"] = "pearson_residuals",
    check_values: bool = True,
    use: LayerAcc | str | None = None,
    subset: bool = False,
    out: bool = False,
    # deprecated
    inplace: bool = True,
    batch_key: str | None = None,
    layer: str | None = None,
) -> pd.DataFrame | None:
    """Select highly variable genes using analytic Pearson residuals :cite:p:`Lause2021`.

    In :cite:t:`Lause2021`, Pearson residuals of a negative binomial offset model are computed
    (with overdispersion `theta` shared across genes). By default, overdispersion
    `theta=100` is used and residuals are clipped to `sqrt(n_obs)`. Finally, genes
    are ranked by residual variance.

    Expects raw count input.

    .. array-support:: experimental.pp.highly_variable_genes

    Parameters
    ----------
    {adata}
    {dist_params}
    {genes_batch_chunk}
    flavor
        Choose the flavor for identifying highly variable genes. In this experimental
        version, only 'pearson_residuals' is functional.
    {check_values}
    {use}
    subset
        If `True`, subset the data to highly-variable genes after finding them.
        Otherwise merely indicate highly variable genes in `adata.var` (see below).
    {out}
    {inplace}
    {batch_key}

    Returns
    -------
    If `out=True`, returns the following fields as :class:`~pandas.DataFrame`.
    Otherwise, `adata.var` is updated with them,
    and `adata.uns['hvg']` is set to `{{'flavor': 'pearson_residuals', 'computed_on': …}}`.

    highly_variable : :class:`bool`
        boolean indicator of highly-variable genes.
    means : :class:`float`
        means per gene.
    variances : :class:`float`
        variance per gene.
    residual_variances : :class:`float`
        For `flavor='pearson_residuals'`, residual variance per gene. Averaged in the
        case of multiple batches.
    highly_variable_rank : :class:`float`
        For `flavor='pearson_residuals'`, rank of the gene according to residual.
        variance, median rank in the case of multiple batches.
    highly_variable_nbatches : :class:`int`
        If `batch` given, denotes in how many batches genes are detected as HVG.
    highly_variable_intersection : :class:`bool`
        If `batch` given, denotes the genes that are highly variable in all batches.

    Notes
    -----
    Experimental version of `sc.pp.highly_variable_genes()`

    """
    out = _legacy_out(out, "inplace", None if inplace else True)
    batch = _ref_arg(batch, batch_key, name="batch", legacy_name="batch_key")
    logg.info("extracting highly variable genes")

    if not isinstance(adata, AnnData):
        msg = (
            "`pp.highly_variable_genes` expects an `AnnData` argument, "
            "pass `out=True` if you want to return a `pd.DataFrame`."
        )
        raise ValueError(msg)

    if flavor == "pearson_residuals":
        if n_top_genes is None:
            msg = (
                "`pp.highly_variable_genes` requires the argument `n_top_genes`"
                " for `flavor='pearson_residuals'`"
            )
            raise ValueError(msg)
        return _highly_variable_pearson_residuals(
            adata,
            use=use,
            layer=layer,
            n_top_genes=n_top_genes,
            batch_key=batch,
            theta=theta,
            clip=clip,
            subset=subset,
            check_values=check_values,
            out=out,
        )
    else:
        msg = "This is an experimental API and only `flavor=pearson_residuals` is available."
        raise ValueError(msg)
