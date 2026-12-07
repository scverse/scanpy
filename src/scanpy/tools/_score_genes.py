"""Calculate scores based on the expression of gene lists."""

from __future__ import annotations

from typing import TYPE_CHECKING, NamedTuple, TypedDict

import numba
import numpy as np
import pandas as pd
from fast_array_utils.numba import njit
from scverse_misc import Deprecation, deprecated_arg

from .. import logging as logg
from .._compat import CSBase
from .._docs import DEPR_RAW, doc_out, doc_out_multi, doc_rng, doc_use
from .._settings import Default, settings
from .._utils import _doc_params, check_use_raw, is_backed_type
from .._utils.random import _accepts_legacy_random_state, _if_legacy_apply_global
from ..get._out import (
    _check_legacy,
    _out_dests,
    _write_dests,
    _write_out,
    deprecated_copy,
)
from ..get._use import _get_arr, _resolve_layer

if TYPE_CHECKING:
    from collections.abc import Callable, Generator, Sequence
    from typing import Literal

    from anndata import AnnData
    from numpy.typing import DTypeLike, NDArray

    from .._utils.random import RNGLike, SeedLike
    from ..get._out import OutKind
    from ..get._types import LayerAcc, VecRef, _SetRep


type _StrIdx = pd.Index[str]
type _GetSubset = Callable[[_StrIdx], np.ndarray | CSBase]


@njit
def _sparse_nanmean_within_slot(
    data: NDArray, indptr: NDArray, n_out: int, divisor: int
) -> NDArray[np.float64]:
    """Reduce within each compressed slot (e.g. per row for CSR), ignoring NaNs."""
    out = np.empty(n_out, dtype=np.float64)
    for i in numba.prange(n_out):
        total = np.float64(0)
        n_nan = 0
        for k in range(indptr[i], indptr[i + 1]):
            v = data[k]
            if np.isnan(v):
                n_nan += 1
            else:
                total += v
        out[i] = total / (divisor - n_nan)
    return out


@njit
def _sparse_nanmean_across_slots(
    data: NDArray, indices: NDArray, n_out: int, divisor: int
) -> NDArray[np.float64]:
    """Reduce across compressed slots (e.g. per column for CSR), ignoring NaNs."""
    total = np.zeros(n_out, dtype=np.float64)
    n_nan = np.zeros(n_out, dtype=np.int64)
    for k in range(data.shape[0]):
        v = data[k]
        j = indices[k]
        if np.isnan(v):
            n_nan[j] += 1
        else:
            total[j] += v
    out = np.empty(n_out, dtype=np.float64)
    for j in numba.prange(n_out):
        out[j] = total[j] / (divisor - n_nan[j])
    return out


def _sparse_nanmean(x: CSBase, /, axis: Literal[0, 1]) -> NDArray[np.float64]:
    """np.nanmean equivalent for sparse matrices.

    Computed in a single pass over the stored values, avoiding the two matrix
    copies and the sparse set-index/``eliminate_zeros`` the previous
    implementation needed. Implicit (structural) zeros count as observed
    values; only stored ``NaN`` entries are excluded, matching ``np.nanmean``
    on the densified array.
    """
    if not isinstance(x, CSBase):
        msg = "X must be a compressed sparse matrix"
        raise TypeError(msg)

    n_out = x.shape[1 - axis]  # one result per row (axis=1) or per column (axis=0)
    divisor = x.shape[axis]  # observable positions along the reduced axis
    # the compressed (major) axis stores rows for CSR and columns for CSC
    reduce_within_slot = (x.format == "csr") == (axis == 1)
    if reduce_within_slot:
        return _sparse_nanmean_within_slot(x.data, x.indptr, n_out, divisor)
    return _sparse_nanmean_across_slots(x.data, x.indices, n_out, divisor)


@_doc_params(
    rng=doc_rng,
    use=doc_use("Which matrix to score on.", legacy=("layer",), layers_only=True),
    out=doc_out(default="`.obs['score']`", example="obs.score"),
)
@_accepts_legacy_random_state(0)
@deprecated_arg("layer", Deprecation("1.13.0", "Use `use` instead."))
@deprecated_arg("score_name", Deprecation("1.13.0", "Use `out` instead."))
@deprecated_copy
@deprecated_arg("use_raw", DEPR_RAW)
def score_genes(  # noqa: PLR0913
    adata: AnnData,
    gene_list: Sequence[str] | pd.Index[str],
    *,
    ctrl_as_ref: bool | Default = Default(preset=("score_genes", "ctrl_as_ref")),
    ctrl_size: int = 50,
    gene_pool: Sequence[str] | pd.Index[str] | None = None,
    n_bins: int = 25,
    use: LayerAcc | str | None = None,
    out: VecRef | str | bool = False,
    rng: SeedLike | RNGLike | None = None,
    # deprecated
    score_name: str | None = None,
    copy: bool = False,
    use_raw: bool | None = None,
    layer: str | None = None,
) -> AnnData | pd.Series | None:
    """Score a set of genes :cite:p:`Tirosh2016`.

    The score is the average expression of a set of genes after subtraction by
    the average expression of a reference set of genes. The reference set is
    randomly sampled from the `gene_pool` for each binned expression value.

    This reproduces the approach in Seurat :cite:p:`Tirosh2016` ("MITF and AXL expression
    programs and cell scores" in materials and methods) and has been implemented
    for Scanpy by Davide Cittaro.

    .. array-support:: tl.score_genes

    Parameters
    ----------
    adata
        The annotated data matrix.
    gene_list
        The list of gene names used for score calculation.
    ctrl_as_ref
        Allow the algorithm to use the control genes as reference.
        Will be changed to `False` in scanpy 2.0.
    ctrl_size
        Number of reference genes to be sampled from each bin. If `len(gene_list)` is not too
        low, you can set `ctrl_size=len(gene_list)`.
    gene_pool
        Genes for sampling the reference set. Default is all genes.
    n_bins
        Number of expression level bins for sampling.
    {use}
    {out}
    {rng}
    score_name
        A column of :attr:`~anndata.AnnData.obs`,
        i.e. `score_name='k'` is `out=A.obs['k']`.
    copy
        Whether to return a modified copy instead of modifying `adata` in place.
    use_raw
        Whether to use `raw` attribute of `adata`. Defaults to `True` if `.raw` is present.

        .. versionchanged:: 1.4.5
           Default value changed from `False` to `None`.

    Returns
    -------
    Returns `None` if the result was written, else the scores as a
    :class:`~pandas.Series`.
    By default sets the following field (see `out` for others):

    `adata.obs['score']` : :class:`numpy.ndarray` (dtype `float`)
        Scores of each cell.

    Examples
    --------
    See this `notebook <https://github.com/scverse/scanpy_usage/tree/master/180209_cell_cycle>`__.

    """
    if score_name is not None:  # deprecated: names an `.obs` column
        _check_legacy(out, "score_name")
        key = score_name
    else:
        key = "score"
    start = logg.info(f"computing score {key if out is False else out!r}")
    rng = np.random.default_rng(rng)
    rng = _if_legacy_apply_global(rng)
    use = _resolve_layer(use)
    if isinstance(ctrl_as_ref, Default):
        ctrl_as_ref = settings.preset.score_genes.ctrl_as_ref
    use_raw = check_use_raw(adata, use_raw, use=use, layer=layer)
    if is_backed_type(adata.X) and not use_raw:
        msg = f"score_genes is not implemented for matrices of type {type(adata.X)}"
        raise NotImplementedError(msg)

    gene_list, gene_pool, get_subset = _check_score_genes_args(
        adata, gene_list, gene_pool, use=use, use_raw=use_raw, layer=layer
    )
    del use_raw, layer

    # Trying here to match the Seurat approach in scoring cells.
    # Basically we need to compare genes against random genes in a matched
    # interval of expression.

    control_genes = pd.Index([], dtype="string")
    for r_genes in _score_genes_bins(
        gene_list,
        gene_pool,
        ctrl_as_ref=ctrl_as_ref,
        ctrl_size=ctrl_size,
        n_bins=n_bins,
        get_subset=get_subset,
        rng=rng,
    ):
        control_genes = control_genes.union(r_genes)

    if len(control_genes) == 0:
        msg = "No control genes found in any cut."
        if ctrl_as_ref:
            msg += " Try setting `ctrl_as_ref=False`."
        raise RuntimeError(msg)

    means_list, means_control = (
        _nan_means(get_subset(genes), axis=1, dtype="float64")
        for genes in (gene_list, control_genes)
    )
    score = means_list - means_control

    scores = pd.Series(np.array(score).ravel(), index=adata.obs_names, dtype="float64")

    logg.info(
        "    finished",
        time=start,
        deep=(
            "added\n"
            f"    {key if out is False else out!r}, score of gene set (adata.obs).\n"
            f"    {len(control_genes)} total control genes are used."
        ),
    )
    if (unwritten := _write_out(adata, scores, out=out, obs=key)) is not None:
        return unwritten
    return None


def _check_score_genes_args(
    adata: AnnData,
    gene_list: pd.Index[str] | Sequence[str],
    gene_pool: pd.Index[str] | Sequence[str] | None,
    *,
    use: LayerAcc | str | None,
    layer: str | None,
    use_raw: bool,
) -> tuple[pd.Index[str], pd.Index[str], _GetSubset]:
    """Restrict `gene_list` and `gene_pool` to present genes in `adata`.

    Also returns a function to get subset of `adata.X` based on a set of genes passed.
    """
    var_names = adata.raw.var_names if use_raw else adata.var_names
    gene_list = pd.Index([gene_list] if isinstance(gene_list, str) else gene_list)
    genes_to_ignore = gene_list.difference(var_names, sort=False)  # first get missing
    gene_list = gene_list.intersection(var_names)  # then restrict to present
    if len(genes_to_ignore) > 0:
        logg.warning(f"genes are not in var_names and ignored: {genes_to_ignore}")
    if len(gene_list) == 0:
        msg = "No valid genes were passed for scoring."
        raise ValueError(msg)

    if gene_pool is None:
        gene_pool = var_names.astype("string")
    else:
        gene_pool = pd.Index(gene_pool, dtype="string").intersection(var_names)
    if len(gene_pool) == 0:
        msg = "No valid genes were passed for reference set."
        raise ValueError(msg)

    def get_subset(genes: pd.Index[str]):
        x = _get_arr(adata, use, use_raw=use_raw, layer=layer)
        if len(genes) == len(var_names):
            return x
        idx = var_names.get_indexer(genes)
        return x[:, idx]

    return gene_list, gene_pool, get_subset


def _score_genes_bins(
    gene_list: pd.Index[str],
    gene_pool: pd.Index[str],
    *,
    ctrl_as_ref: bool,
    ctrl_size: int,
    n_bins: int,
    get_subset: _GetSubset,
    rng: np.random.Generator,
) -> Generator[pd.Index[str]]:
    # average expression of genes
    obs_avg = pd.Series(_nan_means(get_subset(gene_pool), axis=0), index=gene_pool)
    # Sometimes (and I don’t know how) missing data may be there, with NaNs for missing entries
    obs_avg = obs_avg[np.isfinite(obs_avg)]

    n_items = int(np.round(len(obs_avg) / (n_bins - 1)))
    obs_cut = obs_avg.rank(method="min") // n_items
    keep_ctrl_in_obs_cut = np.False_ if ctrl_as_ref else obs_cut.index.isin(gene_list)

    # now pick `ctrl_size` genes from every cut
    cuts = np.unique(obs_cut.loc[gene_list])
    # spawn sub-rngs so this can maybe be parallelized without changing random number generation
    for cut, sub_rng in zip(cuts, rng.spawn(len(cuts)), strict=True):
        r_genes: pd.Index[str] = obs_cut[(obs_cut == cut) & ~keep_ctrl_in_obs_cut].index
        if len(r_genes) == 0:
            msg = (
                f"No control genes for {cut=}. You might want to increase "
                f"gene_pool size (current size: {len(gene_pool)})"
            )
            logg.warning(msg)
        if ctrl_size < len(r_genes):
            r_genes = r_genes.to_series().sample(ctrl_size, random_state=sub_rng).index
        if ctrl_as_ref:  # otherwise `r_genes` is already filtered
            r_genes = r_genes.difference(gene_list)
        yield r_genes


def _nan_means(
    x: np.ndarray | CSBase, *, axis: Literal[0, 1], dtype: DTypeLike | None = None
) -> NDArray[np.float64]:
    if isinstance(x, CSBase):
        return np.array(_sparse_nanmean(x, axis=axis)).flatten()
    return np.nanmean(x, axis=axis, dtype=dtype)


class CellCycleResult[V = pd.Series](NamedTuple):
    """Outputs of :func:`~scanpy.tl.score_genes_cell_cycle`."""

    s_score: V
    """The score for S phase for each cell."""
    g2m_score: V
    """The score for G2M phase for each cell."""
    phase: V
    """The cell cycle phase (`S`, `G2M` or `G1`) for each cell."""


class CellCycleOut(TypedDict, total=False):
    """Where a mapping `out` of :func:`~scanpy.tl.score_genes_cell_cycle` writes each output, see :class:`~scanpy.tl.CellCycleResult`."""

    s_score: VecRef
    g2m_score: VecRef
    phase: VecRef


CELL_CYCLE_KINDS: CellCycleResult[set[OutKind]] = CellCycleResult(
    {"obs"}, {"obs"}, {"obs"}
)
"""Where `out` can write the outputs of `tl.score_genes_cell_cycle`."""

CELL_CYCLE_BASES: CellCycleResult[_SetRep] = CellCycleResult(
    dict(obs="S_score"), dict(obs="G2M_score"), dict(obs="phase")
)


@_doc_params(
    use=doc_use("Which matrix to score on.", legacy=(), layers_only=True),
    out=doc_out_multi(
        dict(
            s_score="By default written to `A.obs['S_score']`.",
            g2m_score="By default written to `A.obs['G2M_score']`.",
            phase="By default written to `A.obs['phase']`.",
        ),
        example="{'phase': A.obs['cc_phase']}",
        returns=":class:`~scanpy.tl.CellCycleResult`",
        primary=False,
    ),
)
@deprecated_copy
def score_genes_cell_cycle(
    adata: AnnData,
    *,
    s_genes: Sequence[str],
    g2m_genes: Sequence[str],
    use: LayerAcc | str | None = None,
    out: CellCycleOut | bool = False,
    # deprecated
    copy: bool = False,
    **kwargs,
) -> AnnData | CellCycleResult | None:
    """Score cell cycle genes :cite:p:`Satija2015`.

    Given two lists of genes associated to S phase and G2M phase, calculates
    scores and assigns a cell cycle phase (G1, S or G2M). See
    :func:`~scanpy.tl.score_genes` for more explanation.

    .. array-support:: tl.score_genes

    Parameters
    ----------
    adata
        The annotated data matrix.
    s_genes
        List of genes associated with S phase.
    g2m_genes
        List of genes associated with G2M phase.
    {use}
    {out}
    copy
        Copy `adata` or modify it inplace.
    **kwargs
        Are passed to :func:`~scanpy.tl.score_genes`. `ctrl_size` is not
        possible, as it's set as `min(len(s_genes), len(g2m_genes))`.

    Returns
    -------
    Returns the outputs as a :class:`~scanpy.tl.CellCycleResult` if `out=True`, else `None`.
    By default sets the following fields (see `out` for others):

    `adata.obs['S_score']` : :class:`pandas.Series` (dtype `object`)
        The score for S phase for each cell.
    `adata.obs['G2M_score']` : :class:`pandas.Series` (dtype `object`)
        The score for G2M phase for each cell.
    `adata.obs['phase']` : :class:`pandas.Series` (dtype `object`)
        The cell cycle phase (`S`, `G2M` or `G1`) for each cell.

    See Also
    --------
    score_genes

    Examples
    --------
    See this `notebook <https://github.com/scverse/scanpy_usage/tree/master/180209_cell_cycle>`__.

    """
    dests = _out_dests(
        out,
        None,
        dests=lambda _: CELL_CYCLE_BASES,
        kinds=CELL_CYCLE_KINDS,
        primary=False,
    )
    logg.info("calculating cell cycle phase")

    ctrl_size = min(len(s_genes), len(g2m_genes))
    s_score, g2m_score = (
        score_genes(adata, genes, use=use, out=True, ctrl_size=ctrl_size, **kwargs)
        for genes in (s_genes, g2m_genes)
    )

    # default phase is S
    phase = pd.Series("S", index=adata.obs_names)

    # if G2M is higher than S, it's G2M
    phase[g2m_score > s_score] = "G2M"

    # if all scores are negative, it's G1...
    phase[(s_score < 0) & (g2m_score < 0)] = "G1"

    vals = CellCycleResult(s_score, g2m_score, phase)
    if dests is True:
        return vals
    _write_dests(adata, vals, dests[1])
    logg.hint("    'phase', cell cycle phase (adata.obs)")
    return None
