"""BasePlot for dotplot, matrixplot and stacked_violin."""

from __future__ import annotations

from collections.abc import Mapping
from itertools import product
from typing import TYPE_CHECKING, NamedTuple

import numpy as np
import pandas as pd
from matplotlib import colormaps, gridspec
from matplotlib import pyplot as plt
from pandas.api.types import is_numeric_dtype
from scipy import sparse

from ... import logging as logg
from ..._compat import CSBase, DaskArray, set_module, warn
from ..._settings import Default
from ..._utils import check_use_raw, sanitize_anndata
from ...get._aggregated import _aggregate, _group_counts
from ._anndata import (
    VarGroups,
    _plot_dendrogram,
    _plot_var_groups_brackets,
    _reorder_categories_after_dendrogram,
)
from ._utils import check_colornorm, make_grid_spec

if TYPE_CHECKING:
    from collections.abc import Sequence
    from typing import Literal, Self

    from anndata import AnnData
    from matplotlib.axes import Axes
    from matplotlib.colors import Colormap, Normalize

    from ...get._aggregated import AggType
    from ._utils import ColorLike, _AxesSubplot

    type _VarNames = str | Sequence[str]


class VBoundNorm(NamedTuple):
    vmin: float | None
    vmax: float | None
    vcenter: float | None
    norm: Normalize | None


doc_common_groupby_plot_args = """\
title
    Title for the figure
colorbar_title
    Title for the color bar. New line character (\\n) can be used.
cmap
    String denoting matplotlib color map.
standard_scale
    Whether or not to standardize the given dimension between 0 and 1, meaning for
    each variable or group, subtract the minimum and divide each by its maximum.
swap_axes
     By default, the x axis contains `var_names` (e.g. genes) and the y axis
     the `groupby` categories. By setting `swap_axes` then x are the
     `groupby` categories and y the `var_names`.
return_fig
    Returns :class:`DotPlot` object. Useful for fine-tuning
    the plot. Takes precedence over `show=False`.
"""


def _contains_nan(data) -> bool:
    if not np.issubdtype(data.dtype, np.floating):
        return False
    if isinstance(data, DaskArray):
        import dask.array as da

        return bool(da.isnan(data).any().compute())
    return bool(np.isnan(data.data if isinstance(data, CSBase) else data).any())


def _zero_nan(data):
    """Replace NaN by 0 (sparse data stays sparse, dask data lazy)."""
    if not _contains_nan(data):
        return data
    if isinstance(data, DaskArray):
        import dask.array as da

        return da.where(da.isnan(data), 0, data)
    if isinstance(data, CSBase):
        filled = data.copy()
        filled.data = np.where(np.isnan(data.data), 0, data.data)
        return filled
    return np.where(np.isnan(data), 0, data)


def _nan_skipping_mean(data, by: pd.Categorical):
    """Mean per group over the non-NaN values, like ``groupby(...).mean()`` in pandas.

    Groups without any non-NaN value for a feature give NaN.
    Sparse data stays sparse and dask data lazy.
    """
    if isinstance(data, DaskArray):
        import dask.array as da

        xp, missing = da, da.isnan(data).astype(data.dtype)
    elif isinstance(data, CSBase):
        xp, missing = np, data.copy()
        missing.data = np.isnan(data.data).astype(data.dtype)
    else:
        xp, missing = np, np.isnan(data).astype(data.dtype)
    total = _aggregate(_zero_nan(data), by=by, func="sum")["sum"]
    n_missing = _aggregate(missing, by=by, func="sum")["sum"]
    n_observed = _group_counts(by, None)[:, None] - n_missing
    # a NaN denominator gives NaN without the warning that dividing 0 by 0 would
    return total / xp.where(n_observed > 0, n_observed, np.nan)


def _add_obs_columns(matrix, obs_values: np.ndarray, is_obs: Sequence[bool]):
    """Merge the selected `obs` columns into the selected feature columns.

    Keeps sparse data sparse and dask data lazy; `is_obs` gives, for each
    requested name in order, whether it comes from `obs_values` or `matrix`.
    """
    if matrix is None:  # only `obs` columns were requested
        return obs_values
    n_matrix_cols = matrix.shape[1]
    positions, n_from_matrix, n_from_obs = [], 0, 0
    for from_obs in is_obs:
        if from_obs:
            positions.append(n_matrix_cols + n_from_obs)
            n_from_obs += 1
        else:
            positions.append(n_from_matrix)
            n_from_matrix += 1
    if isinstance(matrix, DaskArray):
        import dask.array as da

        obs_values = da.from_array(
            obs_values, chunks=(matrix.chunks[0], obs_values.shape[1])
        )
        merged = da.concatenate([matrix, obs_values], axis=1)
    elif isinstance(matrix, CSBase):
        merged = sparse.hstack(
            [matrix, sparse.csr_array(obs_values)],  # noqa: TID251
            format="csr",
        )
    else:
        merged = np.hstack([np.asarray(matrix), obs_values])
    return merged[:, positions]


def _prepare_plot_data(  # noqa: PLR0912, PLR0915
    adata: AnnData,
    var_names: Sequence[str],
    groupby: str | Sequence[str] | None,
    *,
    use_raw: bool | None,
    log: bool,
    num_categories: int,
    layer: str | None,
    gene_symbols: str | None,
):
    """Select plotting data while preserving sparse and backed representations."""
    sanitize_anndata(adata)
    use_raw = check_use_raw(adata, use_raw, layer=layer)

    if groupby is None:
        groupby_keys = []
    elif isinstance(groupby, str):
        groupby_keys = [groupby]
    else:
        groupby_keys = list(groupby)

    groupby_index = None
    for group in groupby_keys:
        if group not in [*adata.obs, adata.obs.index.name]:
            index_msg = (
                f' or index name "{adata.obs.index.name}"'
                if adata.obs.index.name is not None
                else ""
            )
            msg = (
                "groupby has to be a valid observation. "
                f"Given {group}, is not in observations: "
                f"{adata.obs.columns.tolist()} {index_msg}"
            )
            raise ValueError(msg)
        if group in adata.obs.columns and group == adata.obs.index.name:
            msg = (
                f"Given group {group} is both and index and a column level, "
                "which is ambiguous."
            )
            raise ValueError(msg)
        if group == adata.obs.index.name:
            groupby_index = group

    grouping = adata.obs[[key for key in groupby_keys if key != groupby_index]].copy()
    if groupby_index is not None:
        grouping[groupby_index] = adata.obs.index
        grouping = grouping[groupby_keys]

    if not groupby_keys:
        categorical = pd.Series(np.repeat("", adata.n_obs)).astype("category")
    elif len(groupby_keys) == 1 and is_numeric_dtype(grouping[groupby_keys[0]]):
        categorical = pd.cut(grouping[groupby_keys[0]], num_categories)
    elif len(groupby_keys) == 1:
        categorical = grouping[groupby_keys[0]].astype("category")
        categorical.name = groupby_keys[0]
    else:
        # join the group values using "_" to make a new category; rows missing any
        # value stay NaN, and `object` keeps `1` from turning into "1.0"
        parts = [
            grouping[key].map(str, na_action="ignore").astype(object)
            for key in groupby_keys
        ]
        levels = [
            grouping[key].astype("category").cat.categories for key in groupby_keys
        ]
        # categories in product order of each column's categories
        all_cats = list(dict.fromkeys("_".join(map(str, k)) for k in product(*levels)))
        categorical = pd.Series(
            pd.Categorical(
                parts[0].str.cat([p.to_numpy() for p in parts[1:]], sep="_"),
                categories=all_cats,
            ),
            index=grouping.index,
            name="_".join(groupby_keys),
        ).cat.remove_unused_categories()

    var = adata.raw.var if use_raw else adata.var
    lookup = pd.Index(var[gene_symbols]) if gene_symbols is not None else var.index
    unique_var_names = list(dict.fromkeys(var_names))
    source = f"adata.var[{gene_symbols!r}]" if gene_symbols else "adata.var_names"
    indices: list[int] = []  # positions in `var` of the names that are features
    obs_keys: list[str] = []  # names that are (numeric) `obs` columns
    is_obs: list[bool] = []  # per name, in order: is it an `obs` column?
    for name in unique_var_names:
        in_obs, in_var = name in adata.obs.columns, name in lookup
        if in_obs and in_var:
            msg = f"The key {name!r} is found in both adata.obs and {source}."
            raise KeyError(msg)
        if in_obs:
            if not is_numeric_dtype(adata.obs[name]):
                msg = f"Column {name!r} of adata.obs is not numeric, so it can’t be plotted."
                raise TypeError(msg)
            obs_keys.append(name)
            is_obs.append(True)
            continue
        if not in_var:
            msg = (
                f"Could not find key {name!r} in columns of `adata.obs` or in {source}."
            )
            raise KeyError(msg)
        location = lookup.get_loc(name)
        if not isinstance(location, int | np.integer):
            msg = f"Found duplicate entries for {name!r} in {source}."
            raise KeyError(msg)
        indices.append(int(location))
        is_obs.append(False)

    if layer is not None:
        matrix = adata.layers[layer]
    elif use_raw:
        matrix = adata.raw.X
    else:
        matrix = adata.X

    if not indices:
        matrix = None
    elif adata.isbacked:
        order = np.argsort(indices)
        reverse = np.argsort(order)
        matrix = matrix[:, np.asarray(indices)[order]][:, reverse]
    else:
        matrix = matrix[:, indices]
    if obs_keys:
        matrix = _add_obs_columns(
            matrix, adata.obs[obs_keys].to_numpy(dtype=np.float64), is_obs
        )
    if matrix is not None and not isinstance(matrix, np.ndarray | CSBase | DaskArray):
        # e.g. jax arrays: aggregation doesn't support them, and only the plotted
        # features are left
        matrix = np.asarray(matrix)
    if isinstance(matrix, DaskArray):
        # only the few plotted features are left, and aggregation needs them in one chunk
        matrix = matrix.rechunk({1: -1})
    if log:
        matrix = np.log1p(matrix)

    groupby_name = categorical.name
    categorical = pd.Categorical(categorical)
    return (
        categorical.categories,
        categorical,
        groupby_name,
        matrix,
        unique_var_names,
    )


@set_module("scanpy.pl")
class BasePlot:
    """Generic class for the visualization of AnnData categories and selected `var` (features or genes).

    Takes care of the visual location of a main plot, additional plots
    in the margins (e.g. dendrogram, margin totals) and legends. Also
    understand how to adapt the visual parameter if the plot is rotated

    Classed based on BasePlot implement their own _mainplot() method.

    The BasePlot works by method chaining. For example:
    BasePlot(adata, ...).legend(title='legend').style(cmap='binary').show()
    """

    DEFAULT_SAVE_PREFIX = "baseplot_"
    MIN_FIGURE_HEIGHT = 2.5
    DEFAULT_CATEGORY_HEIGHT = 0.35
    DEFAULT_CATEGORY_WIDTH = 0.37

    # gridspec parameter. Sets the space between mainplot, dendrogram and legend
    DEFAULT_WSPACE = 0

    DEFAULT_COLORMAP = "winter"
    DEFAULT_LEGENDS_WIDTH = 1.5
    DEFAULT_COLOR_LEGEND_TITLE = "Expression\nlevel in group"

    MAX_NUM_CATEGORIES = 500  # maximum number of categories allowed to be plotted

    var_groups: VarGroups | None

    def __init__(  # noqa: PLR0913
        self,
        adata: AnnData,
        var_names: _VarNames | Mapping[str, _VarNames],
        groupby: str | Sequence[str],
        *,
        use_raw: bool | None = None,
        log: bool = False,
        num_categories: int = 7,
        categories_order: Sequence[str] | None = None,
        title: str | None = None,
        figsize: tuple[float, float] | None = None,
        gene_symbols: str | None = None,
        var_group_labels: Sequence[str] | None = None,
        var_group_positions: Sequence[tuple[int, int]] | None = None,
        var_group_rotation: float | None = None,
        layer: str | None = None,
        ax: _AxesSubplot | None = None,
        vmin: float | None = None,
        vmax: float | None = None,
        vcenter: float | None = None,
        norm: Normalize | None = None,
        **kwds,
    ):
        self.var_names, self.var_groups = _var_groups(var_names)
        if self.var_groups is None:
            self.var_groups = VarGroups.validate(var_group_labels, var_group_positions)
        elif var_group_labels is not None or var_group_positions is not None:
            msg = "var_group_labels and var_group_positions cannot be set if var_names is a dict"
            raise TypeError(msg)
        del var_group_labels, var_group_positions
        self.var_group_rotation = var_group_rotation
        self.width, self.height = figsize if figsize is not None else (None, None)

        (
            self.categories,
            self._groupby_obs,
            self._groupby_name,
            self._plot_data,
            self._plot_var_names,
        ) = _prepare_plot_data(
            adata,
            self.var_names,
            groupby,
            use_raw=use_raw,
            log=log,
            num_categories=num_categories,
            layer=layer,
            gene_symbols=gene_symbols,
        )
        self._obs_tidy = None
        if len(self.categories) > self.MAX_NUM_CATEGORIES:
            msg = (
                f"Over {self.MAX_NUM_CATEGORIES} categories found. "
                "Plot would be very large."
            )
            warn(msg, UserWarning)

        if categories_order is not None and set(self.categories) != set(
            categories_order
        ):
            logg.error(
                "Please check that the categories given by "
                "the `order` parameter match the categories that "
                "want to be reordered.\n\n"
                "Mismatch: "
                f"{set(self.categories).difference(categories_order)}\n\n"
                f"Given order categories: {categories_order}\n\n"
                f"{groupby} categories: {list(self.categories)}\n"
            )
            return

        self.adata = adata
        self.groupby = [groupby] if isinstance(groupby, str) else groupby
        self.log = log
        self.kwds = kwds

        self.vboundnorm = VBoundNorm(vmin=vmin, vmax=vmax, vcenter=vcenter, norm=norm)

        # set default values for legend
        self.color_legend_title = self.DEFAULT_COLOR_LEGEND_TITLE
        self.legends_width = self.DEFAULT_LEGENDS_WIDTH

        # set style defaults
        self.cmap = self.DEFAULT_COLORMAP

        # style default parameters
        self.are_axes_swapped = False
        self.categories_order = categories_order
        self.var_names_idx_order = None

        self.wspace = self.DEFAULT_WSPACE

        # minimum height required for legends to plot properly
        self.min_figure_height = self.MIN_FIGURE_HEIGHT

        self.fig_title = title

        self.group_extra_size = 0
        self.plot_group_extra = None
        # after .render() is called the fig value is assigned and ax_dict
        # contains a dictionary of the axes used in the plot
        self.fig = None
        self.ax_dict = None
        self.ax = ax

    @property
    def obs_tidy(self) -> pd.DataFrame:
        """Cell-level plotting data, materialized lazily for plots that need it."""
        if self._obs_tidy is None:
            data = (
                self._plot_data.toarray()
                if isinstance(self._plot_data, CSBase)
                else np.asarray(self._plot_data)
            )
            frame = pd.DataFrame(data, columns=self._plot_var_names)
            frame = frame.loc[:, self.var_names]
            frame.index = pd.CategoricalIndex(
                self._groupby_obs, name=self._groupby_name
            )
            self._obs_tidy = frame
        return self._obs_tidy

    @obs_tidy.setter
    def obs_tidy(self, value: pd.DataFrame) -> None:
        self._obs_tidy = value

    def _aggregate(self, func: AggType, *, data=None) -> pd.DataFrame:
        """Aggregate selected plotting data without constructing a cell-level frame."""
        data = self._plot_data if data is None else data
        with np.errstate(divide="ignore", invalid="ignore"):
            if func == "mean" and _contains_nan(data):
                values = _nan_skipping_mean(data, self._groupby_obs)
            else:
                values = _aggregate(data, by=self._groupby_obs, func=func)[func]
        if hasattr(values, "compute"):
            values = values.compute()
        if func == "mean" and np.issubdtype(data.dtype, np.floating):
            values = values.astype(data.dtype, copy=False)
        frame = pd.DataFrame(
            values,
            index=pd.CategoricalIndex(
                self.categories, categories=self.categories, name=self._groupby_name
            ),
            columns=self._plot_var_names,
        )
        return frame.loc[:, self.var_names]

    def swap_axes(self, *, swap_axes: bool | None = True) -> Self:
        """Plot a transposed image.

        By default, the x axis contains `var_names` (e.g. genes) and the y
        axis the `groupby` categories. By setting `swap_axes` then x are
        the `groupby` categories and y the `var_names`.

        Parameters
        ----------
        swap_axes
            Boolean to turn on (True) or off (False) 'swap_axes'. Default True


        Returns
        -------
        Returns `self` for method chaining.

        """
        self.DEFAULT_CATEGORY_HEIGHT, self.DEFAULT_CATEGORY_WIDTH = (
            self.DEFAULT_CATEGORY_WIDTH,
            self.DEFAULT_CATEGORY_HEIGHT,
        )

        self.are_axes_swapped = swap_axes
        return self

    def add_dendrogram(
        self,
        *,
        show: bool | None = True,
        dendrogram_key: str | None = None,
        size: float | None = 0.8,
    ) -> Self:
        r"""Show dendrogram based on the hierarchical clustering between the `groupby` categories.

        Categories are reordered to match the dendrogram order.

        The dendrogram information is computed using :func:`scanpy.tl.dendrogram`.
        If `sc.tl.dendrogram` has not been called previously the function is called
        with default parameters.

        The dendrogram is by default shown on the right side of the plot or on top
        if the axes are swapped.

        `var_names` are reordered to produce a more pleasing output if:
            * The data contains `var_groups`
            * the `var_groups` match the categories.

        The previous conditions happen by default when using Plot
        to show the results from :func:`~scanpy.tl.rank_genes_groups` (aka gene markers), by
        calling `scanpy.tl.rank_genes_groups_(plot_name)`.


        Parameters
        ----------
        show
            Boolean to turn on (True) or off (False) 'add_dendrogram'
        dendrogram_key
            Needed if `sc.tl.dendrogram` saved the dendrogram using a key different
            than the default name.
        size
            size of the dendrogram. Corresponds to width when dendrogram shown on
            the right of the plot, or height when shown on top. The unit is the same
            as in matplotlib (inches).

        Returns
        -------
        Returns `self` for method chaining.


        Examples
        --------
        >>> import scanpy as sc
        >>> adata = sc.datasets.pbmc68k_reduced()
        >>> markers = {"T-cell": "CD3D", "B-cell": "CD79A", "myeloid": "CST3"}
        >>> plot = sc.pl._baseplot_class.BasePlot(
        ...     adata, markers, groupby="bulk_labels"
        ... ).add_dendrogram()
        >>> plot.plot_group_extra  # doctest: +NORMALIZE_WHITESPACE
        {'kind': 'dendrogram',
         'width': 0.8,
         'dendrogram_key': None,
         'dendrogram_ticks': array([0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5])}

        """
        if not show:
            self.plot_group_extra = None
            return self

        if self.groupby is None or len(self.categories) <= 2:
            # dendrogram can only be computed  between groupby categories
            logg.warning(
                "Dendrogram not added. Dendrogram is added only "
                "when the number of categories to plot > 2"
            )
            return self

        self.group_extra_size = size

        # to correctly plot the dendrogram the categories need to be ordered
        # according to the dendrogram ordering.
        self._reorder_categories_after_dendrogram(dendrogram_key)

        dendro_ticks = np.arange(len(self.categories)) + 0.5

        self.group_extra_size = size
        self.plot_group_extra = {
            "kind": "dendrogram",
            "width": size,
            "dendrogram_key": dendrogram_key,
            "dendrogram_ticks": dendro_ticks,
        }
        return self

    def add_totals(
        self,
        *,
        show: bool | None = True,
        sort: Literal["ascending", "descending"] | None = None,
        size: float | None = 0.8,
        color: ColorLike | Sequence[ColorLike] | None = None,
    ) -> Self:
        r"""Show barplot for the number of cells in in `groupby` category.

        The barplot is by default shown on the right side of the plot or on top
        if the axes are swapped.


        Parameters
        ----------
        show
            Boolean to turn on (True) or off (False) 'add_totals'
        sort
            Set to either 'ascending' or 'descending' to reorder the categories
            by cell number
        size
            size of the barplot. Corresponds to width when shown on
            the right of the plot, or height when shown on top. The unit is the same
            as in matplotlib (inches).
        color
            Color for the bar plots or list of colors for each of the bar plots.
            By default, each bar plot uses the colors assigned in
            `adata.uns[{groupby}_colors]`.


        Returns
        -------
        Returns `self` for method chaining.


        Examples
        --------
        >>> import scanpy as sc
        >>> adata = sc.datasets.pbmc68k_reduced()
        >>> markers = {"T-cell": "CD3D", "B-cell": "CD79A", "myeloid": "CST3"}
        >>> plot = sc.pl._baseplot_class.BasePlot(
        ...     adata, markers, groupby="bulk_labels"
        ... ).add_totals()
        >>> plot.plot_group_extra["counts_df"]  # doctest: +SKIP
        bulk_labels
        CD4+/CD25 T Reg                  68
        CD4+/CD45RA+/CD25- Naive T        8
        CD4+/CD45RO+ Memory              19
        CD8+ Cytotoxic T                 54
        CD8+/CD45RA+ Naive Cytotoxic     43
        CD14+ Monocyte                  129
        CD19+ B                          95
        CD34+                            13
        CD56+ NK                         31
        Dendritic                       240
        Name: count, dtype: int64

        """
        self.group_extra_size = size

        if not show:
            # hide totals
            self.plot_group_extra = None
            self.group_extra_size = 0
            return self

        _sort = sort is not None
        _ascending = sort == "ascending"
        # honor `obs_tidy` if it was materialized (and maybe replaced) by the user
        groups = (
            pd.Series(self._groupby_obs)
            if self._obs_tidy is None
            else self._obs_tidy.index.to_series()
        )
        counts_df = groups.value_counts(sort=_sort, ascending=_ascending)

        if _sort:
            self.categories_order = counts_df.index

        self.plot_group_extra = {
            "kind": "group_totals",
            "width": size,
            "sort": sort,
            "counts_df": counts_df,
            "color": color,
        }
        return self

    def style(
        self, *, cmap: Colormap | str | Default | None = Default("no change")
    ) -> Self:
        r"""Set visual style parameters.

        Parameters
        ----------
        cmap
            Matplotlib color map, specified by name or directly.
            If ``None``, use :obj:`matplotlib.rcParams`\ ``["image.cmap"]``

        Returns
        -------
        Returns `self` for method chaining.

        """
        if not isinstance(cmap, Default):
            self.cmap = cmap
        return self

    def legend(
        self,
        *,
        show: bool | None = True,
        title: str | None = DEFAULT_COLOR_LEGEND_TITLE,
        width: float | None = DEFAULT_LEGENDS_WIDTH,
    ) -> Self:
        r"""Configure legend parameters.

        Parameters
        ----------
        show
            Set to 'False' to hide the default plot of the legend. This sets the
            legend width to zero which will result in a wider main plot.
        title
            Legend title. Appears on top of the color bar. Use ``\n`` to add line breaks.
        width
            Width of the legend. The unit is the same as in matplotlib (inches)

        Returns
        -------
        Returns `self` for method chaining.


        Examples
        --------
        Set legend title:

        >>> import scanpy as sc
        >>> adata = sc.datasets.pbmc68k_reduced()
        >>> markers = {'T-cell': 'CD3D', 'B-cell': 'CD79A', 'myeloid': 'CST3'}
        >>> dp = sc.pl._baseplot_class.BasePlot(adata, markers, groupby='bulk_labels') \
        ...     .legend(title='log(UMI counts + 1)')
        >>> dp.color_legend_title
        'log(UMI counts + 1)'

        """
        if not show:
            # turn of legends by setting width to 0
            self.legends_width = 0
        else:
            self.color_legend_title = title
            self.legends_width = width

        return self

    def get_axes(self) -> dict[str, Axes]:
        if self.ax_dict is None:
            self.make_figure()
        return self.ax_dict

    def _plot_totals(
        self, total_barplot_ax: Axes, orientation: Literal["top", "right"]
    ):
        """Make the bar plot for totals."""
        params = self.plot_group_extra
        counts_df: pd.DataFrame = params["counts_df"]
        if self.categories_order is not None:
            counts_df = counts_df.loc[self.categories_order]
        if params["color"] is None:
            color = self.adata.uns.get(f"{self.groupby}_colors", "salmon")
        else:
            color = params["color"]

        if orientation == "top":
            counts_df.plot(
                kind="bar",
                color=color,
                position=0.5,
                ax=total_barplot_ax,
                edgecolor="black",
                width=0.65,
            )
            # add numbers to the top of the bars
            max_y = max([p.get_height() for p in total_barplot_ax.patches])

            for p in total_barplot_ax.patches:
                p.set_x(p.get_x() + 0.5)
                if p.get_height() >= 1000:
                    display_number = f"{np.round(p.get_height() / 1000, decimals=1)}k"
                else:
                    display_number = np.round(p.get_height(), decimals=1)
                total_barplot_ax.annotate(
                    display_number,
                    (p.get_x() + p.get_width() / 2.0, (p.get_height() + max_y * 0.05)),
                    ha="center",
                    va="top",
                    xytext=(0, 10),
                    fontsize="x-small",
                    textcoords="offset points",
                )
            # for k in total_barplot_ax.spines.keys():
            #     total_barplot_ax.spines[k].set_visible(False)
            total_barplot_ax.set_ylim(0, max_y * 1.4)

        elif orientation == "right":
            counts_df.plot(
                kind="barh",
                color=color,
                position=-0.3,
                ax=total_barplot_ax,
                edgecolor="black",
                width=0.65,
            )

            # add numbers to the right of the bars
            max_x = max([p.get_width() for p in total_barplot_ax.patches])
            for p in total_barplot_ax.patches:
                if p.get_width() >= 1000:
                    display_number = f"{np.round(p.get_width() / 1000, decimals=1)}k"
                else:
                    display_number = np.round(p.get_width(), decimals=1)
                total_barplot_ax.annotate(
                    display_number,
                    ((p.get_width()), p.get_y() + p.get_height()),
                    ha="center",
                    va="top",
                    xytext=(10, 10),
                    fontsize="x-small",
                    textcoords="offset points",
                )
            total_barplot_ax.set_xlim(0, max_x * 1.4)

        total_barplot_ax.grid(visible=False)
        total_barplot_ax.axis("off")

    def _plot_colorbar(self, color_legend_ax: Axes, normalize) -> None:
        """Plot a horizontal colorbar given the ax an normalize values.

        Parameters
        ----------
        color_legend_ax
        normalize

        Returns
        -------
        `None`, updates color_legend_ax

        """
        cmap = colormaps.get_cmap(self.cmap)

        import matplotlib.colorbar
        from matplotlib.cm import ScalarMappable

        mappable = ScalarMappable(norm=normalize, cmap=cmap)

        matplotlib.colorbar.Colorbar(
            color_legend_ax, mappable=mappable, orientation="horizontal"
        )

        color_legend_ax.set_title(self.color_legend_title, fontsize="small")

        color_legend_ax.xaxis.set_tick_params(labelsize="small")

    def _plot_legend(self, legend_ax, return_ax_dict, normalize):
        # to maintain the fixed height size of the legends, a
        # spacer of variable height is added at top and bottom.
        # The structure for the legends is:
        # first row: variable space to keep the first rows of the same size
        # second row: size legend

        legend_height = self.min_figure_height * 0.08
        height_ratios = [
            self.height - legend_height,
            legend_height,
        ]
        fig, legend_gs = make_grid_spec(
            legend_ax, nrows=2, ncols=1, height_ratios=height_ratios
        )

        color_legend_ax = fig.add_subplot(legend_gs[1])

        self._plot_colorbar(color_legend_ax, normalize)
        return_ax_dict["color_legend_ax"] = color_legend_ax

    def _mainplot(self, ax: Axes):
        y_labels = self.categories
        x_labels = self.var_names

        if self.var_names_idx_order is not None:
            x_labels = [x_labels[x] for x in self.var_names_idx_order]

        if self.categories_order is not None:
            y_labels = self.categories_order

        if self.are_axes_swapped:
            x_labels, y_labels = y_labels, x_labels
            ax.set_xlabel(self.groupby)
        else:
            ax.set_ylabel(self.groupby)

        y_ticks = np.arange(len(y_labels)) + 0.5
        ax.set_yticks(y_ticks)
        ax.set_yticklabels(y_labels)

        x_ticks = np.arange(len(x_labels)) + 0.5
        ax.set_xticks(x_ticks)
        ax.set_xticklabels(x_labels, rotation=90, ha="center", minor=False)

        ax.tick_params(axis="both", labelsize="small")
        ax.grid(visible=False)

        # to be consistent with the heatmap plot, is better to
        # invert the order of the y-axis, such that the first group is on
        # top
        ax.set_ylim(len(y_labels), 0)
        ax.set_xlim(0, len(x_labels))

        return check_colornorm(
            self.vboundnorm.vmin,
            self.vboundnorm.vmax,
            self.vboundnorm.vcenter,
            self.vboundnorm.norm,
        )

    def make_figure(self) -> None:
        r"""Render the image but does not call :func:`matplotlib.pyplot.show`.

        Useful when several plots are put together into one figure.

        See Also
        --------
        `show()`: Renders and shows the plot.
        `savefig()`: Saves the plot.

        Examples
        --------
        >>> import scanpy as sc
        >>> import matplotlib.pyplot as plt
        >>> adata = sc.datasets.pbmc68k_reduced()
        >>> markers = ['C1QA', 'PSAP', 'CD79A', 'CD79B', 'CST3', 'LYZ']
        >>> fig, (ax0, ax1) = plt.subplots(1, 2)
        >>> sc.pl.MatrixPlot(adata, markers, groupby='bulk_labels', ax=ax0) \
        ...     .style(cmap='Blues', edge_color='none').make_figure()
        >>> sc.pl.DotPlot(adata, markers, groupby='bulk_labels', ax=ax1).make_figure()

        """
        mainplot_height, mainplot_width = self._init_figure_size()
        gs = self._make_figure_grid(mainplot_width)
        self._add_fig_title(gs[0, 0])
        mainplot_gs = self._make_mainplot_grid(
            gs[0, 0], mainplot_height, mainplot_width - self.group_extra_size
        )
        main_ax = self.fig.add_subplot(mainplot_gs[2, 0])
        return_ax_dict = {
            "mainplot_ax": main_ax,
            **self._plot_group_extra_and_var_groups(mainplot_gs, main_ax),
        }

        # plot the mainplot
        normalize = self._mainplot(main_ax)

        # code from pandas.plot in add_totals adds
        # minor ticks that need to be removed
        main_ax.yaxis.set_tick_params(which="minor", left=False, right=False)
        main_ax.xaxis.set_tick_params(which="minor", top=False, bottom=False, length=0)
        main_ax.set_zorder(100)
        if self.legends_width > 0:
            legend_ax = self.fig.add_subplot(gs[0, 1])
            self._plot_legend(legend_ax, return_ax_dict, normalize)

        self.ax_dict = return_ax_dict

    def _init_figure_size(self) -> tuple[float, float]:
        """Set figure height and width if unset, and return main plot height and width."""
        category_height = self.DEFAULT_CATEGORY_HEIGHT
        category_width = self.DEFAULT_CATEGORY_WIDTH

        if self.height is None:
            mainplot_height = len(self.categories) * category_height
            mainplot_width = (
                len(self.var_names) * category_width + self.group_extra_size
            )
            if self.are_axes_swapped:
                mainplot_height, mainplot_width = mainplot_width, mainplot_height

            height = mainplot_height + 1  # +1 for labels

            # if the number of categories is small use
            # a larger height, otherwise the legends do not fit
            self.height = max([self.min_figure_height, height])
            self.width = mainplot_width + self.legends_width
        else:
            self.min_figure_height = self.height
            mainplot_height = self.height

            mainplot_width = self.width - (self.legends_width + self.group_extra_size)
        return mainplot_height, mainplot_width

    def _make_figure_grid(self, mainplot_width: float) -> gridspec.GridSpecBase:
        """Create `self.fig` with a layout of 1 rows x 2 columns.

        First ax is for the main figure, second ax is to plot legends.
        """
        legends_width_spacer = 0.7 / self.width
        self.fig, gs = make_grid_spec(
            self.ax or (self.width, self.height),
            nrows=1,
            ncols=2,
            wspace=legends_width_spacer,
            width_ratios=[mainplot_width + self.group_extra_size, self.legends_width],
        )
        return gs

    def _add_fig_title(self, spec: gridspec.SubplotSpec) -> None:
        if self.fig_title is None or self.fig_title.strip() == "":
            return
        # for the figure title use the ax that contains
        # all the main graphical elements (main plot, dendrogram etc)
        # otherwise the title may overlay with the figure.
        # also, this puts the title centered on the main figure and not
        # centered between the main figure and the legends
        _ax = self.fig.add_subplot(spec)
        _ax.axis("off")
        _ax.set_title(self.fig_title)

    def _make_mainplot_grid(
        self, spec: gridspec.SubplotSpec, mainplot_height: float, mainplot_width: float
    ) -> gridspec.GridSpecFromSubplotSpec:
        """Divide the main plot area into three rows and two columns.

        First row is an spacer that is adjusted in case the
        legends need more height than the main plot.
        Second row is for brackets (if needed).
        Third row is for mainplot and dendrogram/totals
        (legend goes in a separate area).
        If axes are swapped, rows and columns are swapped.
        """
        category_height = self.DEFAULT_CATEGORY_HEIGHT
        if self.var_groups:
            # add some space in case 'brackets' want to be plotted on top of the image
            if self.are_axes_swapped:
                var_groups_height = category_height
            else:
                var_groups_height = category_height / 2

        else:
            var_groups_height = 0

        spacer_height = self.height - var_groups_height - mainplot_height
        if not self.are_axes_swapped:
            height_ratios = [spacer_height, var_groups_height, mainplot_height]
            width_ratios = [mainplot_width, self.group_extra_size]

        else:
            height_ratios = [spacer_height, self.group_extra_size, mainplot_height]
            width_ratios = [mainplot_width, var_groups_height]

        return gridspec.GridSpecFromSubplotSpec(
            nrows=3,
            ncols=2,
            wspace=self.wspace,
            hspace=0.0,
            subplot_spec=spec,
            width_ratios=width_ratios,
            height_ratios=height_ratios,
        )

    def _plot_group_extra_and_var_groups(
        self, mainplot_gs: gridspec.GridSpecFromSubplotSpec, main_ax: Axes
    ) -> dict[str, Axes]:
        """Add and plot dendrogram/totals and var group brackets next to the main plot."""
        # position, shared axis, and orientation of the axes right of / above main_ax
        right = mainplot_gs[2, 1], dict(sharey=main_ax), "right"
        top = mainplot_gs[1, 0], dict(sharex=main_ax), "top"
        (
            (extra_spec, extra_kw, extra_orientation),
            (var_spec, var_kw, var_orientation),
        ) = (top, right) if self.are_axes_swapped else (right, top)

        ax_dict: dict[str, Axes] = {}
        if self.plot_group_extra is not None:
            ax_dict["group_extra_ax"] = self.fig.add_subplot(extra_spec, **extra_kw)
        if self.var_groups:
            ax_dict["gene_group_ax"] = self.fig.add_subplot(var_spec, **var_kw)

        if self.plot_group_extra is not None:
            self._plot_group_extra(ax_dict["group_extra_ax"], extra_orientation)
        # plot group legends on top or left of main_ax (if given)
        if self.var_groups:
            _plot_var_groups_brackets(
                ax_dict["gene_group_ax"],
                var_groups=self.var_groups,
                rotation=self.var_group_rotation,
                left_adjustment=0.2,
                right_adjustment=0.7,
                orientation=var_orientation,
                wide=True,
            )
        return ax_dict

    def _plot_group_extra(
        self, group_extra_ax: Axes, orientation: Literal["top", "right"]
    ) -> None:
        if self.plot_group_extra["kind"] == "dendrogram":
            _plot_dendrogram(
                group_extra_ax,
                self.adata,
                self.groupby,
                dendrogram_key=self.plot_group_extra["dendrogram_key"],
                ticks=self.plot_group_extra["dendrogram_ticks"],
                orientation=orientation,
            )
        if self.plot_group_extra["kind"] == "group_totals":
            self._plot_totals(group_extra_ax, orientation)

    def show(self, *, return_axes: bool | None = None) -> dict[str, Axes] | None:
        """Show the figure.

        Parameters
        ----------
        return_axes
             If true return a dictionary with the figure axes. When return_axes is true
             then :func:`matplotlib.pyplot.show` is not called.

        Returns
        -------
        If `return_axes=True`: Dict of :class:`matplotlib.axes.Axes`. The dict key
        indicates the type of ax (eg. `mainplot_ax`)

        See Also
        --------
        `render()`: Renders the plot but does not call :func:`matplotlib.pyplot.show`
        `savefig()`: Saves the plot.

        Examples
        --------
        >>> import scanpy as sc
        >>> adata = sc.datasets.pbmc68k_reduced()
        >>> markers = ["C1QA", "PSAP", "CD79A", "CD79B", "CST3", "LYZ"]
        >>> sc.pl._baseplot_class.BasePlot(adata, markers, groupby="bulk_labels").show()

        """
        self.make_figure()

        if return_axes:
            return self.ax_dict
        else:
            plt.show()

    def savefig(self, filename: str, bbox_inches: str | None = "tight", **kwargs):
        """Save the current figure.

        Parameters
        ----------
        filename
            Figure filename. Figure *format* is taken from the file ending unless
            the parameter `format` is given.
        bbox_inches
            By default is set to 'tight' to avoid cropping of the legends.
        kwargs
            Passed to :func:`matplotlib.pyplot.savefig`

        See Also
        --------
        `render()`: Renders the plot but does not call :func:`matplotlib.pyplot.show`
        `show()`: Renders and shows the plot

        Examples
        --------
        >>> import scanpy as sc
        >>> adata = sc.datasets.pbmc68k_reduced()
        >>> markers = ["C1QA", "PSAP", "CD79A", "CD79B", "CST3", "LYZ"]
        >>> sc.pl._baseplot_class.BasePlot(
        ...     adata, markers, groupby="bulk_labels"
        ... ).savefig("plot.pdf")

        """
        self.make_figure()
        plt.savefig(filename, bbox_inches=bbox_inches, **kwargs)

    def _reorder_categories_after_dendrogram(self, dendrogram_key: str | None) -> None:
        """Reorder the the groupby observations based on the dendrogram results.

        The function checks if a dendrogram has already been precomputed.
        If not, `sc.tl.dendrogram` is run with default parameters.

        The results found in `.uns[dendrogram_key]` are used to reorder
        `var_group_labels` and `var_group_positions`.


        Returns
        -------
        `None`, internally updates
        `categories_idx_ordered`, `var_group_names_idx_ordered`,
        `var_group_labels`, `var_group_positions`, and `var_groups`

        """
        rv = _reorder_categories_after_dendrogram(
            self.adata,
            self.groupby,
            dendrogram_key=dendrogram_key,
            var_names=self.var_names,
            var_groups=self.var_groups,
            categories=self.categories,
        )

        self.categories_idx_ordered = rv["categories_idx_ordered"]
        self.categories_order = rv["categories_ordered"]
        self.var_names_idx_order = rv["var_names_idx_ordered"]
        self.var_names_ordered = rv["var_names_ordered"]
        self.var_groups = rv["var_groups"]


def _var_groups(
    var_names: _VarNames | Mapping[str, _VarNames],
) -> tuple[Sequence[str], VarGroups | None]:
    """Normalize var_names.

    If it’s a mapping, also return var_group_labels and var_group_positions.
    """
    if not isinstance(var_names, Mapping):
        var_names = [var_names] if isinstance(var_names, str) else var_names
        return var_names, None
    if len(var_names) == 0:
        return [], None

    var_group_labels: list[str] = []
    var_names_seq: list[str] = []
    var_group_positions: list[tuple[int, int]] = []
    for label, vars in var_names.items():
        vars_list = [vars] if isinstance(vars, str) else vars
        start = len(var_names_seq)
        # use list() in case var_list is a numpy array or pandas series
        var_names_seq.extend(list(vars_list))
        var_group_labels.append(label)
        var_group_positions.append((start, start + len(vars_list) - 1))
    if not var_names_seq:
        msg = "No valid var_names were passed."
        raise ValueError(msg)
    return var_names_seq, VarGroups(var_group_labels, var_group_positions)
