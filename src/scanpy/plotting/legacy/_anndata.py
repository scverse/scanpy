"""Plotting functions for AnnData."""

from __future__ import annotations

from collections import OrderedDict
from collections.abc import Collection, Mapping, Sequence
from dataclasses import dataclass, field
from itertools import pairwise, product
from types import NoneType
from typing import TYPE_CHECKING, NamedTuple, TypedDict, cast

import numpy as np
import pandas as pd
from matplotlib import colormaps, gridspec, patheffects, rcParams
from matplotlib import pyplot as plt
from matplotlib.colors import is_color_like
from pandas.api.types import CategoricalDtype, is_numeric_dtype

from ... import get
from ... import logging as logg
from ..._compat import CSBase
from ..._settings import Default, settings
from ..._utils import (
    _doc_params,
    check_use_raw,
    get_literal_vals,
    own_deprecations,
    sanitize_anndata,
)
from . import _utils, mpl_settings
from ._docs import (
    doc_common_plot_args,
    doc_scatter_basic,
    doc_show_save_ax,
    doc_vboundnorm,
)
from ._utils import (
    _deprecated_scale,
    _dk,
    _obs_vector_compat,
    check_colornorm,
    scatter_base,
    scatter_group,
    setup_axes,
)

if TYPE_CHECKING:
    from collections.abc import Iterable
    from typing import Literal, Self

    from anndata import AnnData
    from cycler import Cycler
    from matplotlib.axes import Axes
    from matplotlib.collections import QuadMesh
    from matplotlib.colors import Colormap, ListedColormap, Normalize
    from matplotlib.figure import Figure
    from numpy.typing import NDArray
    from seaborn import FacetGrid
    from seaborn.matrix import ClusterGrid

    from ._utils import ColorLike, DensityNorm, _FontSize, _FontWeight, _LegendLoc

# TODO: is that all?
type _Basis = Literal["pca", "tsne", "umap", "diffmap", "draw_graph_fr"]
type _VarNames = str | Sequence[str]


class VarGroups(NamedTuple):
    labels: Sequence[str]
    """Var labels."""
    positions: Sequence[tuple[int, int]]
    """Var positions.

    Each item in the list should contain the start and end position that the bracket should cover.
    Eg. `[(0, 4), (5, 8)]` means that there are two brackets,
    one for the var_names (eg genes) in positions 0-4 and other for positions 5-8
    """

    @classmethod
    def validate(
        cls, labels: Sequence[str] | None, positions: Sequence[tuple[int, int]] | None
    ) -> Self | None:
        if labels is None and positions is None:
            return None
        if labels is None or positions is None:
            msg = (
                "If var_group_labels or var_group_positions are given, "
                "both have to be given."
            )
            raise ValueError(msg)
        if len(labels) != len(positions):
            msg = (
                "var_group_labels and var_group_positions must have the same length. "
                f"Got {len(labels)=} and {len(positions)=}."
            )
            raise ValueError(msg)
        return None if len(labels) == 0 else cls(labels, positions)


@_doc_params(scatter_temp=doc_scatter_basic, show_save_ax=doc_show_save_ax)
def scatter(  # noqa: PLR0913
    adata: AnnData,
    x: str | None = None,
    y: str | None = None,
    *,
    color: str | ColorLike | Collection[str | ColorLike] | None = None,
    use_raw: bool | None = None,
    layers: str | Collection[str] | None = None,
    sort_order: bool = True,
    alpha: float | None = None,
    basis: _Basis | None = None,
    groups: str | Iterable[str] | None = None,
    components: str | Collection[str] | None = None,
    projection: Literal["2d", "3d"] = "2d",
    legend_loc: _LegendLoc | None = "right margin",
    legend_fontsize: float | _FontSize | None = None,
    legend_fontweight: int | _FontWeight | None = None,
    legend_fontoutline: float | None = None,
    color_map: str | Colormap | None = None,
    palette: Cycler | ListedColormap | ColorLike | Sequence[ColorLike] | None = None,
    frameon: bool | None = None,
    right_margin: float | None = None,
    left_margin: float | None = None,
    size: float | None = None,
    marker: str | Sequence[str] = ".",
    title: str | Collection[str] | None = None,
    show: bool | None = None,
    ax: Axes | None = None,
    # deprecated
    save: str | bool | None = None,
) -> Axes | list[Axes] | None:
    """Scatter plot along observations or variables axes.

    Color the plot using annotations of observations (`.obs`), variables
    (`.var`) or expression of genes (`.var_names`).

    Parameters
    ----------
    adata
        Annotated data matrix.
    x
        x coordinate.
    y
        y coordinate.
    color
        Keys for annotations of observations/cells or variables/genes,
        or a hex color specification, e.g.,
        `'ann1'`, `'#fe57a1'`, or `['ann1', 'ann2']`.
    use_raw
        Whether to use `raw` attribute of `adata`. Defaults to `True` if `.raw` is present.
    layers
        Use the `layers` attribute of `adata` if present: specify the layer for
        `x`, `y` and `color`. If `layers` is a string, then it is expanded to
        `(layers, layers, layers)`.
    basis
        String that denotes a plotting tool that computed coordinates.
    {scatter_temp}
    {show_save_ax}

    Returns
    -------
    If `show==False` a :class:`~matplotlib.axes.Axes` or a list of it.

    Examples
    --------
    Plot two `.obs` annotations against each other and colour by a third.

    ..  exec-jupyter::

        import scanpy as sc
        sc.settings.preset = sc.Preset.ScanpyV1
        adata = sc.datasets.pbmc68k_reduced()
        sc.pl.scatter(adata, x="n_counts", y="n_genes", color="bulk_labels")

    Plot expression of two genes against each other.

    ..  exec-jupyter::

        sc.pl.scatter(adata, x="CD79A", y="CD3D", color="bulk_labels")

    Use a precomputed embedding via the `basis` argument.

    ..  exec-jupyter::

        sc.pl.scatter(adata, basis="umap", color="bulk_labels")

    """
    # color can be a obs column name or a matplotlib color specification (or a collection thereof)
    if color is not None:
        color = cast(
            "Collection[str | ColorLike]",
            [color] if isinstance(color, str) or is_color_like(color) else color,
        )
    args = locals()

    if basis is not None:
        return _ScatterObs(**args).plot()
    if x is None or y is None:
        msg = "Either provide a `basis` or `x` and `y`."
        raise ValueError(msg)
    if _check_if_annotations(adata, "obs", x=x, y=y, colors=color, use_raw=use_raw):
        return _ScatterObs(**args).plot()
    if _check_if_annotations(adata, "var", x=x, y=y, colors=color, use_raw=use_raw):
        args_t = {**args, "adata": adata.T}
        axs = _ScatterObs(**args_t).plot()
        # store .uns annotations that were added to the new adata object
        adata.uns = args_t["adata"].uns
        return axs
    msg = (
        "`x`, `y`, and potential `color` inputs must all "
        "come from either `.obs` or `.var`"
    )
    raise ValueError(msg)


def _check_if_annotations(
    adata: AnnData,
    axis_name: Literal["obs", "var"],
    *,
    x: str | None = None,
    y: str | None = None,
    colors: Collection[str | ColorLike] | None = None,
    use_raw: bool | None = None,
) -> bool:
    """Check if `x`, `y`, and `colors` are annotations of `adata`.

    In the case of `colors`, valid matplotlib colors are also accepted.

    If `axis_name` is `obs`, checks in `adata.obs.columns` and `adata.var_names`,
    if `axis_name` is `var`, checks in `adata.var.columns` and `adata.obs_names`.
    """
    annotations: pd.Index[str] = getattr(adata, axis_name).columns
    other_ax_obj = (
        adata.raw if check_use_raw(adata, use_raw) and axis_name == "obs" else adata
    )
    names: pd.Index[str] = getattr(
        other_ax_obj, "var" if axis_name == "obs" else "obs"
    ).index

    def is_annotation(needle: pd.Index) -> NDArray[np.bool]:
        return needle.isin({None}) | needle.isin(annotations) | needle.isin(names)

    if not is_annotation(pd.Index([x, y])).all():
        return False

    color_idx = pd.Index(colors if colors is not None else [])
    # Colors are valid
    color_valid: NDArray[np.bool] = np.fromiter(
        map(is_color_like, color_idx), dtype=np.bool, count=len(color_idx)
    )
    # Annotation names are valid too
    color_valid[~color_valid] = is_annotation(color_idx[~color_valid])
    return bool(color_valid.all())


@dataclass(kw_only=True)
class _ScatterObs:
    """Scatter plot along observations.

    The fields are the parameters of :func:`scatter`, see its docstring.
    """

    adata: AnnData
    x: str | None = None
    y: str | None = None
    color: Collection[str | ColorLike] | None = None
    use_raw: bool | None = None
    layers: str | Collection[str] | None = None
    sort_order: bool = True
    alpha: float | None = None
    basis: _Basis | None = None
    groups: str | Iterable[str] | None = None
    components: str | Collection[str] | None = None
    projection: Literal["2d", "3d"] = "2d"
    legend_loc: _LegendLoc | None = "right margin"
    legend_fontsize: float | _FontSize | None = None
    legend_fontweight: int | _FontWeight | None = None
    legend_fontoutline: float | None = None
    color_map: str | Colormap | None = None
    palette: Cycler | ListedColormap | ColorLike | Sequence[ColorLike] | None = None
    frameon: bool | None = None
    right_margin: float | None = None
    left_margin: float | None = None
    size: float | None = None
    marker: str | Sequence[str] = "."
    title: str | Collection[str] | None = None
    show: bool | None = None
    save: str | bool | None = None
    ax: Axes | None = None

    keys: Collection[str | ColorLike] = field(init=False)
    """Color keys, one per panel."""
    xy: np.ndarray = field(init=False)
    """Coordinates of the observations."""

    def plot(self) -> Axes | list[Axes] | None:
        sanitize_anndata(self.adata)

        self.use_raw = check_use_raw(self.adata, self.use_raw)
        layers = self._check_layers()
        if self.legend_loc not in (
            valid_legend_locs := get_literal_vals(_utils._LegendLoc)
        ):
            msg = f"Invalid `legend_loc`, need to be one of: {valid_legend_locs}."
            raise ValueError(msg)
        components = self._components()
        self.keys = ["grey"] if self.color is None else self.color
        if self.title is not None and isinstance(self.title, str):
            self.title = [self.title]
        highlights = self.adata.uns.get("highlights", [])
        self.xy = self._coords(components, layers)

        if self.size is None:
            n = self.xy.shape[0]
            self.size = 120000 / n
        if self.legend_fontsize is None:
            self.legend_fontsize = rcParams["legend.fontsize"]

        axs = self._plot_base(components, highlights, color_layer=layers[2])
        self._remove_frames(axs)

        show = settings.autoshow if self.show is None else self.show
        _utils.savefig_or_show(
            "scatter" if self.basis is None else self.basis, show=show, save=self.save
        )
        if show:
            return None
        if len(self.keys) > 1:
            return axs
        return axs[0]

    def _check_layers(self) -> tuple[str | None, ...]:
        """Expand and validate `layers` into one layer each for `x`, `y`, and `color`."""
        layers = self.layers
        if layers in ["X", None] or (
            isinstance(layers, str) and layers in self.adata.layers
        ):
            layers = (layers, layers, layers)
        elif isinstance(layers, Collection) and len(layers) == 3:
            layers = tuple(layers)
            for layer in layers:
                if layer not in self.adata.layers and layer not in ["X", None]:
                    msg = (
                        "`layers` should have elements that are "
                        "either None or in adata.layers.keys()."
                    )
                    raise ValueError(msg)
        else:
            msg = (
                "`layers` should be a string or a collection of strings "
                f"with length 3, had value '{layers}'"
            )
            raise ValueError(msg)
        if self.use_raw and layers not in [("X", "X", "X"), (None, None, None)]:
            msg = "`use_raw` must be `False` if layers are used."
            raise ValueError(msg)
        return layers

    def _components(self) -> NDArray[np.int_]:
        """Parse 1-based `components` into 0-based indices."""
        components = self.components
        if components is None:
            components = "1,2" if "2d" in self.projection else "1,2,3"
        if isinstance(components, str):
            components = components.split(",")
        return np.array(components).astype(int) - 1

    def _coords(
        self, components: NDArray[np.int_], layers: tuple[str | None, ...]
    ) -> np.ndarray:
        """Get the coordinates to plot, either from an embedding or from `x` and `y`."""
        if self.basis is not None:
            try:
                # ignore the '0th' diffusion component
                if self.basis == "diffmap":
                    components += 1
                xy = self.adata.obsm[f"X_{self.basis}"][:, components]
                # correct the component vector for use in labeling etc.
                if self.basis == "diffmap":
                    components -= 1
            except KeyError:
                msg = f"compute coordinates using visualization tool {self.basis} first"
                raise KeyError(msg) from None
        elif self.x is not None and self.y is not None:
            x_arr, y_arr = (
                _obs_vector_compat(self.adata, k, use_raw=self.use_raw, layer=layer)
                for layer, k in zip(layers, [self.x, self.y], strict=False)
            )
            xy = np.c_[x_arr, y_arr]
        else:
            msg = "Either provide a `basis` or `x` and `y`."
            raise ValueError(msg)
        return xy

    def _plot_base(
        self,
        components: NDArray[np.int_],
        highlights: Collection[str],
        *,
        color_layer: str | None,
    ) -> list[Axes]:
        """Plot all panels, then the groups and legends of categorical keys."""
        palettes = self._palettes()
        component_name = _component_name(self.basis)
        color_ids, categoricals, colorbars = self._colors(layer=color_layer)

        right_margin = self.right_margin
        if (
            right_margin is None
            and len(categoricals) > 0
            and self.legend_loc == "right margin"
        ):
            right_margin = 0.5
        title = self.title
        if title is None and self.keys[0] is not None:
            title = [
                key.replace("_", " ") if not is_color_like(key) else ""
                for key in self.keys
            ]

        axs = cast(
            "list[Axes]",
            scatter_base(
                self.xy,
                title=title,
                alpha=self.alpha,
                component_name=component_name,
                axis_labels=(self.x, self.y) if component_name is None else None,
                component_indexnames=components + 1,
                projection=self.projection,
                colors=color_ids,
                highlights=highlights,
                colorbars=colorbars,
                right_margin=right_margin,
                left_margin=self.left_margin,
                sizes=[self.size for _ in self.keys],
                markers=self.marker,
                color_map=self.color_map,
                show_ticks=component_name is None,
                ax=self.ax,
            ),
        )

        # loop over all categorical annotation and plot it
        for ikey, pal in zip(categoricals, palettes, strict=False):
            self._plot_categorical(axs[ikey], self.keys[ikey], pal)
        return axs

    def _palettes(self) -> list[str | Cycler]:
        """Get one palette per categorical key."""
        palette = self.palette
        if isinstance(palette, Sequence) and not isinstance(palette, str):
            palettes = palette if not is_color_like(palette[0]) else [palette]
        else:
            palettes = [palette for _ in range(len(self.keys))]
        return [_utils.default_palette(palette) for palette in palettes]

    def _colors(
        self, *, layer: str | None
    ) -> tuple[list[np.ndarray | ColorLike], list[int], list[bool]]:
        """Generate colors for each of `keys`.

        Returns the colors, the indices of the categorical keys, and whether to draw colorbars.
        """
        adata = self.adata
        color_ids: list[np.ndarray | ColorLike] = []
        categoricals = []
        colorbars = []
        for ikey, key in enumerate(self.keys):
            c = "white"
            categorical = False  # by default, assume continuous or flat color
            colorbar = None
            # test whether we have categorial or continuous annotation
            if key in adata.obs:
                if isinstance(adata.obs[key].dtype, CategoricalDtype):
                    categorical = True
                else:
                    c = adata.obs[key].to_numpy()
            # coloring according to gene expression
            elif (
                self.use_raw and adata.raw is not None and key in adata.raw.var_names
            ) or (key in adata.var_names):
                c = _obs_vector_compat(adata, key, use_raw=self.use_raw, layer=layer)
            elif is_color_like(key):  # a flat color
                c = key
                colorbar = False
            else:
                msg = (
                    f"key {key!r} is invalid! pass valid observation annotation, "
                    f"one of {adata.obs.columns.tolist()} or a gene name {adata.var_names}"
                )
                raise ValueError(msg)
            if colorbar is None:
                colorbar = not categorical
            colorbars.append(colorbar)
            if categorical:
                categoricals.append(ikey)
            color_ids.append(c)
        return color_ids, categoricals, colorbars

    def _plot_categorical(self, ax: Axes, key: str, palette: str | Cycler) -> None:
        """Plot the groups of categorical annotation `key` and add a legend."""
        _utils.add_colors_for_categorical_sample_annotation(
            self.adata,
            key,
            palette=palette,
            force_update_colors=self.palette is not None,
        )
        # actually plot the groups
        centroids = self._plot_groups(ax, key)
        self._add_legend(ax, key, centroids)

    def _plot_groups(self, ax: Axes, key: str) -> dict[str, np.ndarray]:
        """Plot the groups of `key`, and the remaining points in grey.

        Returns the group centroids if the legend is drawn on data.
        """
        adata, xy = self.adata, self.xy
        with_centroids = self.legend_loc.startswith("on data")
        scatter_kw = dict(
            projection=self.projection,
            size=self.size,
            alpha=self.alpha,
            marker=self.marker,
        )
        mask_remaining = np.ones(xy.shape[0], dtype=bool)
        centroids = {}
        if self.groups is None:
            for iname, name in enumerate(adata.obs[key].cat.categories):
                if name not in settings.categories_to_ignore:
                    mask = scatter_group(ax, key, iname, adata, xy, **scatter_kw)
                    mask_remaining[mask] = False
                    if with_centroids:
                        _add_centroid(centroids, name, xy, mask)
        else:
            groups = [self.groups] if isinstance(self.groups, str) else self.groups
            for name in groups:
                if name not in set(adata.obs[key].cat.categories):
                    msg = (
                        f"{name!r} is invalid! specify valid name, "
                        f"one of {adata.obs[key].cat.categories}"
                    )
                    raise ValueError(msg)
                else:
                    iname = np.flatnonzero(adata.obs[key].cat.categories == name)[0]
                    mask = scatter_group(ax, key, iname, adata, xy, **scatter_kw)
                    if with_centroids:
                        _add_centroid(centroids, name, xy, mask)
                    mask_remaining[mask] = False
        if mask_remaining.sum() > 0:
            data = [xy[mask_remaining, 0], xy[mask_remaining, 1]]
            if self.projection == "3d":
                data.append(xy[mask_remaining, 2])
            ax.scatter(
                *data,
                marker=self.marker,
                c="lightgrey",
                s=self.size,
                edgecolors="none",
                zorder=-1,
            )
        return centroids

    def _add_legend(self, ax: Axes, key: str, centroids: dict[str, np.ndarray]) -> None:
        """Add a legend for categorical annotation `key`, either on data or next to it."""
        categories = self.adata.obs[key].cat.categories
        legend = None
        if self.legend_loc.startswith("on data"):
            self._add_legend_on_data(ax, categories, centroids)
        elif self.legend_loc == "right margin":
            legend = ax.legend(
                frameon=False,
                loc="center left",
                bbox_to_anchor=(1, 0.5),
                ncol=(
                    1 if len(categories) <= 14 else 2 if len(categories) <= 30 else 3
                ),
                fontsize=self.legend_fontsize,
            )
        elif self.legend_loc != "none":
            legend = ax.legend(
                frameon=False, loc=self.legend_loc, fontsize=self.legend_fontsize
            )
        if legend is not None:
            for handle in legend.legend_handles:
                handle.set_sizes([300.0])

    def _add_legend_on_data(
        self, ax: Axes, categories: pd.Index, centroids: dict[str, np.ndarray]
    ) -> None:
        """Label the group centroids, and optionally export their positions."""
        if self.legend_fontweight is None:
            self.legend_fontweight = "bold"
        if self.legend_fontoutline is not None:
            path_effect = [
                patheffects.withStroke(
                    linewidth=self.legend_fontoutline, foreground="w"
                )
            ]
        else:
            path_effect = None
        for name, pos in centroids.items():
            ax.text(
                pos[0],
                pos[1],
                name,
                weight=self.legend_fontweight,
                verticalalignment="center",
                horizontalalignment="center",
                fontsize=self.legend_fontsize,
                path_effects=path_effect,
            )

        all_pos = np.zeros((len(categories), 2))
        for iname, name in enumerate(categories):
            all_pos[iname] = centroids.get(name, [np.nan, np.nan])
        if self.legend_loc == "on data export":
            filename = settings.writedir / "pos.csv"
            logg.warning(f"exporting label positions to {filename}")
            settings.writedir.mkdir(parents=True, exist_ok=True)
            np.savetxt(filename, all_pos, delimiter=",")

    def _remove_frames(self, axs: Sequence[Axes]) -> None:
        """Remove frames and axis labels if requested (only for embeddings)."""
        frameon = mpl_settings.FRAMEON if self.frameon is None else self.frameon
        if not frameon and self.x is None and self.y is None:
            for ax_ in axs:
                ax_.set_xlabel("")
                ax_.set_ylabel("")
                ax_.set_frame_on(False)


_COMPONENT_NAMES = {
    "diffmap": "DC",
    "tsne": "tSNE",
    "umap": "UMAP",
    "pca": "PC",
    "trimap": "TriMap",
}


def _component_name(basis: str | None) -> str | None:
    """Get the axis label prefix for components of `basis`."""
    if basis is None:
        return None
    if basis in _COMPONENT_NAMES:
        return _COMPONENT_NAMES[basis]
    if "draw_graph" in basis:
        return basis.replace("draw_graph_", "").upper()
    return basis


def _add_centroid(
    centroids: dict[str, np.ndarray], name: str, xy: np.ndarray, mask: np.ndarray
) -> None:
    xy_mask = xy[mask]
    if xy_mask.shape[0] == 0:
        return
    median = np.median(xy_mask, axis=0)
    i = np.argmin(np.sum(np.abs(xy_mask - median), axis=1))
    centroids[name] = xy_mask[i]


def ranking(  # noqa: PLR0913
    adata: AnnData,
    attr: Literal["var", "obs", "uns", "varm", "obsm"],
    keys: str | Sequence[str],
    *,
    dictionary: str | None = None,
    indices: Sequence[int] | None = None,
    labels: str | Sequence[str] | None = None,
    color: ColorLike = "black",
    n_points: int = 30,
    log: bool = False,
    include_lowest: bool = False,
    show: bool | None = None,
) -> gridspec.GridSpec | None:
    """Plot rankings.

    See, for example, how this is used in pl.pca_loadings.

    Parameters
    ----------
    adata
        The data.
    attr
        The attribute of AnnData that contains the score.
    keys
        The scores to look up an array from the attribute of adata.

    Returns
    -------
    Returns matplotlib gridspec with access to the axes.

    Examples
    --------
    Show the genes with the highest loading on the first three principal components.
    PCA in :func:`~scanpy.datasets.pbmc68k_reduced` was computed on highly-variable
    genes only, so we subset to those genes before ranking.

    ..  exec-jupyter::

        import scanpy as sc
        sc.settings.preset = sc.Preset.ScanpyV1
        adata = sc.datasets.pbmc68k_reduced()
        adata_hv = adata[:, adata.var["highly_variable"]].copy()
        sc.pl.ranking(adata_hv, attr="varm", keys="PCs", indices=[0, 1, 2])

    Include the lowest-loading genes alongside the highest.

    ..  exec-jupyter::

        sc.pl.ranking(adata_hv, attr="varm", keys="PCs", indices=[0, 1, 2], include_lowest=True)

    """
    scores, keys, n_panels = _ranking_scores(
        adata, attr, keys, dictionary=dictionary, indices=indices, log=log
    )
    labels = _ranking_labels(adata, attr, labels, n_labels=scores.shape[0])
    gs, n_cols = _ranking_grid(n_panels)
    for iscore, score in enumerate(scores.T):
        plt.subplot(gs[iscore])
        _plot_ranking_panel(
            score,
            labels,
            title=keys[iscore].replace("_", " "),
            show_xlabel=n_panels <= 5 or iscore > n_cols,
            color=color,
            n_points=n_points,
            include_lowest=include_lowest,
        )
    show = settings.autoshow if show is None else show
    if show:
        return None
    return gs


def _ranking_scores(
    adata: AnnData,
    attr: Literal["var", "obs", "uns", "varm", "obsm"],
    keys: str | Sequence[str],
    *,
    dictionary: str | None,
    indices: Sequence[int] | None,
    log: bool,
) -> tuple[np.ndarray, Sequence[str], int]:
    """Get the score matrix (one column per panel), the panel keys, and the number of panels."""
    if isinstance(keys, str) and indices is not None:
        scores = getattr(adata, attr)[keys][:, indices]
        keys = [f"{keys[:-1]}{i + 1}" for i in indices]
    elif dictionary is None:
        scores = getattr(adata, attr)[keys]
    else:
        scores = getattr(adata, attr)[dictionary][keys]
    n_panels = len(keys) if isinstance(keys, list) else 1
    if n_panels == 1:
        scores, keys = scores[:, None], [keys]
    if log:
        scores = np.log(scores)
    return scores, keys, n_panels


def _ranking_labels(
    adata: AnnData,
    attr: Literal["var", "obs", "uns", "varm", "obsm"],
    labels: str | Sequence[str] | None,
    *,
    n_labels: int,
) -> Sequence[str]:
    """Get one label per score (row): given, numbered from a prefix, or default."""
    if labels is None:
        labels = (
            adata.var_names
            if attr in {"var", "varm"}
            else np.arange(n_labels).astype(str)
        )
    if isinstance(labels, str):
        labels = [labels + str(i + 1) for i in range(n_labels)]
    return labels


def _ranking_grid(n_panels: int) -> tuple[gridspec.GridSpec, int]:
    """Create a figure with a grid of up to 5 panels per row, max. 2 rows."""
    if n_panels <= 5:
        n_rows, n_cols = 1, n_panels
    else:
        n_rows, n_cols = 2, int(n_panels / 2 + 0.5)
    _ = plt.figure(
        figsize=(
            n_cols * rcParams["figure.figsize"][0],
            n_rows * rcParams["figure.figsize"][1],
        )
    )
    left, bottom = 0.2 / n_cols, 0.13 / n_rows
    gs = gridspec.GridSpec(
        wspace=0.2,
        nrows=n_rows,
        ncols=n_cols,
        left=left,
        bottom=bottom,
        right=1 - (n_cols - 1) * left - 0.01 / n_cols,
        top=1 - (n_rows - 1) * bottom - 0.1 / n_rows,
    )
    return gs, n_cols


def _plot_ranking_panel(
    score: np.ndarray,
    labels: Sequence[str],
    *,
    title: str,
    show_xlabel: bool,
    color: ColorLike,
    n_points: int,
    include_lowest: bool,
) -> None:
    """Plot one panel with the labels of the top (and optionally bottom) ranked scores."""
    order_scores = np.argsort(score)[::-1]
    if not include_lowest:
        indices = order_scores[: n_points + 1]
    else:
        indices = order_scores[: n_points // 2]
        neg_indices = order_scores[-(n_points - (n_points // 2)) :]
    txt_args = dict(
        color=color,
        rotation="vertical",
        verticalalignment="bottom",
        horizontalalignment="center",
        fontsize=8,
    )
    for ig, g in enumerate(indices):
        plt.text(ig, score[g], labels[g], **txt_args)
    if include_lowest:
        score_mid = (score[g] + score[neg_indices[0]]) / 2
        if (len(indices) + len(neg_indices)) < len(order_scores):
            plt.text(len(indices), score_mid, "⋮", **txt_args)
            for ig, g in enumerate(neg_indices):
                plt.text(ig + len(indices) + 2, score[g], labels[g], **txt_args)
        else:
            for ig, g in enumerate(neg_indices):
                plt.text(ig + len(indices), score[g], labels[g], **txt_args)
        plt.xticks([])
    plt.title(title)
    if show_xlabel:
        plt.xlabel("ranking")
    plt.xlim(-0.9, n_points + 0.9 + (1 if include_lowest else 0))
    score_min, score_max = (
        np.min(score[neg_indices if include_lowest else indices]),
        np.max(score[indices]),
    )
    plt.ylim(
        (0.95 if score_min > 0 else 1.05) * score_min,
        (1.05 if score_max > 0 else 0.95) * score_max,
    )


@_doc_params(show_save_ax=doc_show_save_ax)
def violin(  # noqa: PLR0913
    adata: AnnData,
    keys: str | Sequence[str],
    groupby: str | None = None,
    *,
    log: bool = False,
    use_raw: bool | None = None,
    stripplot: bool = True,
    jitter: float | bool = True,
    size: int = 1,
    layer: str | None = None,
    density_norm: DensityNorm = "width",
    order: Sequence[str] | None = None,
    multi_panel: bool = False,
    ncols: int | None = None,
    xlabel: str = "",
    ylabel: str | Sequence[str] | None = None,
    rotation: float | None = None,
    show: bool | None = None,
    ax: Axes | None = None,
    # deprecated
    save: bool | str | None = None,
    scale: DensityNorm | Default = Default("density_norm"),
    **kwds,
) -> Axes | FacetGrid | None:
    """Violin plot.

    Wraps :func:`seaborn.violinplot` for :class:`~anndata.AnnData`.

    Parameters
    ----------
    adata
        Annotated data matrix.
    keys
        Keys for accessing variables of `.var_names` or fields of `.obs`.
    groupby
        The key of the observation grouping to consider.
    log
        Plot on logarithmic axis.
    use_raw
        Whether to use `raw` attribute of `adata`. Defaults to `True` if `.raw` is present.
    stripplot
        Add a stripplot on top of the violin plot.
        See :func:`~seaborn.stripplot`.
    jitter
        Add jitter to the stripplot (only when stripplot is True)
        See :func:`~seaborn.stripplot`.
    size
        Size of the jitter points.
    layer
        Name of the AnnData object layer that wants to be plotted. By
        default adata.raw.X is plotted. If `use_raw=False` is set,
        then `adata.X` is plotted. If `layer` is set to a valid layer name,
        then the layer is plotted. `layer` takes precedence over `use_raw`.
    density_norm
        The method used to scale the width of each violin.
        If 'width' (the default), each violin will have the same width.
        If 'area', each violin will have the same area.
        If 'count', a violin’s width corresponds to the number of observations.
    order
        Order in which to show the categories.
    multi_panel
        Display keys in multiple panels also when `groupby is not None`.
    ncols
        Number of panels per row. If ``None`` (default), all panels are placed
        in a single row (the original layout). If set to an integer, panels
        wrap into a grid with this many columns. Effective in the
        ``multi_panel=True`` path (no ``groupby``) and in the multi-key
        ``groupby`` path; ignored when only a single panel would be produced.
    xlabel
        Label of the x axis. Defaults to `groupby` if `rotation` is `None`,
        otherwise, no label is shown.
    ylabel
        Label of the y axis. If `None` and `groupby` is `None`, defaults
        to `'value'`. If `None` and `groubpy` is not `None`, defaults to `keys`.
    rotation
        Rotation of xtick labels.
    {show_save_ax}
    **kwds
        Are passed to :func:`~seaborn.violinplot`.

    Returns
    -------
    A :class:`~matplotlib.axes.Axes` object if `ax` is `None` else `None`.

    Examples
    --------

    ..  exec-jupyter::

        import scanpy as sc
        sc.settings.preset = sc.Preset.ScanpyV1
        adata = sc.datasets.pbmc68k_reduced()
        sc.pl.violin(adata, keys='S_score')

    Plot by category. Rotate x-axis labels so that they do not overlap.

    ..  exec-jupyter::

        sc.pl.violin(adata, keys='S_score', groupby='bulk_labels', rotation=90)

    Set order of categories to be plotted or select specific categories to be plotted.

    ..  exec-jupyter::

        groupby_order = ['CD34+', 'CD19+ B']
        sc.pl.violin(adata, keys='S_score', groupby='bulk_labels', rotation=90,
            order=groupby_order)

    Plot multiple keys.

    ..  exec-jupyter::

        sc.pl.violin(adata, keys=['S_score', 'G2M_score'], groupby='bulk_labels',
            rotation=90)

    For large datasets consider omitting the overlaid scatter plot.

    ..  exec-jupyter::

        sc.pl.violin(adata, keys='S_score', stripplot=False)

    Wrap multiple keys into a 2-column grid.

    ..  exec-jupyter::

        sc.pl.violin(adata, keys=['S_score', 'G2M_score', 'n_counts'],
            multi_panel=True, ncols=2)

    .. currentmodule:: scanpy

    See Also
    --------
    pl.stacked_violin

    """
    sanitize_anndata(adata)
    use_raw = check_use_raw(adata, use_raw)
    if isinstance(keys, str):
        keys = [keys]
    keys = list(OrderedDict.fromkeys(keys))  # remove duplicates, preserving the order
    density_norm = _deprecated_scale(density_norm, scale, default="width")
    del scale

    ret = _ViolinPlot(
        adata=adata,
        keys=keys,
        groupby=groupby,
        log=log,
        use_raw=use_raw,
        stripplot=stripplot,
        jitter=jitter,
        size=size,
        layer=layer,
        density_norm=density_norm,
        order=order,
        ncols=ncols,
        xlabel=xlabel,
        ylabel=ylabel,
        rotation=rotation,
        ax=ax,
        kwds=kwds,
    ).plot(multi_panel=multi_panel)
    show = settings.autoshow if show is None else show
    _utils.savefig_or_show("violin", show=show, save=save)
    if show:
        return None
    return ret


@dataclass(kw_only=True)
class _ViolinPlot:
    """Violin plot, see :func:`violin`."""

    adata: AnnData
    keys: list[str]
    groupby: str | None
    log: bool
    use_raw: bool
    stripplot: bool
    jitter: float | bool
    size: int
    layer: str | None
    density_norm: DensityNorm
    order: Sequence[str] | None
    ncols: int | None
    xlabel: str
    ylabel: str | Sequence[str] | None
    rotation: float | None
    ax: Axes | None
    kwds: dict[str, object]

    obs_tidy: pd.DataFrame = field(init=False)
    """Data frame to plot."""
    x: str = field(init=False)
    """Column of `obs_tidy` to use for the x axis."""
    ys: Sequence[str] = field(init=False)
    """Columns of `obs_tidy` to use for the y axis, one per panel."""
    strip_kw: dict[str, object] = field(init=False)
    """Keyword arguments for :func:`seaborn.stripplot`."""

    def plot(self, *, multi_panel: bool) -> Axes | list[Axes] | FacetGrid:
        ylabels = self._ylabels()
        user_hue = self.kwds.get("hue")
        self.obs_tidy, self.x, self.ys = self._get_obs_tidy()
        self.strip_kw = self._strip_kw(user_hue)

        if multi_panel and self.groupby is None and len(self.ys) == 1:
            # This is a quick and dirty way for adapting scales across several
            # keys if groupby is None.
            return self._plot_multi_panel()

        axs = self._plot_panels(ylabels)
        return axs[0] if len(axs) == 1 else axs

    def _ylabels(self) -> Sequence[str | None]:
        """Expand and validate y-labels: one per key if `groupby` is given, else one."""
        ylabel = self.ylabel
        if isinstance(ylabel, str | NoneType):
            ylabel = [ylabel] * (1 if self.groupby is None else len(self.keys))
        if self.groupby is None:
            if len(ylabel) != 1:
                msg = f"Expected number of y-labels to be `1`, found `{len(ylabel)}`."
                raise ValueError(msg)
        elif len(ylabel) != len(self.keys):
            msg = (
                f"Expected number of y-labels to be `{len(self.keys)}`, "
                f"found `{len(ylabel)}`."
            )
            raise ValueError(msg)
        return ylabel

    def _get_obs_tidy(self) -> tuple[pd.DataFrame, str, Sequence[str]]:
        """Get data frame to plot, and the column names for x and y.

        Also sets the default palette for `groupby` in `kwds`.
        """
        adata, keys, groupby = self.adata, self.keys, self.groupby
        user_hue = self.kwds.get("hue")
        with own_deprecations():  # `anndata.acc` is optional, so no `use`
            obs_df = get.obs_df(
                adata,
                keys=list(
                    dict.fromkeys(
                        k for k in [groupby, *keys, user_hue] if k is not None
                    )
                ),
                layer=self.layer,
                use_raw=self.use_raw,
            )
        if groupby is None:
            obs_tidy = pd.melt(
                obs_df, value_vars=keys, id_vars=[user_hue] if user_hue else None
            )
            return obs_tidy, "variable", ["value"]

        hue_key = self.kwds["hue"] = user_hue or groupby
        if hue_key == groupby:
            # hue == x, seaborn wrongly detects need for dodging with pandas 3
            self.kwds.setdefault("dodge", False)
        if self.kwds.get("palette") is None:
            if not isinstance(adata.obs[groupby].dtype, CategoricalDtype):
                msg = (
                    f"The column `adata.obs[{groupby!r}]` needs to be categorical, "
                    f"but is of dtype {adata.obs[groupby].dtype}."
                )
                raise ValueError(msg)
            # A user-supplied non-categorical hue is left to seaborn's own
            # palette handling (e.g. a continuous colormap).
            if isinstance(adata.obs[hue_key].dtype, CategoricalDtype):
                _utils.add_colors_for_categorical_sample_annotation(adata, hue_key)
                self.kwds["palette"] = dict(
                    zip(
                        obs_df[hue_key].cat.categories,
                        adata.uns[f"{hue_key}_colors"],
                        strict=True,
                    )
                )
        return obs_df, groupby, keys

    def _strip_kw(self, user_hue: str | None) -> dict[str, object]:
        """Keyword arguments for :func:`seaborn.stripplot` matching the violins’ hue."""
        if user_hue is None or user_hue == self.groupby:
            return dict(color="black")
        # When the user colors violins by a second grouping, dodge the
        # strip points the same way so they land on their violins.
        hue_col = self.obs_tidy[user_hue]
        levels = (
            hue_col.cat.categories
            if isinstance(hue_col.dtype, CategoricalDtype)
            else hue_col.unique()
        )
        # `color` + `hue` would make a gradient, so map every level to black
        return dict(
            hue=user_hue,
            dodge=True,
            legend=False,
            palette=dict.fromkeys(levels, "black"),
        )

    def _plot_multi_panel(self) -> FacetGrid:
        """Plot one violin per key in a FacetGrid with independent y scales."""
        import seaborn as sns  # Slow import, only import if called

        y = self.ys[0]
        self.kwds.setdefault("inner")
        g: sns.axisgrid.FacetGrid = sns.catplot(
            y=y,
            data=self.obs_tidy,
            kind="violin",
            density_norm=self.density_norm,
            col=self.x,
            col_order=self.keys,
            col_wrap=self.ncols,
            sharey=False,
            cut=0,
            **self.kwds,
        )

        if self.stripplot:
            grouped_df = self.obs_tidy.groupby(self.x, observed=True)
            for key in self.keys:
                sns.stripplot(
                    y=y,
                    data=grouped_df.get_group(key),
                    jitter=self.jitter,
                    size=self.size,
                    ax=g.axes_dict[key],
                    **self.strip_kw,
                )
        if self.log:
            g.set(yscale="log")
        g.set_titles(col_template="{col_name}").set_xlabels("")
        if self.rotation is not None:
            for ax_base in g.axes_dict.values():
                ax_base.tick_params(axis="x", labelrotation=self.rotation)
        return g

    def _plot_panels(self, ylabels: Sequence[str | None]) -> list[Axes]:
        """Plot one panel per y column (just one if `groupby` is not given)."""
        import seaborn as sns  # Slow import, only import if called

        # set by default the violin plot cut=0 to limit the extend
        # of the violin plot (see stacked_violin code) for more info.
        self.kwds.setdefault("cut", 0)
        self.kwds.setdefault("inner")

        xlabel = self.xlabel
        axs = self._make_axes()
        for ax_base, y, ylab in zip(axs, self.ys, ylabels, strict=True):
            sns.violinplot(
                x=self.x,
                y=y,
                data=self.obs_tidy,
                order=self.order,
                orient="vertical",
                density_norm=self.density_norm,
                ax=ax_base,
                **self.kwds,
            )
            if self.stripplot:
                sns.stripplot(
                    x=self.x,
                    y=y,
                    data=self.obs_tidy,
                    order=self.order,
                    jitter=self.jitter,
                    size=self.size,
                    ax=ax_base,
                    **self.strip_kw,
                )
            if xlabel == "" and self.groupby is not None and self.rotation is None:
                xlabel = self.groupby.replace("_", " ")
            ax_base.set_xlabel(xlabel)
            if ylab is not None:
                ax_base.set_ylabel(ylab)
            if self.log:
                ax_base.set_yscale("log")
            if self.rotation is not None:
                ax_base.tick_params(axis="x", labelrotation=self.rotation)
        return axs

    def _make_axes(self) -> list[Axes]:
        """Create one axis per panel, or use the given `ax`."""
        if self.ax is not None:
            if self.ncols is not None:
                msg = "`ncols` cannot be combined with a pre-supplied `ax`."
                raise ValueError(msg)
            return [self.ax]
        panels = ["x"] if self.groupby is None else self.keys
        if self.ncols is not None:
            # Lazy import to avoid the _tools/__init__.py ↔ _anndata.py cycle.
            from ._tools.scatterplots import _panel_grid

            fig, gs = _panel_grid(
                hspace=0.25,
                wspace=0.1,
                ncols=self.ncols,
                num_panels=len(panels),
            )
            return [fig.add_subplot(gs[i]) for i in range(len(panels))]
        axs, _, _, _ = setup_axes(
            self.ax,
            panels=panels,
            show_ticks=True,
            right_margin=0.3,
        )
        return axs


@_doc_params(show_save_ax=doc_show_save_ax)
def clustermap(
    adata: AnnData,
    obs_keys: str | None = None,
    *,
    use_raw: bool | None = None,
    show: bool | None = None,
    save: bool | str | None = None,  # deprecated
    **kwds,
) -> ClusterGrid | None:
    """Hierarchically-clustered heatmap.

    Wraps :func:`seaborn.clustermap` for :class:`~anndata.AnnData`.

    Parameters
    ----------
    adata
        Annotated data matrix.
    obs_keys
        Categorical annotation to plot with a different color map.
        Currently, only a single key is supported.
    use_raw
        Whether to use `raw` attribute of `adata`. Defaults to `True` if `.raw` is present.
    {show_save_ax}
    **kwds
        Keyword arguments passed to :func:`~seaborn.clustermap`.

    Returns
    -------
    If `show` is `False`, a :class:`~seaborn.matrix.ClusterGrid` object
    (see :func:`~seaborn.clustermap`).

    Examples
    --------

    ..  exec-jupyter::

        import scanpy as sc
        with sc.settings.override(preset=sc.Preset.ScanpyV2Preview):  # unique obs names
            adata = sc.datasets.krumsiek11()
        sc.pl.clustermap(adata)

    ..  exec-jupyter::

        sc.pl.clustermap(adata, obs_keys='cell_type')

    """
    import seaborn as sns  # Slow import, only import if called

    if not isinstance(obs_keys, str | NoneType):
        msg = "Currently, only a single key is supported."
        raise ValueError(msg)
    sanitize_anndata(adata)
    use_raw = check_use_raw(adata, use_raw)
    x = adata.raw.X if use_raw else adata.X
    if isinstance(x, CSBase):
        x = x.toarray()
    df = pd.DataFrame(x, index=adata.obs_names, columns=adata.var_names)
    if obs_keys is not None:
        row_colors = adata.obs[obs_keys]
        _utils.add_colors_for_categorical_sample_annotation(adata, obs_keys)
        # do this more efficiently... just a quick solution
        lut = dict(
            zip(row_colors.cat.categories, adata.uns[f"{obs_keys}_colors"], strict=True)
        )
        row_colors = adata.obs[obs_keys].map(lut)
        g = sns.clustermap(df, row_colors=row_colors.values, **kwds)
    else:
        g = sns.clustermap(df, **kwds)
    show = settings.autoshow if show is None else show
    _utils.savefig_or_show("clustermap", show=show, save=save)
    if show:
        plt.show()
        return None
    return g


@_doc_params(
    vminmax=doc_vboundnorm,
    show_save_ax=doc_show_save_ax,
    common_plot_args=doc_common_plot_args,
)
def heatmap(  # noqa: PLR0913
    adata: AnnData,
    var_names: _VarNames | Mapping[str, _VarNames],
    groupby: str | Sequence[str],
    *,
    use_raw: bool | None = None,
    log: bool = False,
    num_categories: int = 7,
    dendrogram: bool | str = False,
    gene_symbols: str | None = None,
    var_group_positions: Sequence[tuple[int, int]] | None = None,
    var_group_labels: Sequence[str] | None = None,
    var_group_rotation: float | None = None,
    layer: str | None = None,
    standard_scale: Literal["var", "obs"] | None = None,
    swap_axes: bool = False,
    show_gene_labels: bool | None = None,
    show: bool | None = None,
    save: str | bool | None = None,
    figsize: tuple[float, float] | None = None,
    vmin: float | None = None,
    vmax: float | None = None,
    vcenter: float | None = None,
    norm: Normalize | None = None,
    **kwds,
) -> dict[str, Axes] | None:
    """Heatmap of the expression values of genes.

    If `groupby` is given, the heatmap is ordered by the respective group. For
    example, a list of marker genes can be plotted, ordered by clustering. If
    the `groupby` observation annotation is not categorical the observation
    annotation is turned into a categorical by binning the data into the number
    specified in `num_categories`.

    Parameters
    ----------
    {common_plot_args}
    standard_scale
        Whether or not to standardize that dimension between 0 and 1, meaning for each variable or observation,
        subtract the minimum and divide each by its maximum.
    swap_axes
         By default, the x axis contains `var_names` (e.g. genes) and the y axis the `groupby`
         categories (if any). By setting `swap_axes` then x are the `groupby` categories and y the `var_names`.
    show_gene_labels
         By default gene labels are shown when there are 50 or less genes. Otherwise the labels are removed.
    {show_save_ax}
    {vminmax}
    **kwds
        Are passed to :func:`matplotlib.pyplot.imshow`.

    Returns
    -------
    Dict of :class:`~matplotlib.axes.Axes`

    Examples
    --------
    ..  exec-jupyter::

        import scanpy as sc
        sc.settings.preset = sc.Preset.ScanpyV1
        adata = sc.datasets.pbmc68k_reduced()
        markers = ['C1QA', 'PSAP', 'CD79A', 'CD79B', 'CST3', 'LYZ']
        sc.pl.heatmap(adata, markers, groupby='bulk_labels', swap_axes=True)

    .. currentmodule:: scanpy

    See Also
    --------
    pl.rank_genes_groups_heatmap
    tl.rank_genes_groups

    """
    var_names, var_groups = _check_var_names_type(
        var_names, var_group_labels, var_group_positions
    )
    del var_group_labels, var_group_positions

    categories, obs_tidy = _prepare_dataframe(
        adata,
        var_names,
        groupby,
        use_raw=use_raw,
        log=log,
        num_categories=num_categories,
        gene_symbols=gene_symbols,
        layer=layer,
    )

    return_ax_dict = _HeatmapPlot(
        adata=adata,
        groupby=groupby,
        obs_tidy=obs_tidy,
        categories=categories,
        var_names=var_names,
        var_groups=var_groups,
        var_group_rotation=var_group_rotation,
        standard_scale=standard_scale,
        dendrogram=dendrogram,
        show_gene_labels=show_gene_labels,
        figsize=figsize,
        vmin=vmin,
        vmax=vmax,
        vcenter=vcenter,
        norm=norm,
        kwds=kwds,
    ).plot(swap_axes=swap_axes)

    _utils.savefig_or_show("heatmap", show=show, save=save)
    show = settings.autoshow if show is None else show
    if show:
        return None
    return return_ax_dict


@dataclass(kw_only=True)
class _HeatmapPlot:
    """Heatmap, see :func:`heatmap`."""

    adata: AnnData
    groupby: str | Sequence[str]
    obs_tidy: pd.DataFrame
    """Categories (index) × `var_names` (columns)."""
    categories: Sequence[str]
    var_names: Sequence[str]
    var_groups: VarGroups | None
    var_group_rotation: float | None
    standard_scale: Literal["var", "obs"] | None
    dendrogram: bool | str
    show_gene_labels: bool | None
    figsize: tuple[float, float] | None
    vmin: float | None
    vmax: float | None
    vcenter: float | None
    norm: Normalize | None
    kwds: dict[str, object]

    var_groups_subset_of_groupby: bool = field(init=False)
    categorical: bool = field(init=False)
    groupby_colors: Sequence[ColorLike] | None = field(init=False)

    def plot(self, *, swap_axes: bool) -> dict[str, Axes]:
        self._prepare()
        if swap_axes:
            return self._plot_swapped()
        return self._plot()

    def _prepare(self) -> None:
        """Scale, reorder by dendrogram if requested, and sort by category."""
        # check if var_group_labels are a subset of categories:
        self.var_groups_subset_of_groupby = self.var_groups is not None and set(
            self.var_groups.labels
        ).issubset(self.categories)

        self.obs_tidy = _standard_scale(self.obs_tidy, self.standard_scale)

        self.categorical = self.groupby is not None and len(self.categories) > 1
        if self.categorical:
            self.groupby_colors = self._get_groupby_colors()
        else:
            # dendrogram can only be computed  between groupby categories
            self.dendrogram = False
            self.groupby_colors = None

        if self.dendrogram:
            self._reorder_by_dendrogram()
        if self.show_gene_labels is None:
            self.show_gene_labels = self._default_show_gene_labels()
        if self.categorical:
            self.obs_tidy = self.obs_tidy.sort_index()

        self.norm = check_colornorm(self.vmin, self.vmax, self.vcenter, self.norm)

    def _get_groupby_colors(self) -> Sequence[ColorLike] | None:
        """Get saved category colors, or `None` if they are assigned on the fly."""
        adata, groupby = self.adata, self.groupby
        if isinstance(groupby, str) and isinstance(
            adata.obs[groupby].dtype, CategoricalDtype
        ):
            # saved category colors only work when groupby is valid adata.obs
            # categorical column. When groupby is a numerical column
            # or when groupby is a list of columns the colors are assigned on the fly,
            # which may create inconsistencies in multiple runs that require sorting
            # of the categories (eg. when dendrogram is plotted).
            if f"{groupby}_colors" not in adata.uns:
                # if colors are not found, assign a new palette
                # and save it using the same code for embeddings
                from ._tools.scatterplots import _get_palette

                _get_palette(adata, groupby)
            return adata.uns[f"{groupby}_colors"]
        # this case happen when adata.obs[groupby] is numeric
        # the values are converted into a category on the fly
        return None

    def _reorder_by_dendrogram(self) -> None:
        dendro_data = _reorder_categories_after_dendrogram(
            self.adata,
            self.groupby,
            dendrogram_key=_dk(self.dendrogram),
            var_names=self.var_names,
            var_groups=self.var_groups,
            categories=self.categories,
        )

        self.var_groups = dendro_data["var_groups"]
        self.obs_tidy, self.var_names = _reorder_obs_tidy(
            self.obs_tidy, self.var_names, self.categories, dendro_data
        )

        # reorder groupby colors
        if self.groupby_colors is not None:
            self.groupby_colors = [
                self.groupby_colors[x] for x in dendro_data["categories_idx_ordered"]
            ]

    def _default_show_gene_labels(self) -> bool:
        if len(self.var_names) <= 50:
            return True
        logg.warning(
            "Gene labels are not shown when more than 50 genes are visualized. "
            "To show gene labels set `show_gene_labels=True`"
        )
        return False

    def _plot(self) -> dict[str, Axes]:
        """Plot heatmap with `var_names` on the x axis."""
        # define a layout of 2 rows x 4 columns
        # first row is for 'brackets' (if no brackets needed, the height of this row
        # is zero) second row is for main content. This second row is divided into
        # three axes:
        #   first ax is for the categories defined by `groupby`
        #   second ax is for the heatmap
        #   third ax is for the dendrogram
        #   fourth ax is for colorbar

        colorbar_width = 0.2
        dendro_width = 1 if self.dendrogram else 0
        groupby_width = 0.2 if self.categorical else 0
        if self.figsize is None:
            height = 6
            heatmap_width = len(self.var_names) * 0.3 if self.show_gene_labels else 8
            width = heatmap_width + dendro_width + groupby_width
        else:
            width, height = self.figsize
            heatmap_width = width - (dendro_width + groupby_width)

        # add some space in case 'brackets' want to be plotted on top of the image
        height_ratios = (0 if self.var_groups is None else 0.15, height)
        width_ratios = (
            groupby_width,
            heatmap_width,
            dendro_width,
            colorbar_width,
        )

        fig = plt.figure(figsize=(width, height))
        axs = gridspec.GridSpec(
            nrows=2,
            ncols=4,
            width_ratios=width_ratios,
            wspace=0.15 / width,
            hspace=0.13 / height,
            height_ratios=height_ratios,
        )

        heatmap_ax = fig.add_subplot(axs[1, 1])
        return_ax_dict = {"heatmap_ax": heatmap_ax}
        self.kwds.setdefault("interpolation", "nearest")
        im = heatmap_ax.imshow(
            self.obs_tidy.values, aspect="auto", norm=self.norm, **self.kwds
        )

        heatmap_ax.set_ylim(self.obs_tidy.shape[0] - 0.5, -0.5)
        heatmap_ax.set_xlim(-0.5, self.obs_tidy.shape[1] - 0.5)
        heatmap_ax.tick_params(axis="y", left=False, labelleft=False)
        heatmap_ax.set_ylabel("")
        heatmap_ax.grid(visible=False)

        if self.show_gene_labels:
            heatmap_ax.tick_params(axis="x", labelsize="small")
            heatmap_ax.set_xticks(np.arange(len(self.var_names)))
            heatmap_ax.set_xticklabels(self.var_names, rotation=90)
        else:
            heatmap_ax.tick_params(axis="x", labelbottom=False, bottom=False)
        # plot colorbar
        _plot_colorbar(im, fig, axs[1, 3])

        if self.categorical:
            groupby_ax = fig.add_subplot(axs[1, 0])
            return_ax_dict["groupby_ax"] = groupby_ax
            _label2code, ticks, _labels, _groupby_cmap, _norm = (
                _plot_categories_as_colorblocks(
                    groupby_ax,
                    self.obs_tidy,
                    colors=self.groupby_colors,
                    orientation="left",
                )
            )
            # add lines to main heatmap
            heatmap_ax.hlines(
                self._category_line_positions(),
                -0.5,
                len(self.var_names) - 0.5,
                lw=1,
                color="black",
                zorder=10,
                clip_on=False,
            )

        if self.dendrogram:
            dendro_ax = fig.add_subplot(axs[1, 2], sharey=heatmap_ax)
            return_ax_dict["dendrogram_ax"] = dendro_ax
            _plot_dendrogram(
                dendro_ax,
                self.adata,
                self.groupby,
                dendrogram_key=_dk(self.dendrogram),
                ticks=ticks,
            )

        # plot group legends on top of heatmap_ax (if given)
        if self.var_groups is not None:
            gene_groups_ax = fig.add_subplot(axs[0, 1], sharex=heatmap_ax)
            return_ax_dict["gene_groups_ax"] = gene_groups_ax
            _plot_var_groups_brackets(
                gene_groups_ax,
                var_groups=self.var_groups,
                rotation=self.var_group_rotation,
                left_adjustment=-0.3,
                right_adjustment=0.3,
            )
        return return_ax_dict

    def _plot_swapped(self) -> dict[str, Axes]:
        """Plot heatmap with `var_names` on the y axis."""
        # define a layout of 3 rows x 3 columns
        # The first row is for the dendrogram (if not dendrogram height is zero)
        # second row is for main content. This col is divided into three axes:
        #   first ax is for the heatmap
        #   second ax is for 'brackets' if any (othwerise width is zero)
        #   third ax is for colorbar

        colorbar_width = 0.2
        dendro_height = 0.8 if self.dendrogram else 0
        groupby_height = 0.13 if self.categorical else 0
        if self.figsize is None:
            heatmap_height = len(self.var_names) * 0.18 if self.show_gene_labels else 4
            width = 10
            height = heatmap_height + dendro_height + groupby_height
        else:
            width, height = self.figsize
            heatmap_height = height - (dendro_height + groupby_height)

        height_ratios = (dendro_height, heatmap_height, groupby_height)
        # add some space in case 'brackets' want to be plotted on top of the image
        width_ratios = (
            width,
            0 if self.var_groups is None else 0.14,
            colorbar_width,
        )

        fig = plt.figure(figsize=(width, height))
        axs = gridspec.GridSpec(
            nrows=3,
            ncols=3,
            wspace=0.25 / width,
            hspace=0.3 / height,
            width_ratios=width_ratios,
            height_ratios=height_ratios,
        )

        # plot heatmap
        heatmap_ax = fig.add_subplot(axs[1, 0])
        return_ax_dict = {"heatmap_ax": heatmap_ax}

        self.kwds.setdefault("interpolation", "nearest")
        im = heatmap_ax.imshow(
            self.obs_tidy.T.values, aspect="auto", norm=self.norm, **self.kwds
        )
        heatmap_ax.set_xlim(0 - 0.5, self.obs_tidy.shape[0] - 0.5)
        heatmap_ax.set_ylim(self.obs_tidy.shape[1] - 0.5, -0.5)
        heatmap_ax.tick_params(axis="x", bottom=False, labelbottom=False)
        heatmap_ax.set_xlabel("")
        heatmap_ax.grid(visible=False)
        if self.show_gene_labels:
            heatmap_ax.tick_params(axis="y", labelsize="small", length=1)
            heatmap_ax.set_yticks(np.arange(len(self.var_names)))
            heatmap_ax.set_yticklabels(self.var_names, rotation=0)
        else:
            heatmap_ax.tick_params(axis="y", labelleft=False, left=False)

        if self.categorical:
            groupby_ax = fig.add_subplot(axs[2, 0])
            return_ax_dict["groupby_ax"] = groupby_ax
            label2code, ticks, _labels, groupby_cmap, norm = (
                _plot_categories_as_colorblocks(
                    groupby_ax,
                    self.obs_tidy,
                    colors=self.groupby_colors,
                    orientation="bottom",
                )
            )
            # add lines to main heatmap
            heatmap_ax.vlines(
                self._category_line_positions(),
                -0.5,
                len(self.var_names) - 0.5,
                lw=1,
                color="black",
                zorder=10,
                clip_on=False,
            )

        if self.dendrogram:
            dendro_ax = fig.add_subplot(axs[0, 0], sharex=heatmap_ax)
            return_ax_dict["dendrogram_ax"] = dendro_ax
            _plot_dendrogram(
                dendro_ax,
                self.adata,
                self.groupby,
                dendrogram_key=_dk(self.dendrogram),
                ticks=ticks,
                orientation="top",
            )

        # plot group legends next to the heatmap_ax (if given)
        if self.var_groups is not None:
            gene_groups_ax = fig.add_subplot(axs[1, 1])
            return_ax_dict["gene_groups_ax"] = gene_groups_ax
            arr = []
            for idx, (label, pos) in enumerate(zip(*self.var_groups, strict=True)):
                label_code = (
                    label2code[label] if self.var_groups_subset_of_groupby else idx
                )
                arr += [label_code] * (pos[1] + 1 - pos[0])
            gene_groups_ax.imshow(
                np.array([arr]).T, aspect="auto", cmap=groupby_cmap, norm=norm
            )
            gene_groups_ax.axis("off")

        # plot colorbar
        _plot_colorbar(im, fig, axs[1, 2])
        return return_ax_dict

    def _category_line_positions(self) -> pd.Series:
        """Positions of lines between categories."""
        return np.cumsum(self.obs_tidy.index.value_counts(sort=False))[:-1] - 0.5


def _standard_scale(
    obs_tidy: pd.DataFrame, standard_scale: Literal["var", "obs"] | None
) -> pd.DataFrame:
    """Scale each observation or variable between 0 and 1."""
    if standard_scale == "obs":
        obs_tidy = obs_tidy.sub(obs_tidy.min(axis=1), axis=0)
        obs_tidy = obs_tidy.div(obs_tidy.max(axis=1), axis=0).fillna(0)
    elif standard_scale == "var":
        obs_tidy -= obs_tidy.min(axis=0)
        obs_tidy = (obs_tidy / obs_tidy.max(axis=0)).fillna(0)
    elif standard_scale is None:
        pass
    else:
        logg.warning("Unknown type for standard_scale, ignored")
    return obs_tidy


def _reorder_obs_tidy(
    obs_tidy: pd.DataFrame,
    var_names: Sequence[str],
    categories: Sequence[str],
    dendro_data: _ReorderCats,
) -> tuple[pd.DataFrame, Sequence[str]]:
    """Reorder rows and columns of `obs_tidy` to match the dendrogram leaves."""
    if dendro_data["var_names_idx_ordered"] is not None:
        obs_tidy = obs_tidy.iloc[:, dendro_data["var_names_idx_ordered"]]
        var_names = [var_names[x] for x in dendro_data["var_names_idx_ordered"]]

    obs_tidy.index = obs_tidy.index.reorder_categories(
        [categories[x] for x in dendro_data["categories_idx_ordered"]],
        ordered=True,
    )
    return obs_tidy, var_names


@_doc_params(show_save_ax=doc_show_save_ax, common_plot_args=doc_common_plot_args)
def tracksplot(  # noqa: PLR0913
    adata: AnnData,
    var_names: _VarNames | Mapping[str, _VarNames],
    groupby: str,
    *,
    use_raw: bool | None = None,
    log: bool = False,
    dendrogram: bool | str = False,
    gene_symbols: str | None = None,
    var_group_positions: Sequence[tuple[int, int]] | None = None,
    var_group_labels: Sequence[str] | None = None,
    layer: str | None = None,
    show: bool | None = None,
    save: str | bool | None = None,
    figsize: tuple[float, float] | None = None,
    **kwds,
) -> dict[str, Axes] | None:
    """Compact plot of expression of a list of genes.

    In this type of plot each var_name is plotted as a filled line plot where the
    y values correspond to the var_name values and x is each of the cells. Best results
    are obtained when using raw counts that are not log.

    `groupby` is required to sort and order the values using the respective group
    and should be a categorical value.

    Parameters
    ----------
    {common_plot_args}
    {show_save_ax}
    **kwds
        Are passed to :func:`~seaborn.heatmap`.

    Returns
    -------
    A list of :class:`~matplotlib.axes.Axes`.

    Examples
    --------
    Using var_names as list:

    ..  exec-jupyter::

        import scanpy as sc
        sc.settings.preset = sc.Preset.ScanpyV1
        adata = sc.datasets.pbmc68k_reduced()
        markers = ['C1QA', 'PSAP', 'CD79A', 'CD79B', 'CST3', 'LYZ']
        sc.pl.tracksplot(adata, markers, groupby='bulk_labels', dendrogram=True)

    Using var_names as dict:

    ..  exec-jupyter::

        markers = {{'T-cell': 'CD3D', 'B-cell': 'CD79A', 'myeloid': 'CST3'}}
        sc.pl.tracksplot(adata, markers, groupby='bulk_labels', dendrogram=True)

    .. currentmodule:: scanpy

    See Also
    --------
    pl.rank_genes_groups_tracksplot: to plot marker genes identified using the :func:`~scanpy.tl.rank_genes_groups` function.

    """
    if groupby not in adata.obs or adata.obs[groupby].dtype.name != "category":
        msg = (
            "groupby has to be a valid categorical observation. "
            f"Given value: {groupby}, valid categorical observations: "
            f"{[x for x in adata.obs if adata.obs[x].dtype.name == 'category']}"
        )
        raise ValueError(msg)

    var_names, var_groups = _check_var_names_type(
        var_names, var_group_labels, var_group_positions
    )
    del var_group_labels, var_group_positions

    categories, obs_tidy = _prepare_dataframe(
        adata,
        var_names,
        groupby,
        use_raw=use_raw,
        log=log,
        num_categories=None,  # TODO: fix this line
        gene_symbols=gene_symbols,
        layer=layer,
    )

    return_ax_dict = _TracksPlot(
        adata=adata,
        groupby=groupby,
        obs_tidy=obs_tidy,
        categories=categories,
        var_names=var_names,
        var_groups=var_groups,
        dendrogram=dendrogram,
        log=log,
        figsize=figsize,
    ).plot()

    _utils.savefig_or_show("tracksplot", show=show, save=save)
    show = settings.autoshow if show is None else show
    if show:
        return None
    return return_ax_dict


@dataclass(kw_only=True)
class _TracksPlot:
    """Tracks plot, see :func:`tracksplot`."""

    adata: AnnData
    groupby: str
    obs_tidy: pd.DataFrame
    """Categories (index) × `var_names` (columns)."""
    categories: Sequence[str]
    var_names: Sequence[str]
    var_groups: VarGroups | None
    dendrogram: bool | str
    log: bool
    figsize: tuple[float, float] | None

    groupby_colors: Sequence[ColorLike] = field(init=False)
    fig: Figure = field(init=False)
    gs: gridspec.GridSpec = field(init=False)

    def plot(self) -> dict[str, Axes | list[Axes]]:
        self._prepare()
        self.fig, self.gs = self._make_grid()
        track_axes = self._plot_tracks()
        groupby_ax, ticks, groupby_cmap, norm = self._plot_groupby(
            first_ax=track_axes[0]
        )
        return_ax_dict = {"track_axes": track_axes, "groupby_ax": groupby_ax}
        if self.dendrogram:
            return_ax_dict["dendrogram_ax"] = self._plot_dendrogram(
                ticks, first_ax=track_axes[0]
            )
        if self.var_groups is not None:
            return_ax_dict["gene_groups_ax"] = self._plot_var_groups(
                cmap=groupby_cmap, norm=norm
            )
        return return_ax_dict

    def _prepare(self) -> None:
        """Get category colors, reorder by dendrogram if requested, and sort by category."""
        if f"{self.groupby}_colors" not in self.adata.uns:
            from ._utils import set_default_colors_for_categorical_obs

            set_default_colors_for_categorical_obs(self.adata, self.groupby)
        self.groupby_colors = self.adata.uns[f"{self.groupby}_colors"]

        if self.dendrogram:
            # compute dendrogram if needed and reorder
            # rows and columns to match leaves order.
            dendro_data = _reorder_categories_after_dendrogram(
                self.adata,
                self.groupby,
                dendrogram_key=_dk(self.dendrogram),
                var_names=self.var_names,
                var_groups=self.var_groups,
                categories=self.categories,
            )
            self.obs_tidy, self.var_names = _reorder_obs_tidy(
                self.obs_tidy, self.var_names, self.categories, dendro_data
            )
            order = dendro_data["categories_idx_ordered"]
            self.categories = [self.categories[x] for x in order]
            self.groupby_colors = [self.groupby_colors[x] for x in order]

        self.obs_tidy = self.obs_tidy.sort_index()

    def _make_grid(self) -> tuple[Figure, gridspec.GridSpec]:
        """Create a grid with a dendrogram row, one row per track, and a category row."""
        dendro_height = 1 if self.dendrogram else 0

        groupby_height = 0.24
        # +2 because of dendrogram on top and categories at bottom
        num_rows = len(self.var_names) + 2
        if self.figsize is None:
            width = 12
            track_height = 0.25
        else:
            width, height = self.figsize
            track_height = (height - (dendro_height + groupby_height)) / len(
                self.var_names
            )

        height_ratios = (
            [dendro_height] + [track_height] * len(self.var_names) + [groupby_height]
        )
        height = sum(height_ratios)

        fig = plt.figure(figsize=(width, height))
        gs = gridspec.GridSpec(
            ncols=2,
            nrows=num_rows,
            wspace=1.0 / width,
            hspace=0,
            height_ratios=height_ratios,
            width_ratios=[width, 0.14],
        )
        return fig, gs

    def _plot_tracks(self) -> list[Axes]:
        """Plot one filled line plot per variable, colored by category."""
        # obtain the start and end of each category and make
        # a list of ranges that will be used to plot a different
        # color
        cumsum = [0, *np.cumsum(self.obs_tidy.index.value_counts(sort=False)).tolist()]
        x_values = list(pairwise(cumsum))
        tracks = self.obs_tidy.T

        axs_list = []
        first_ax = None
        for idx, var in enumerate(self.var_names):
            ax_idx = idx + 1  # this is because of the dendrogram
            if first_ax is None:
                ax = self.fig.add_subplot(self.gs[ax_idx, 0])
                first_ax = ax
            else:
                ax = self.fig.add_subplot(self.gs[ax_idx, 0], sharex=first_ax)
            axs_list.append(ax)
            for cat_idx, _category in enumerate(self.categories):
                x_start, x_end = x_values[cat_idx]
                ax.fill_between(
                    range(x_start, x_end),
                    0,
                    tracks.iloc[idx, x_start:x_end],
                    lw=0.1,
                    color=self.groupby_colors[cat_idx],
                )

            # remove the xticks labels except for the last processed plot.
            # Because the plots share the x axis it is redundant and less compact
            # to plot the axis for each plot
            if idx < len(self.var_names) - 1:
                ax.tick_params(
                    labelbottom=False, labeltop=False, bottom=False, top=False
                )
                ax.set_xlabel("")
            if self.log:
                ax.set_yscale("log")
            _style_track_ax(ax, var)
        ax.set_xlim(0, x_end)
        ax.tick_params(axis="x", bottom=False, labelbottom=False)
        return axs_list

    def _plot_groupby(
        self, *, first_ax: Axes
    ) -> tuple[Axes, Sequence[float], Colormap, Normalize]:
        """Plot categories below the tracks and dashed lines separating them on top.

        Returns the categories axis, tick positions, colormap, and norm.
        """
        # the ax to plot the groupby categories is split to add a small space
        # between the rest of the plot and the categories
        axs2 = gridspec.GridSpecFromSubplotSpec(
            2, 1, subplot_spec=self.gs[-1, 0], height_ratios=[1, 1]
        )

        groupby_ax = self.fig.add_subplot(axs2[1])

        _label2code, ticks, _labels, groupby_cmap, norm = (
            _plot_categories_as_colorblocks(
                groupby_ax,
                self.obs_tidy,
                colors=self.groupby_colors,
                orientation="bottom",
            )
        )
        # add lines to plot
        overlay_ax = self.fig.add_subplot(self.gs[1:-1, 0], sharex=first_ax)
        line_positions = np.cumsum(self.obs_tidy.index.value_counts(sort=False))[:-1]
        overlay_ax.vlines(line_positions, 0, 1, lw=0.5, linestyle="--")
        overlay_ax.axis("off")
        overlay_ax.set_ylim(0, 1)
        return groupby_ax, ticks, groupby_cmap, norm

    def _plot_dendrogram(self, ticks: Sequence[float], *, first_ax: Axes) -> Axes:
        dendro_ax = self.fig.add_subplot(self.gs[0], sharex=first_ax)
        _plot_dendrogram(
            dendro_ax,
            self.adata,
            self.groupby,
            dendrogram_key=_dk(self.dendrogram),
            orientation="top",
            ticks=ticks,
        )
        return dendro_ax

    def _plot_var_groups(self, *, cmap: Colormap, norm: Normalize) -> Axes:
        """Plot a vertical strip with one color per var group."""
        assert self.var_groups is not None
        gene_groups_ax = self.fig.add_subplot(self.gs[1:-1, 1])
        arr = []
        for idx, pos in enumerate(self.var_groups.positions):
            arr += [idx] * (pos[1] + 1 - pos[0])

        gene_groups_ax.imshow(np.array([arr]).T, aspect="auto", cmap=cmap, norm=norm)
        gene_groups_ax.axis("off")
        return gene_groups_ax


def _style_track_ax(ax: Axes, var: str) -> None:
    ax.spines["left"].set_visible(False)
    ax.spines["top"].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.grid(visible=False)
    _ymin, ymax = ax.get_ylim()
    ymax = int(ymax)
    ax.set_yticks([ymax])
    ax.set_yticklabels([str(ymax)], ha="left", va="top")
    ax.spines["right"].set_position(("axes", 1.01))
    ax.tick_params(
        axis="y",
        labelsize="x-small",
        right=True,
        left=False,
        length=2,
        which="both",
        labelright=True,
        labelleft=False,
        direction="in",
    )
    ax.set_ylabel(var, rotation=0, fontsize="small", ha="right", va="bottom")
    ax.yaxis.set_label_coords(-0.005, 0.1)


@_doc_params(show_save_ax=doc_show_save_ax)
def dendrogram(
    adata: AnnData,
    groupby: str,
    *,
    dendrogram_key: str | None = None,
    orientation: Literal["top", "bottom", "left", "right"] = "top",
    remove_labels: bool = False,
    show: bool | None = None,
    save: str | bool | None = None,
    ax: Axes | None = None,
) -> Axes:
    """Plot a dendrogram of the categories defined in `groupby`.

    See :func:`~scanpy.tl.dendrogram`.

    Parameters
    ----------
    adata
        Annotated data matrix.
    groupby
        Categorical data column used to create the dendrogram
    dendrogram_key
        Key under with the dendrogram information was stored.
        By default the dendrogram information is stored under
        `.uns[f'dendrogram_{{groupby}}']`.
    orientation
        Origin of the tree. Will grow into the opposite direction.
    remove_labels
        Don’t draw labels. Used e.g. by :func:`scanpy.pl.matrixplot`
        to annotate matrix columns/rows.
    {show_save_ax}

    Returns
    -------
    :class:`matplotlib.axes.Axes`

    Examples
    --------
    ..  exec-jupyter::

        import scanpy as sc
        adata = sc.datasets.pbmc68k_reduced()
        sc.tl.dendrogram(adata, 'bulk_labels')
        sc.pl.dendrogram(adata, 'bulk_labels')

    .. currentmodule:: scanpy

    """
    if ax is None:
        _, ax = plt.subplots()
    _plot_dendrogram(
        ax,
        adata,
        groupby,
        dendrogram_key=dendrogram_key,
        remove_labels=remove_labels,
        orientation=orientation,
    )
    _utils.savefig_or_show("dendrogram", show=show, save=save)
    return ax


@_doc_params(show_save_ax=doc_show_save_ax, vminmax=doc_vboundnorm)
def correlation_matrix(  # noqa: PLR0913
    adata: AnnData,
    groupby: str,
    *,
    show_correlation_numbers: bool = False,
    dendrogram: bool | str | None = None,
    figsize: tuple[float, float] | None = None,
    show: bool | None = None,
    save: str | bool | None = None,
    ax: Axes | None = None,
    vmin: float | None = None,
    vmax: float | None = None,
    vcenter: float | None = None,
    norm: Normalize | None = None,
    **kwds,
) -> list[Axes] | None:
    """Plot the correlation matrix computed as part of :func:`scanpy.tl.dendrogram`.

    Parameters
    ----------
    adata
    groupby
        Categorical data column used to create the dendrogram
    show_correlation_numbers
        If `show_correlation=True`, plot the correlation on top of each cell.
    dendrogram
        If True or a valid dendrogram key, a dendrogram based on the
        hierarchical clustering between the `groupby` categories is added.
        The dendrogram is computed using :func:`scanpy.tl.dendrogram`.
        If `tl.dendrogram` has not been called previously,
        the function is called with default parameters.
    figsize
        By default a figure size that aims to produce a squared correlation
        matrix plot is used. Format is (width, height)
    {show_save_ax}
    {vminmax}
    **kwds
        Only if `show_correlation` is True:
        Are passed to :func:`matplotlib.pyplot.pcolormesh` when plotting the
        correlation heatmap. `cmap` can be used to change the color palette.

    Returns
    -------
    If `show=False`, returns a list of :class:`matplotlib.axes.Axes` objects.

    Examples
    --------
    Plot correlation matrix between cell type groups.

    ..  exec-jupyter::

        import scanpy as sc
        adata = sc.datasets.pbmc68k_reduced()
        sc.tl.dendrogram(adata, "bulk_labels")
        sc.pl.correlation_matrix(adata, "bulk_labels")

    """
    dendrogram_key = _get_dendrogram_key(adata, _dk(dendrogram), groupby)

    if dendrogram is None:
        dendrogram = ax is None
    if dendrogram and ax is not None:
        msg = "Can only plot dendrogram when not plotting to an axis"
        raise ValueError(msg)
    corr_matrix, labels = _get_corr_matrix(
        adata, groupby, dendrogram_key, reorder=bool(dendrogram)
    )
    fig, gs = _corr_matrix_layout(
        corr_matrix.shape[0],
        figsize=figsize,
        dendrogram=bool(dendrogram),
        new_figure=ax is None,
    )

    axs = []
    corr_matrix_ax = fig.add_subplot(gs[1]) if ax is None else ax
    if dendrogram:
        dendro_ax = fig.add_subplot(gs[0], sharey=corr_matrix_ax)
        _plot_dendrogram(
            dendro_ax,
            adata,
            groupby,
            dendrogram_key=dendrogram_key,
            remove_labels=True,
            orientation="left",
            ticks=np.arange(corr_matrix.shape[0]) + 0.5,
        )
        axs.append(dendro_ax)
    if vmax is None and vmin is None and norm is None:
        vmax = 1
        vmin = -1
    norm = check_colornorm(vmin, vmax, vcenter, norm)
    img_mat = _plot_corr_matrix(
        corr_matrix_ax,
        corr_matrix,
        labels,
        norm=norm,
        show_correlation_numbers=show_correlation_numbers,
        kwds=kwds,
    )

    axs.append(corr_matrix_ax)

    if ax is None:  # Plot colorbar
        colormap_ax = fig.add_subplot(gs[3])
        cobar = plt.colorbar(img_mat, cax=colormap_ax, orientation="horizontal")
        cobar.solids.set_edgecolor("face")
        axs.append(colormap_ax)

    show = settings.autoshow if show is None else show
    _utils.savefig_or_show("correlation_matrix", show=show, save=save)
    if ax is not None or show:
        return None
    return axs


def _get_corr_matrix(
    adata: AnnData, groupby: str, dendrogram_key: str, *, reorder: bool
) -> tuple[np.ndarray, Sequence[str]]:
    """Get the correlation matrix and its labels, optionally in dendrogram order."""
    index = adata.uns[dendrogram_key]["categories_idx_ordered"]
    corr_matrix = adata.uns[dendrogram_key]["correlation_matrix"]
    if not reorder:
        return corr_matrix, adata.obs[groupby].cat.categories
    # reorder matrix columns according to the dendrogram
    assert (len(index)) == corr_matrix.shape[0]
    corr_matrix = corr_matrix[index, :]
    corr_matrix = corr_matrix[:, index]
    labels = list(adata.obs[groupby].cat.categories)
    labels = np.array(labels).astype("str")[index]
    return corr_matrix, labels


def _corr_matrix_layout(
    num_rows: int,
    *,
    figsize: tuple[float, float] | None,
    dendrogram: bool,
    new_figure: bool,
) -> tuple[Figure | None, gridspec.GridSpec]:
    """Create the figure (if `new_figure`) and the grid.

    The layout has 2 rows and 2 columns:
    row 1: dendrogram + correlation matrix
    row 2: nothing + colormap bar (horizontal)
    """
    colorbar_height = 0.2
    dendrogram_width = 1.8 if dendrogram else 0
    if figsize is None:
        corr_matrix_height = num_rows * 0.6
        height = corr_matrix_height + colorbar_height
        width = corr_matrix_height + dendrogram_width
    else:
        width, height = figsize
        corr_matrix_height = height - colorbar_height

    fig = plt.figure(figsize=(width, height)) if new_figure else None
    gs = gridspec.GridSpec(
        nrows=2,
        ncols=2,
        width_ratios=[dendrogram_width, corr_matrix_height],
        height_ratios=[corr_matrix_height, colorbar_height],
        wspace=0.01,
        hspace=0.05,
    )
    return fig, gs


def _plot_corr_matrix(
    ax: Axes,
    corr_matrix: np.ndarray,
    labels: Sequence[str],
    *,
    norm: Normalize,
    show_correlation_numbers: bool,
    kwds: dict[str, object],
) -> QuadMesh:
    """Plot correlation matrix as a heatmap with labels on the top and right."""
    num_rows = corr_matrix.shape[0]
    # define some default pcolormesh parameters
    if "edgecolors" not in kwds:
        if num_rows > 30:
            # when there are too many rows it is better to remove
            # the black lines surrounding the boxes in the heatmap
            kwds["edgecolors"] = "none"
        else:
            kwds["edgecolors"] = "black"
            kwds.setdefault("linewidth", 0.01)
    if "cmap" not in kwds:
        # by default use a divergent color map
        kwds["cmap"] = "bwr"

    img_mat = ax.pcolormesh(corr_matrix, norm=norm, **kwds)
    ax.set_xlim(0, num_rows)
    ax.set_ylim(0, num_rows)

    ax.yaxis.tick_right()
    ax.set_yticks(np.arange(num_rows) + 0.5)
    ax.set_yticklabels(labels)

    ax.xaxis.set_tick_params(labeltop=True)
    ax.xaxis.set_tick_params(labelbottom=False)
    ax.set_xticks(np.arange(num_rows) + 0.5)
    ax.set_xticklabels(labels, rotation=45, ha="left")

    for ax_name in "xy":
        ax.tick_params(axis=ax_name, which="both", bottom=False, top=False)

    if show_correlation_numbers:
        for row, col in product(range(num_rows), repeat=2):
            ax.text(
                row + 0.5,
                col + 0.5,
                f"{corr_matrix[row, col]:.2f}",
                ha="center",
                va="center",
            )
    return img_mat


def _prepare_dataframe(
    adata: AnnData,
    var_names: _VarNames | Mapping[str, _VarNames],
    groupby: str | Sequence[str] | None = None,
    *,
    use_raw: bool | None = None,
    log: bool = False,
    num_categories: int = 7,
    layer: str | None = None,
    gene_symbols: str | None = None,
) -> tuple[Sequence[str], pd.DataFrame]:
    """Prepare a data frame of categories (`groupby`) × `var_names`.

    Parameters
    ----------
    adata
        Annotated data matrix.
    var_names
        `var_names` should be a valid subset of `adata.var_names`
        or, when `gene_symbols` is set, of the `adata.var[gene_symbols]`
        column. When `use_raw` is in effect, `adata.raw.var` is used
        instead of `adata.var`.
    groupby
        The key of the observation grouping to consider. It is expected that
        groupby is a categorical. If groupby is not a categorical observation,
        it would be subdivided into `num_categories`.
    use_raw
        Whether to use `raw` attribute of `adata`. Defaults to `True` if `.raw` is present.
    log
        Use the log of the values.
    layer
        AnnData layer to use. Takes precedence over `use_raw`
    num_categories
        Only used if groupby observation is not categorical. This value
        determines the number of groups into which the groupby observation
        should be subdivided.
    gene_symbols
        Key for field in .var that stores gene symbols.

    Returns
    -------
    Tuple of `pandas.DataFrame` and list of categories.

    """
    sanitize_anndata(adata)
    use_raw = check_use_raw(adata, use_raw, layer=layer)
    if isinstance(var_names, str):
        var_names = [var_names]

    obs_tidy, groupby = _obs_df_with_groupby(
        adata,
        var_names,
        groupby,
        layer=layer,
        use_raw=use_raw,
        gene_symbols=gene_symbols,
    )
    categorical = _groupby_categorical(obs_tidy, groupby, num_categories)
    obs_tidy = obs_tidy[var_names].set_index(categorical)
    categories = obs_tidy.index.categories

    if log:
        obs_tidy = np.log1p(obs_tidy)

    return categories, obs_tidy


def _obs_df_with_groupby(
    adata: AnnData,
    var_names: Sequence[str],
    groupby: str | Sequence[str] | None,
    *,
    layer: str | None,
    use_raw: bool,
    gene_symbols: str | None,
) -> tuple[pd.DataFrame, Sequence[str]]:
    """Get a data frame with `groupby` and `var_names` columns.

    Also returns the `groupby` columns (in which a column referring to the index comes last).
    """
    groupby_index = None
    if groupby is not None:
        if isinstance(groupby, str):
            # if not a list, turn into a list
            groupby = [groupby]
        groupby_index = _check_groupby(adata, groupby)
    if groupby_index is not None:
        # obs_tidy contains adata.obs.index
        # and does not need to be given
        groupby = groupby.copy()  # copy to not modify user passed parameter
        groupby.remove(groupby_index)
    keys = list(groupby) + list(np.unique(var_names))
    with own_deprecations():  # `anndata.acc` is optional, so no `use`
        obs_tidy = get.obs_df(
            adata, keys=keys, layer=layer, use_raw=use_raw, gene_symbols=gene_symbols
        )
    assert np.all(np.array(keys) == np.array(obs_tidy.columns))

    if groupby_index is not None:
        # reset index to treat all columns the same way.
        obs_tidy = obs_tidy.reset_index()
        groupby.append(groupby_index)
    return obs_tidy, groupby


def _check_groupby(adata: AnnData, groupby: Sequence[str]) -> str | None:
    """Validate `groupby` keys and return the one referring to the obs index, if any."""
    groupby_index = None
    for group in groupby:
        if group not in [*adata.obs, adata.obs.index.name]:
            if adata.obs.index.name is not None:
                msg = f' or index name "{adata.obs.index.name}"'
            else:
                msg = ""
            msg = (
                "groupby has to be a valid observation. "
                f"Given {group}, is not in observations: "
                f"{adata.obs.columns.tolist()} {msg}"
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
    return groupby_index


def _groupby_categorical(
    obs_tidy: pd.DataFrame, groupby: Sequence[str] | None, num_categories: int
) -> pd.Series:
    """Make a categorical series from the `groupby` column(s) of `obs_tidy`."""
    if groupby is None:
        return pd.Series(np.repeat("", len(obs_tidy))).astype("category")
    if len(groupby) == 1 and is_numeric_dtype(obs_tidy[groupby[0]]):
        # if the groupby column is not categorical, turn it into one
        # by subdividing into  `num_categories` categories
        return pd.cut(obs_tidy[groupby[0]], num_categories)
    if len(groupby) == 1:
        categorical = obs_tidy[groupby[0]].astype("category")
        categorical.name = groupby[0]
        return categorical
    # join the groupby values using "_" to make a new 'category';
    # rows missing any value stay NaN, `object` needed as `1` would get turned into `"1.0"`
    parts = [obs_tidy[g].map(str, na_action="ignore").astype(object) for g in groupby]
    # categories in product order of each column's categories (NaN-free, sorted if possible)
    levels = [obs_tidy[g].astype("category").cat.categories for g in groupby]
    all_cats = list(dict.fromkeys("_".join(map(str, k)) for k in product(*levels)))
    return pd.Series(
        pd.Categorical(parts[0].str.cat(parts[1:], sep="_"), categories=all_cats),
        index=obs_tidy.index,
        name="_".join(groupby),
    ).cat.remove_unused_categories()


# sizes (in inches) and font size for `orientation="right"` var group brackets
_BRACKET_WIDTH = 0.15
_BRACKET_LABEL_PAD = 0.05
_BRACKET_LABEL_FONTSIZE = "small"


def _var_group_label_rotation(
    labels: Sequence[str],
    rotation: float | None,
    orientation: Literal["top", "right"],
) -> float:
    # rotate labels if any of them is longer than 4 characters
    if rotation is None:
        rotation = 90 if max(map(len, labels)) > 4 else 0
    return rotation if orientation == "top" else rotation - 90


def _var_groups_right_width(var_groups: VarGroups, rotation: float | None) -> float:
    """Width (in inches) needed by `orientation="right"` brackets and their labels."""
    from matplotlib.font_manager import FontProperties
    from matplotlib.textpath import TextPath

    rad = np.deg2rad(_var_group_label_rotation(var_groups.labels, rotation, "right"))
    prop = FontProperties(size=_BRACKET_LABEL_FONTSIZE)
    extents = [TextPath((0, 0), l, prop=prop).get_extents() for l in var_groups.labels]
    labels_width = max(
        abs(np.cos(rad)) * e.width + abs(np.sin(rad)) * e.height for e in extents
    )
    return _BRACKET_WIDTH + _BRACKET_LABEL_PAD + labels_width / 72  # points → inches


def _plot_var_groups_brackets(
    var_groups_ax: Axes,
    *,
    var_groups: VarGroups,
    left_adjustment: float = -0.3,
    right_adjustment: float = 0.3,
    rotation: float | None = None,
    orientation: Literal["top", "right"] = "top",
) -> None:
    """Draw brackets that represent groups of genes on the give axis.

    For best results, this axis is located on top of an image whose
    x axis contains gene names.

    The `var_groups_ax` should share the x axis with the main ax.

    E.g: `var_groups_ax=fig.add_subplot(axs[0, 0], sharex=dot_ax)`

    This function is used by dotplot, heatmap etc.

    Parameters
    ----------
    var_groups_ax
        In this axis the gene marks are drawn
    var_groups
        Group labels and positions
    left_adjustment
        adjustment to plot the bracket start slightly before or after the first gene position.
        If the value is negative the start is moved before.
    right_adjustment
        adjustment to plot the bracket end slightly before or after the last gene position
        If the value is negative the start is moved before.
    rotation
        rotation degrees for the labels. If not given, small labels (<4 characters) are not
        rotated, otherwise, they are rotated 90 degrees
    orientation
        location of the brackets. Either `top` or `right`

    Returns
    -------
    None

    """
    from matplotlib import patches
    from matplotlib.path import Path

    # get the 'brackets' coordinates as lists of start and end positions
    left = [x[0] + left_adjustment for x in var_groups.positions]
    right = [x[1] + right_adjustment for x in var_groups.positions]

    # verts and codes are used by PathPatch to make the brackets
    verts = []
    codes = []
    rotation = _var_group_label_rotation(var_groups.labels, rotation, orientation)
    if orientation == "top":
        for idx in range(len(left)):
            verts.append((left[idx], 0))  # lower-left
            verts.append((left[idx], 0.6))  # upper-left
            verts.append((right[idx], 0.6))  # upper-right
            verts.append((right[idx], 0))  # lower-right

            codes.append(Path.MOVETO)
            codes.append(Path.LINETO)
            codes.append(Path.LINETO)
            codes.append(Path.LINETO)

            group_x_center = left[idx] + float(right[idx] - left[idx]) / 2
            var_groups_ax.text(
                group_x_center,
                1.1,
                var_groups.labels[idx],
                ha="center",
                va="bottom",
                rotation=rotation,
            )
    else:
        # use inches on the x axis, so the bracket width is independent of the label width
        ax_width = (
            var_groups_ax.get_position().width * var_groups_ax.figure.get_figwidth()
        )
        var_groups_ax.set_xlim(0, ax_width)
        top = left
        bottom = right
        for idx in range(len(top)):
            verts.append((0, top[idx]))  # upper-left
            verts.append((_BRACKET_WIDTH, top[idx]))  # upper-right
            verts.append((_BRACKET_WIDTH, bottom[idx]))  # lower-right
            verts.append((0, bottom[idx]))  # lower-left

            codes.append(Path.MOVETO)
            codes.append(Path.LINETO)
            codes.append(Path.LINETO)
            codes.append(Path.LINETO)

            diff = bottom[idx] - top[idx]
            group_y_center = top[idx] + float(diff) / 2
            var_groups_ax.text(
                _BRACKET_WIDTH + _BRACKET_LABEL_PAD,
                group_y_center,
                var_groups.labels[idx],
                ha="left",
                va="center",
                rotation=rotation,
                fontsize=_BRACKET_LABEL_FONTSIZE,
            )

    path = Path(verts, codes)

    patch = patches.PathPatch(path, facecolor="none", lw=1.5)

    var_groups_ax.add_patch(patch)
    var_groups_ax.grid(visible=False)
    var_groups_ax.axis("off")
    # remove y ticks
    var_groups_ax.tick_params(axis="y", left=False, labelleft=False)
    # remove x ticks and labels
    var_groups_ax.tick_params(axis="x", bottom=False, labelbottom=False, labeltop=False)


class _ReorderCats(TypedDict):
    categories_idx_ordered: Sequence[int]
    categories_ordered: Sequence[str]
    var_names_idx_ordered: Sequence[int] | None
    var_names_ordered: Sequence[str] | None
    var_groups: VarGroups | None


def _reorder_categories_after_dendrogram(
    adata: AnnData,
    groupby: str | Sequence[str],
    *,
    dendrogram_key: str | None,
    var_names: Sequence[str],
    var_groups: VarGroups | None,
    categories: Sequence[str],
) -> _ReorderCats:
    """Reorder the the groupby observations based on the dendrogram results.

    The function checks if a dendrogram has already been precomputed.
    If not, `sc.tl.dendrogram` is run with default parameters.

    The results found in `.uns[dendrogram_key]` are used to reorder `var_groups`.
    """
    if isinstance(groupby, str):
        groupby = [groupby]

    dendro_info = adata.uns[
        _get_dendrogram_key(adata, dendrogram_key, groupby, validate_groupby=True)
    ]

    if categories is None:
        categories = adata.obs[dendro_info["groupby"]].cat.categories

    # order of groupby categories
    categories_idx_ordered = dendro_info["categories_idx_ordered"]
    categories_ordered = dendro_info["categories_ordered"]

    if len(categories) != len(categories_idx_ordered):
        msg = (
            "Incompatible observations. Dendrogram data has "
            f"{len(categories_idx_ordered)} categories but current groupby "
            f"observation {groupby!r} contains {len(categories)} categories. "
            "Most likely the underlying groupby observation changed after the "
            "initial computation of `sc.tl.dendrogram`. "
            "Please run `sc.tl.dendrogram` again.'"
        )
        raise ValueError(msg)

    # reorder var_groups (if any)
    if var_groups is None:
        var_names_idx_ordered = None
    elif set(var_groups.labels) == set(categories):
        positions_ordered = []
        labels_ordered = []
        position_start = 0
        var_names_idx_ordered = []
        for cat_name in categories_ordered:
            idx = var_groups.labels.index(cat_name)
            position = var_groups.positions[idx]
            _var_names = var_names[position[0] : position[1] + 1]
            var_names_idx_ordered.extend(range(position[0], position[1] + 1))
            positions_ordered.append((
                position_start,
                position_start + len(_var_names) - 1,
            ))
            position_start += len(_var_names)
            labels_ordered.append(var_groups.labels[idx])
        var_groups = VarGroups(labels_ordered, positions_ordered)
    else:
        logg.warning(
            "Groups are not reordered because the `groupby` categories "
            "and the `var_group_labels` are different.\n"
            f"categories: {_format_first_three_categories(categories)}\n"
            f"var_group_labels: {_format_first_three_categories(var_groups.labels)}"
        )
        var_names_idx_ordered = list(range(len(var_names)))

    if var_names_idx_ordered is not None:
        var_names_ordered = [var_names[x] for x in var_names_idx_ordered]
    else:
        var_names_ordered = None

    return _ReorderCats(
        categories_idx_ordered=categories_idx_ordered,
        categories_ordered=dendro_info["categories_ordered"],
        var_names_idx_ordered=var_names_idx_ordered,
        var_names_ordered=var_names_ordered,
        var_groups=var_groups,
    )


def _format_first_three_categories(categories):
    """Clean up warning message."""
    categories = list(categories)
    if len(categories) > 3:
        categories = [*categories[:3], "etc."]
    return ", ".join(categories)


def _get_dendrogram_key(
    adata: AnnData,
    dendrogram_key: str | None,
    groupby: str | Sequence[str],
    *,
    validate_groupby: bool = False,
) -> str:
    # the `dendrogram_key` can be a bool an NoneType or the name of the
    # dendrogram key. By default the name of the dendrogram key is 'dendrogram'
    if dendrogram_key is None:
        if isinstance(groupby, str):
            dendrogram_key = f"dendrogram_{groupby}"
        elif isinstance(groupby, Sequence):
            dendrogram_key = f"dendrogram_{'_'.join(groupby)}"
        else:
            msg = f"groupby has wrong type: {type(groupby).__name__}."
            raise AssertionError(msg)

    if dendrogram_key not in adata.uns:
        from ...tools._dendrogram import dendrogram

        logg.warning(
            f"dendrogram data not found (using key={dendrogram_key}). "
            "Running `sc.tl.dendrogram` with default parameters. For fine "
            "tuning it is recommended to run `sc.tl.dendrogram` independently."
        )
        with own_deprecations():  # `anndata.acc` is optional, so no `out`
            dendrogram(adata, groupby, key_added=dendrogram_key)

    if "dendrogram_info" not in adata.uns[dendrogram_key]:
        msg = (
            f"The given dendrogram key ({dendrogram_key!r}) does not contain "
            "valid dendrogram information."
        )
        raise ValueError(msg)

    if validate_groupby:
        existing_groupby = adata.uns[dendrogram_key]["groupby"]
        if groupby != existing_groupby:
            msg = (
                "Incompatible observations. The precomputed dendrogram contains "
                f"information for the observation: {groupby!r} while the plot is "
                f"made for the observation: {existing_groupby!r}. "
                "Please run `sc.tl.dendrogram` using the right observation.'"
            )
            raise ValueError(msg)

    return dendrogram_key


def _translate_pos(pos_list, new_ticks, old_ticks):
    """Transform the dendrogram coordinates to a given new position.

    The xlabel_pos and orig_ticks should be of the same length.

    This is mostly done for the heatmap case, where the position of the
    dendrogram leaves needs to be adjusted depending on the category size.

    Parameters
    ----------
    pos_list
        list of dendrogram positions that should be translated
    new_ticks
        sorted list of goal tick positions (e.g. [0,1,2,3] )
    old_ticks
        sorted list of original tick positions (e.g. [5, 15, 25, 35]),
        This list is usually the default position used by
        `scipy.cluster.hierarchy.dendrogram`.

    Returns
    -------
    translated list of positions

    Examples
    --------
    >>> _translate_pos(
    ...     [5, 15, 20, 21],
    ...     [0, 1, 2, 3],
    ...     [5, 15, 25, 35],
    ... )
    [0, 1, 1.5, 1.6]

    """
    # of given coordinates.

    if not isinstance(old_ticks, list):
        # assume that the list is a numpy array
        old_ticks = old_ticks.tolist()
    new_xs = []
    for x_val in pos_list:
        if x_val in old_ticks:
            new_x_val = new_ticks[old_ticks.index(x_val)]
        else:
            # find smaller and bigger indices
            idx_next = np.searchsorted(old_ticks, x_val, side="left")
            idx_prev = idx_next - 1
            old_min = old_ticks[idx_prev]
            old_max = old_ticks[idx_next]
            new_min = new_ticks[idx_prev]
            new_max = new_ticks[idx_next]
            new_x_val = ((x_val - old_min) / (old_max - old_min)) * (
                new_max - new_min
            ) + new_min
        new_xs.append(new_x_val)
    return new_xs


def _plot_dendrogram(
    dendro_ax: Axes,
    adata: AnnData,
    groupby: str | Sequence[str],
    *,
    dendrogram_key: str | None = None,
    orientation: Literal["top", "bottom", "left", "right"] = "right",
    remove_labels: bool = True,
    ticks: Collection[float] | None = None,
):
    """Plot a dendrogram on the given ax.

    Uses the precomputed dendrogram information stored in `.uns[dendrogram_key]`.
    """
    dendrogram_key = _get_dendrogram_key(adata, dendrogram_key, groupby)

    dendro_info = adata.uns[dendrogram_key]["dendrogram_info"]
    leaves = dendro_info["ivl"]
    icoord = np.array(dendro_info["icoord"])
    dcoord = np.array(dendro_info["dcoord"])

    orig_ticks = np.arange(5, len(leaves) * 10 + 5, 10).astype(float)
    # check that ticks has the same length as orig_ticks
    if ticks is not None and len(orig_ticks) != len(ticks):
        logg.warning(
            "ticks argument does not have the same size as orig_ticks. "
            "The argument will be ignored"
        )
        ticks = None

    for xs, ys in zip(icoord, dcoord, strict=True):
        if ticks is not None:
            xs = _translate_pos(xs, ticks, orig_ticks)  # noqa: PLW2901
        if orientation in ["right", "left"]:
            xs, ys = ys, xs  # noqa: PLW2901
        dendro_ax.plot(xs, ys, color="#555555")

    dendro_ax.tick_params(bottom=False, top=False, left=False, right=False)
    ticks = ticks if ticks is not None else orig_ticks
    if orientation in ["right", "left"]:
        dendro_ax.set_yticks(ticks)
        dendro_ax.set_yticklabels(leaves, fontsize="small", rotation=0)
        dendro_ax.tick_params(labelbottom=False, labeltop=False)
        if orientation == "left":
            xmin, xmax = dendro_ax.get_xlim()
            dendro_ax.set_xlim(xmax, xmin)
            dendro_ax.tick_params(labelleft=False, labelright=True)
    else:
        dendro_ax.set_xticks(ticks)
        dendro_ax.set_xticklabels(leaves, fontsize="small", rotation=90)
        dendro_ax.tick_params(labelleft=False, labelright=False)
        if orientation == "bottom":
            ymin, ymax = dendro_ax.get_ylim()
            dendro_ax.set_ylim(ymax, ymin)
            dendro_ax.tick_params(labeltop=True, labelbottom=False)

    if remove_labels:
        dendro_ax.tick_params(
            labelbottom=False, labeltop=False, labelleft=False, labelright=False
        )

    dendro_ax.grid(visible=False)

    dendro_ax.spines["right"].set_visible(False)
    dendro_ax.spines["top"].set_visible(False)
    dendro_ax.spines["left"].set_visible(False)
    dendro_ax.spines["bottom"].set_visible(False)


def _plot_categories_as_colorblocks(
    groupby_ax: Axes,
    obs_tidy: pd.DataFrame,
    colors=None,
    orientation: Literal["top", "bottom", "left", "right"] = "left",
    cmap_name: str = "tab20",
):
    """Plot categories as colored blocks.

    If orientation is 'left', the categories are plotted vertically,
    otherwise they are plotted horizontally.

    Parameters
    ----------
    groupby_ax
    obs_tidy
    colors
        Sequence of valid color names to use for each category.
    orientation
    cmap_name
        Name of colormap to use, in case colors is None

    Returns
    -------
    ticks position, labels, colormap

    """
    groupby = obs_tidy.index.name
    from matplotlib.colors import BoundaryNorm, ListedColormap

    if colors is None:
        groupby_cmap = colormaps.get_cmap(cmap_name)
    else:
        groupby_cmap = ListedColormap(colors, f"{groupby}_cmap")
    norm = BoundaryNorm(np.arange(groupby_cmap.N + 1) - 0.5, groupby_cmap.N)

    # determine groupby label positions such that they appear
    # centered next/below to the color code rectangle assigned to the category
    value_sum = 0
    ticks = []  # list of centered position of the labels
    labels = []
    label2code = {}  # dictionary of numerical values asigned to each label
    for code, (label, value) in enumerate(
        obs_tidy.index.value_counts(sort=False).items()
    ):
        ticks.append(value_sum + (value / 2))
        labels.append(label)
        value_sum += value
        label2code[label] = code

    groupby_ax.grid(visible=False)

    if orientation == "left":
        groupby_ax.imshow(
            np.array([[label2code[lab] for lab in obs_tidy.index]]).T,
            aspect="auto",
            cmap=groupby_cmap,
            norm=norm,
        )
        if len(labels) > 1:
            groupby_ax.set_yticks(ticks)
            groupby_ax.set_yticklabels(labels)

        # remove y ticks
        groupby_ax.tick_params(axis="y", left=False, labelsize="small")
        # remove x ticks and labels
        groupby_ax.tick_params(axis="x", bottom=False, labelbottom=False)

        # remove surrounding lines
        groupby_ax.spines["right"].set_visible(False)
        groupby_ax.spines["top"].set_visible(False)
        groupby_ax.spines["left"].set_visible(False)
        groupby_ax.spines["bottom"].set_visible(False)

        groupby_ax.set_ylabel(groupby)
    else:
        groupby_ax.imshow(
            np.array([[label2code[lab] for lab in obs_tidy.index]]),
            aspect="auto",
            cmap=groupby_cmap,
            norm=norm,
        )
        if len(labels) > 1:
            groupby_ax.set_xticks(ticks)
            # if the labels are small do not rotate them
            rotation = 0 if max(len(str(x)) for x in labels) < 3 else 90
            groupby_ax.set_xticklabels(labels, rotation=rotation)

        # remove x ticks
        groupby_ax.tick_params(axis="x", bottom=False, labelsize="small")
        # remove y ticks and labels
        groupby_ax.tick_params(axis="y", left=False, labelleft=False)

        # remove surrounding lines
        groupby_ax.spines["right"].set_visible(False)
        groupby_ax.spines["top"].set_visible(False)
        groupby_ax.spines["left"].set_visible(False)
        groupby_ax.spines["bottom"].set_visible(False)

        groupby_ax.set_xlabel(groupby)

    return label2code, ticks, labels, groupby_cmap, norm


def _plot_colorbar(mappable, fig, subplot_spec, max_cbar_height: float = 4.0):
    """Plot a vertical color bar based on mappable.

    The height of the colorbar is min(figure-height, max_cmap_height).

    Parameters
    ----------
    mappable
        The image to which the colorbar applies.
    fig
        The figure object
    subplot_spec
        The gridspec subplot. Eg. axs[1,2]
    max_cbar_height
        The maximum colorbar height

    Returns
    -------
    color bar ax

    """
    _width, height = fig.get_size_inches()
    if height > max_cbar_height:
        # to make the colorbar shorter, the
        # ax is split and the lower portion is used.
        axs2 = gridspec.GridSpecFromSubplotSpec(
            2,
            1,
            subplot_spec=subplot_spec,
            height_ratios=[height - max_cbar_height, max_cbar_height],
        )
        heatmap_cbar_ax = fig.add_subplot(axs2[1])
    else:
        heatmap_cbar_ax = fig.add_subplot(subplot_spec)
    plt.colorbar(mappable, cax=heatmap_cbar_ax)
    return heatmap_cbar_ax


def _check_var_names_type(
    var_names: _VarNames | Mapping[str, _VarNames],
    var_group_labels: Sequence[str] | None = None,
    var_group_positions: Sequence[tuple[int, int]] | None = None,
) -> tuple[Sequence[str], VarGroups | None]:
    """If var_names is a dict, set the `var_group_labels` and `var_group_positions`.

    Returns
    -------
    var_names, var_groups

    """
    from ._baseplot_class import _var_groups

    if isinstance(var_names, Mapping):
        return _var_groups(var_names)

    if isinstance(var_names, str):
        var_names = [var_names]
    return var_names, VarGroups.validate(var_group_labels, var_group_positions)
