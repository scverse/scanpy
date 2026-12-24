from __future__ import annotations

import enum
import inspect
import re
from contextlib import contextmanager
from dataclasses import dataclass
from functools import cache, cached_property, partial, wraps
from importlib.metadata import distributions, requires, version
from typing import TYPE_CHECKING, Literal, NamedTuple

from packaging.requirements import Requirement
from packaging.utils import canonicalize_name

from .._compat import set_module
from .._utils._doctests import doctest_needs

if TYPE_CHECKING:
    from collections.abc import Callable, Generator, Mapping
    from collections.abc import Set as AbstractSet
    from typing import Self

    from packaging.utils import NormalizedName


__all__ = [
    "DETest",
    "Default",
    "HVGFlavor",
    "HVGPreset",
    "LeidenFlavor",
    "LeidenPreset",
    "PcaPreset",
    "Preset",
    "RankGenesGroupsPreset",
]


type DETest = Literal[
    "logreg", "t-test", "wilcoxon", "wilcoxon_illico", "t-test_overestim_var"
]
type HVGFlavor = Literal["seurat", "cell_ranger", "seurat_v3", "seurat_v3_paper"]
type LeidenFlavor = Literal["leidenalg", "igraph", "networkit"]


@dataclass
class Default:
    repr: str | None = None
    preset: tuple[str, str] | None = None

    def __post_init__(self):
        if self.preset and self.repr:
            msg = "Cannot provide both preset and repr."
            raise TypeError(msg)

    def __repr__(self) -> str:
        if not self.preset:
            return self.repr or "default"
        import scanpy as sc

        value = self._get_value(sc.settings.preset)
        suffix = (
            " – changes in 2.0"
            if sc.settings.preset is Preset.ScanpyV1
            and value != self._get_value(Preset.ScanpyV2Preview)
            else ""
        )
        return f"{value!r} (sc.settings.preset={str(sc.settings.preset)!r}{suffix})"

    def _get_value(self, preset: Preset) -> object:
        if not self.preset:
            msg = "preset is not set"
            raise AssertionError(msg)
        func, param = self.preset
        params = getattr(preset, func)
        return getattr(params, param)


class QcMetricsPreset(NamedTuple):
    out: bool


class HVGPreset(NamedTuple):
    flavor: HVGFlavor


class BasicEmbeddingPreset(NamedTuple):
    key_added: str | None


# replace once they diverge
PcaPreset = TsnePreset = DiffmapPreset = DrawGraphPreset = BasicEmbeddingPreset


class UmapPreset(NamedTuple):
    key_added: str | None
    compatibility_layout: bool


class RankGenesGroupsPreset(NamedTuple):
    method: DETest
    mean_in_log_space: bool
    tie_correct: bool


class ScalePreset(NamedTuple):
    zero_center: bool | None


class ScoreGenesPreset(NamedTuple):
    ctrl_as_ref: bool


class LeidenPreset(NamedTuple):
    flavor: LeidenFlavor
    directed: bool | frozenset[LeidenFlavor] | None
    """A set means “directed for these flavors”."""


preset_postprocessors: list[Callable[[], None]] = []


def named_tuple_non_defaults(
    nt: NamedTuple,
) -> Generator[tuple[str, object]]:
    cls = type(nt)
    for param in cls._fields:
        value = getattr(nt, param)
        if param not in cls._field_defaults or value != cls._field_defaults[param]:
            yield param, value


def postprocess_preset_prop[NT: NamedTuple](
    prop: cached_property[NT], get_map: Callable[[], Mapping[Preset, NT]]
) -> None:
    map = get_map()

    map_type = inspect.signature(get_map).return_annotation
    m = re.fullmatch(r"Mapping\[Preset, (.*)\]", map_type)
    assert m is not None
    value_type = m[1]

    added_doc = "\n".join(
        ":attr:`{name}`\n    Defaults: {defaults}".format(
            name=k.name,
            defaults=", ".join(
                f"`{param}={default!r}`"
                for param, default in named_tuple_non_defaults(params)
            )
            or "none",
        )
        for k, params in map.items()
    )

    prop.__doc__ = f"{prop.__doc__}\n\n{added_doc}"
    prop.func.__annotations__["return"] = value_type


def preset_property[NT: NamedTuple](
    get_map: Callable[[], Mapping[Preset, NT]],
) -> cached_property[NT]:
    @wraps(get_map)
    def get(self: Preset) -> NT:
        return get_map()[self]

    prop = cached_property(get)
    preset_postprocessors.append(partial(postprocess_preset_prop, prop, get_map))  # noqa: F821
    return prop


@set_module("scanpy")
class Preset(enum.StrEnum):
    """Presets for :attr:`scanpy.settings.preset`.

    See properties below for details.
    """

    @staticmethod
    def _generate_next_value_(
        name: str, start: int, count: int, last_values: list[str]
    ):
        # lower-kebap-case
        return "-".join(part.lower() for part in re.split(r"(?=[A-Z])", name) if part)

    # TODO: make the docstrings appear in the docs: https://github.com/sphinx-doc/sphinx/issues/857

    ScanpyV1 = enum.auto()
    """Scanpy 1.*’s default settings."""

    ScanpyV2Preview = enum.auto()
    """Scanpy 2.*’s feature default settings. (Preview: subject to change!)

    Apart from changing the functions referenced below, this preset will also:

    - change all functions using `igraph` to no longer create duplicate edges,
      slightly changing community detection and modularity scores.
    - replace :func:`~scanpy.pp.neighbors` and :func:`~scanpy.pp.bbknn` with new functions
      that take a `search` and a `refine`, see their documentation.
      :func:`~scanpy.tl.umap` then derives its graph from the neighbors’ distances.
    - :meth:`~anndata.acc.AdAcc.resolve` strings passed to parameters that used to take
      column or key names (e.g. `groupby`), so `'obs.x'` instead of `'x'`.
      Deprecated parameters keep taking names.
    """

    @preset_property
    def calculate_qc_metrics() -> Mapping[Preset, QcMetricsPreset]:
        """Whether :func:`~scanpy.pp.calculate_qc_metrics` returns its metrics (`out=True`) or writes them."""
        return {
            Preset.ScanpyV1: QcMetricsPreset(out=True),
            Preset.ScanpyV2Preview: QcMetricsPreset(out=False),
        }

    @preset_property
    def highly_variable_genes() -> Mapping[Preset, HVGPreset]:
        """Flavor for :func:`~scanpy.pp.highly_variable_genes`."""
        return {
            Preset.ScanpyV1: HVGPreset(flavor="seurat"),
            Preset.ScanpyV2Preview: HVGPreset(flavor="seurat_v3_paper"),
        }

    @preset_property
    def pca() -> Mapping[Preset, PcaPreset]:
        """Settings for :func:`~scanpy.pp.pca`."""  # noqa: D401
        return {
            Preset.ScanpyV1: PcaPreset(key_added=None),
            Preset.ScanpyV2Preview: PcaPreset(key_added="pca"),
        }

    @preset_property
    def umap() -> Mapping[Preset, UmapPreset]:
        """Settings for :func:`~scanpy.tl.umap`.

        With umap-learn ≥0.6.1, `compatibility_layout` also slightly affects the connectivities
        from :func:`~scanpy.pp.neighbors` and :func:`~scanpy.pp.bbknn`.
        """  # noqa: D401
        return {
            Preset.ScanpyV1: UmapPreset(key_added=None, compatibility_layout=True),
            Preset.ScanpyV2Preview: UmapPreset(
                key_added="umap", compatibility_layout=False
            ),
        }

    @preset_property
    def tsne() -> Mapping[Preset, TsnePreset]:
        """Settings for :func:`~scanpy.tl.tsne`."""  # noqa: D401
        return {
            Preset.ScanpyV1: TsnePreset(key_added=None),
            Preset.ScanpyV2Preview: TsnePreset(key_added="tsne"),
        }

    @preset_property
    def diffmap() -> Mapping[Preset, DiffmapPreset]:
        """Settings for :func:`~scanpy.tl.diffmap`."""  # noqa: D401
        return {
            Preset.ScanpyV1: DiffmapPreset(key_added=None),
            Preset.ScanpyV2Preview: DiffmapPreset(key_added="diffmap"),
        }

    @preset_property
    def draw_graph() -> Mapping[Preset, DrawGraphPreset]:
        """Settings for :func:`~scanpy.tl.draw_graph`."""  # noqa: D401
        return {
            Preset.ScanpyV1: DrawGraphPreset(key_added=None),
            Preset.ScanpyV2Preview: DrawGraphPreset(key_added="graph_{layout}"),
        }

    @preset_property
    def rank_genes_groups() -> Mapping[Preset, RankGenesGroupsPreset]:
        """
        Correlation method for :func:`~scanpy.tl.rank_genes_groups`.

        V2 `method` preset is for `illico` implementation of `wilcoxon` test.
        """
        return {
            Preset.ScanpyV1: RankGenesGroupsPreset(
                method="t-test", mean_in_log_space=True, tie_correct=False
            ),
            Preset.ScanpyV2Preview: RankGenesGroupsPreset(
                method="wilcoxon", mean_in_log_space=False, tie_correct=True
            ),
        }

    @preset_property
    def scale() -> Mapping[Preset, ScalePreset]:
        """Flavor for :func:`~scanpy.pp.scale`."""
        return {
            Preset.ScanpyV1: ScalePreset(zero_center=True),
            Preset.ScanpyV2Preview: ScalePreset(zero_center=None),
        }

    @preset_property
    def score_genes() -> Mapping[Preset, ScoreGenesPreset]:
        """Settings for :func:`~scanpy.tl.score_genes`."""  # noqa: D401
        return {
            Preset.ScanpyV1: ScoreGenesPreset(ctrl_as_ref=True),
            Preset.ScanpyV2Preview: ScoreGenesPreset(ctrl_as_ref=False),
        }

    @preset_property
    def leiden() -> Mapping[Preset, LeidenPreset]:
        """Settings for :func:`~scanpy.tl.leiden`."""  # noqa: D401
        return {
            Preset.ScanpyV1: LeidenPreset(flavor="leidenalg", directed=None),
            Preset.ScanpyV2Preview: LeidenPreset(
                flavor="igraph", directed=frozenset({"igraph", "leidenalg"})
            ),
        }

    @contextmanager
    @doctest_needs("igraph")
    @doctest_needs("scikit-misc")
    def override(self, preset: Preset) -> Generator[Preset]:
        """Temporarily override :attr:`scanpy.settings.preset`.

        >>> import scanpy as sc
        >>> sc.settings.preset = sc.Preset.ScanpyV1
        >>> with sc.settings.preset.override(sc.Preset.ScanpyV2Preview):
        ...     sc.settings.preset
        <Preset.ScanpyV2Preview: 'scanpy-v2-preview'>
        >>> sc.settings.preset
        <Preset.ScanpyV1: 'scanpy-v1'>
        """
        from scanpy import settings

        settings.preset = preset
        try:
            yield self
        finally:
            settings.preset = self

    def check(self) -> Self:
        """Check if requirements for preset are met."""
        match self:
            case self.ScanpyV2Preview:
                if not (missing := _missing_scanpy2_deps()):
                    return self
                missing_str = ", ".join(f"‘{m.name}’" for m in missing)
                msg = (
                    f"Setting preset to {Preset.ScanpyV2Preview!r} requires optional "
                    f"dependencies that are not installed: {missing_str}. "
                    "Install them with: pip install `scanpy[scanpy2]`"
                )
                raise ImportError(msg)
            case _:
                return self


def _missing_scanpy2_deps() -> list[Requirement]:
    return [
        r
        for r in map(Requirement, requires("scanpy") or ())
        if (
            r.marker
            and r.marker.evaluate({"extra": "scanpy2"}, "requirement")
            and not _req_satisfied(r)
        )
    ]


def _req_satisfied(req: Requirement) -> bool:
    return (
        canonicalize_name(req.name) in dist_names()
        and version(req.name) in req.specifier
    )


@cache
def dist_names() -> AbstractSet[NormalizedName]:
    return dict.fromkeys(canonicalize_name(d.name) for d in distributions()).keys()


for postprocess in preset_postprocessors:
    postprocess()
del postprocess, preset_postprocessors
