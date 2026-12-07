from __future__ import annotations

from enum import Enum, auto
from functools import cache
from importlib.metadata import distributions, requires, version
from typing import TYPE_CHECKING

import pytest
from packaging.requirements import Requirement
from packaging.utils import canonicalize_name

if TYPE_CHECKING:
    from collections.abc import Set as AbstractSet

    from packaging.utils import NormalizedName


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


class QuietMarkDecorator(pytest.MarkDecorator):
    def __init__(self, mark: pytest.Mark) -> None:
        super().__init__(mark, _ispytest=True)


class needs(QuietMarkDecorator, Enum):  # noqa: N801
    """Pytest skip marker evaluated at module import.

    This allows us to see the amount of skipped tests at the start of a test run.
    :func:`pytest.importorskip` skips tests after they started running.
    """

    # _generate_next_value_ needs to come before members
    @staticmethod
    def _generate_next_value_(
        name: str, start: int, count: int, last_values: list[str]
    ) -> str:
        """Distribution name for matching modules."""
        return name.replace("_", "-")

    req: Requirement

    scanpy2 = "scanpy[scanpy2]"
    anndata_acc = "anndata>=0.13.3"
    anndata_uns_acc = "anndata>=0.14"

    colour = "colour-science"
    dask = auto()
    dask_ml = auto()
    fa2 = auto()
    gprofiler = "gprofiler-official"
    jax = auto()
    leidenalg = auto()
    louvain = auto()
    networkit = auto()
    openpyxl = auto()
    igraph = auto()
    pybiomart = auto()
    skimage = "scikit-image"
    skmisc = "scikit-misc"
    zarr = auto()
    illico = auto()
    # external
    bbknn = auto()
    harmony = "harmonyTS"
    harmonypy = auto()
    magic = "magic-impute"
    palantir = auto()
    phate = auto()
    phenograph = auto()
    pypairs = auto()
    samalg = "sc-sam"
    scanorama = auto()
    trimap = auto()
    wishbone = "wishbone-dev"

    def __init__(self, req: str) -> None:
        self.req = Requirement(req)
        reason = self.skip_reason
        dec = pytest.mark.skipif(bool(reason), reason=reason or "")
        super().__init__(dec.mark)

    @property
    def skip_reason(self) -> str | None:
        if self._name_ == "scanpy2":
            if not (missing := _missing_scanpy2_deps()):
                return None
            return f"scanpy 2 deps missing: {', '.join(map(str, missing))}"

        if (
            canonicalize_name(self.req.name) in dist_names()
            and version(self.req.name) in self.req.specifier
        ):
            return None
        return f"needs `{self.req}`"
