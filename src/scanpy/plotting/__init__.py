"""Plotting functions and classes."""

from __future__ import annotations

import importlib
from typing import TYPE_CHECKING

from ._common import dot_area

if TYPE_CHECKING:
    from types import ModuleType
    from typing import Any

    from ._v2 import *  # noqa: F403


__all__ = ["dot_area"]


def _backend() -> ModuleType:
    from scanpy._settings import Preset, settings

    # lazy: scanpy_v1_plotting imports scanpy
    return importlib.import_module(
        "scanpy.plotting._v2"
        if settings.preset is Preset.ScanpyV2Preview
        else "scanpy_v1_plotting"
    )


def __dir__() -> list[str]:
    return sorted(set(_backend().__all__) | set(__all__))


def __getattr__(name: str) -> Any:
    # introspection (e.g. `annotate_doc_types` during `import scanpy`) must not trigger the backend import
    if name.startswith("__"):
        msg = f"module 'scanpy.plotting' has no attribute {name!r}"
        raise AttributeError(msg)
    try:
        return getattr(_backend(), name)
    except AttributeError:
        msg = f"module 'scanpy.plotting' has no attribute {name!r}"
        raise AttributeError(msg) from None
