"""External preprocessing and analysis tools and their plotting."""

from __future__ import annotations

import sys

from scanpy_v1_plotting import external as pl

from .. import _utils
from . import exporting, pp, tl

sys.modules[f"{__name__}.pl"] = pl
_utils.annotate_doc_types(sys.modules[__name__], "scanpy")
del sys, _utils

__all__ = ["exporting", "pl", "pp", "tl"]
