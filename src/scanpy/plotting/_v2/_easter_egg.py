from __future__ import annotations

import holoviews as hv

from .._common import dog_image


def dogplot(*_, **__) -> hv.RGB:
    """Show who’s a good boy."""
    return hv.RGB(dog_image()).opts(xaxis=None, yaxis=None)
