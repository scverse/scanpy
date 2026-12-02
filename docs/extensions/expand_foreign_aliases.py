"""Expand type aliases from other packages when nothing documents them.

`sphinx-autodoc-typehints` links a PEP 695 alias owned by a different top-level package
(e.g. `scanpy_v1_plotting._utils.VBound` in `scanpy.pl.umap`) without falling back to its value,
even though the target may not exist (scanpy-v1-plotting expands its private aliases).
Dropping that branch makes such aliases go through the same deferred choice as aliases of the
documented package: link if the target resolves (e.g. via intersphinx), otherwise expand.
"""

from __future__ import annotations

from functools import wraps
from typing import TYPE_CHECKING

from sphinx_autodoc_typehints._render.annotation import walker

if TYPE_CHECKING:
    from typing import TypeAliasType

    from sphinx.application import Sphinx
    from sphinx.config import Config
    from sphinx.util.typing import ExtensionMetadata


_alias_crossref = walker.alias_crossref


@wraps(_alias_crossref)
def alias_crossref(annotation: TypeAliasType, config: Config) -> str | None:
    """Like the original, but defer the choice for aliases of other packages."""
    crossref = _alias_crossref(annotation, config)
    # `:py:type:` is a target the py domain knows, `:py:obj:` the unconditional cross-package link
    return (
        None if crossref is not None and crossref.startswith(":py:obj:") else crossref
    )


def setup(app: Sphinx) -> ExtensionMetadata:
    """Patch `sphinx-autodoc-typehints`’ alias rendering."""
    app.setup_extension("sphinx_autodoc_typehints")
    walker.alias_crossref = alias_crossref
    return dict(parallel_read_safe=True)
