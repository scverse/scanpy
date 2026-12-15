from __future__ import annotations

import numpy as np
import pytest

import scanpy as sc
from testing.scanpy._helpers.data import pbmc68k_reduced
from testing.scanpy._pytest.marks import needs

pytestmark = [needs.igraph]


@pytest.mark.parametrize(
    "path",
    [
        pytest.param(("paga",), id="default"),
        pytest.param(("nested", "mine"), marks=needs.anndata_uns_acc, id="acc"),
    ],
)
def test_paga_out(path: tuple[str, ...]) -> None:
    """`out=True` returns what’d be written to the default or `out=A.uns[…]`."""
    pbmc = pbmc68k_reduced()
    pbmc.uns.pop("paga", None)
    res = sc.tl.paga(pbmc, groups="bulk_labels", out=True)
    assert "paga" not in pbmc.uns
    assert res.keys() == {"connectivities", "connectivities_tree", "sizes", "groups"}
    if path == ("paga",):
        sc.tl.paga(pbmc, groups="bulk_labels")
    else:
        from anndata.acc import A

        pbmc.uns["nested"] = {}
        sc.tl.paga(pbmc, groups="bulk_labels", out=A.uns["nested"]["mine"])
        assert "paga" not in pbmc.uns
    written = pbmc.uns
    for k in path:
        written = written[k]
    np.testing.assert_array_equal(pbmc.uns["bulk_labels_sizes"], res["sizes"])
    np.testing.assert_array_equal(
        written["connectivities"].toarray(), res["connectivities"].toarray()
    )
