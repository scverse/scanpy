from __future__ import annotations

import numpy as np

import scanpy as sc
from testing.scanpy._helpers.data import pbmc68k_reduced
from testing.scanpy._pytest.marks import needs

pytestmark = [needs.igraph]


def test_paga_out() -> None:
    """`out=True` returns what’d be written."""
    pbmc = pbmc68k_reduced()
    pbmc.uns.pop("paga", None)
    res = sc.tl.paga(pbmc, groups="bulk_labels", out=True)
    assert "paga" not in pbmc.uns
    assert res.keys() == {"connectivities", "connectivities_tree", "sizes", "groups"}
    sc.tl.paga(pbmc, groups="bulk_labels")
    np.testing.assert_array_equal(pbmc.uns["bulk_labels_sizes"], res["sizes"])
    np.testing.assert_array_equal(
        pbmc.uns["paga"]["connectivities"].toarray(), res["connectivities"].toarray()
    )
