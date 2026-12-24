from __future__ import annotations

from functools import partial
from inspect import signature
from typing import TYPE_CHECKING

import anndata
import numpy as np
import pytest
from anndata import AnnData
from scipy import sparse
from sklearn.metrics import pairwise_distances
from sklearn.neighbors import KNeighborsTransformer, RadiusNeighborsTransformer

import scanpy as sc
from scanpy import Neighbors
from scanpy._compat import CSBase
from scanpy.neighbors import refine, search
from scanpy.neighbors._common import (
    _get_indices_distances_from_rect_matrix,
    _get_indices_distances_from_sparse_matrix,
)
from scanpy.neighbors._v2._graph import _knn_graph
from scanpy.neighbors._v2._refine import _umap_csr
from testing.scanpy._helpers.data import pbmc68k_reduced
from testing.scanpy._pytest.marks import needs

if TYPE_CHECKING:
    from collections.abc import Callable
    from pathlib import Path
    from typing import Literal

    from pytest_mock import MockerFixture

    from scanpy.get._types import RepAcc
    from scanpy.neighbors._types import _Method

if TYPE_CHECKING or hasattr(anndata, "acc"):
    from anndata.acc import A


# the input data
X = [[1, 0], [3, 0], [5, 6], [0, 4]]
n_neighbors = 3  # includes data points themselves

# distances
distances_euclidean = [
    [0.0, 2.0, 0.0, 4.123105525970459],
    [2.0, 0.0, 0.0, 5.0],
    [0.0, 6.324555397033691, 0.0, 5.385164737701416],
    [4.123105525970459, 5.0, 0.0, 0.0],
]

distances_euclidean_all = [
    [0.0, 2.0, 7.211102485656738, 4.123105525970459],
    [2.0, 0.0, 6.324555397033691, 5.0],
    [7.211102485656738, 6.324555397033691, 0.0, 5.385164737701416],
    [4.123105525970459, 5.0, 5.385164737701416, 0.0],
]


# umap "kernel" – only knn results
connectivities_umap = [
    [0.0, 1.0, 0.0, 1.0],
    [1.0, 0.0, 0.5849691143165735, 0.8277419907567016],
    [0.0, 0.5849691143165735, 0.0, 1.0],
    [1.0, 0.8277419907567016, 1.0, 0.0],
]

transitions_sym_umap = [
    [0.0, 0.4818987107873648, 0.0, 0.3951883393150153],
    [0.48189871078736474, 0.0, 0.3594582764005241, 0.24216345431293487],
    [0.0, 0.3594582764005241, 0.0, 0.5039226836320637],
    [0.39518833931501524, 0.24216345431293487, 0.5039226836320637, 0.0],
]

transitions_umap = [
    [0.0, 0.5395987596963403, 0.0, 0.4604012403036599],
    [0.430368608684738, 0.0, 0.3176747629691457, 0.2519566283461165],
    [0.0, 0.40673754271561435, 0.0, 0.5932624572843856],
    [0.33921243006981133, 0.23275092618009624, 0.42803664375009237, 0.0],
]


# gauss kernel [diffmap, dpt] – knn and dense results
connectivities_gauss_knn = [
    [0.0, 0.8466368913650513, 0.0, 0.5660185813903809],
    [0.8466368913650513, 0.0, 0.4223647117614746, 0.4902938902378082],
    [0.0, 0.4223647117614746, 0.0, 0.5840492248535156],
    [0.5660185813903809, 0.4902938902378082, 0.5840492248535156, 0.0],
]

connectivities_gauss_noknn = [
    [1.0, 0.676927387714386, 0.024883469566702843, 0.1962655782699585],
    [0.676927387714386, 1.0, 0.08414449542760849, 0.1353352814912796],
    [0.024883469566702843, 0.08414449542760849, 1.0, 0.16558068990707397],
    [0.1962655782699585, 0.1353352814912796, 0.16558068990707397, 1.0],
]

transitions_sym_gauss_knn = [
    [0.0, 0.5146393179893494, 0.0, 0.36445462703704834],
    [0.5146393179893494, 0.0, 0.3581143319606781, 0.2239987552165985],
    [0.0, 0.3581143319606781, 0.0, 0.5245543718338013],
    [0.36445462703704834, 0.2239987552165985, 0.5245543718338013, 0.0],
]

transitions_sym_gauss_noknn = [
    [
        0.5093212127685547,
        0.34393802285194397,
        0.016115963459014893,
        0.11607448011636734,
    ],
    [0.34393805265426636, 0.506855845451355, 0.054364752024412155, 0.07984541356563568],
    [
        0.016115965321660042,
        0.054364752024412155,
        0.8235670328140259,
        0.12452481687068939,
    ],
    [0.11607448011636734, 0.07984541356563568, 0.1245248094201088, 0.6867417693138123],
]

transitions_gauss_knn = [
    [0.0, 0.5824036598205566, 0.0, 0.4175964295864105],
    [0.4547595679759979, 0.0, 0.3184431493282318, 0.22679725289344788],
    [0.0, 0.4027276933193207, 0.0, 0.5972723364830017],
    [0.3180755078792572, 0.22123482823371887, 0.46068981289863586, 0.0],
]

transitions_gauss_noknn = [
    [0.5093212127685547, 0.3450769782066345, 0.01887294091284275, 0.12672874331474304],
    [0.34280285239219666, 0.506855845451355, 0.06345486640930176, 0.08688655495643616],
    [0.01376173086464405, 0.04657683148980141, 0.8235670328140259, 0.11609435081481934],
    [0.10631592571735382, 0.07337487488985062, 0.13356748223304749, 0.6867417693138123],
]


# jaccard kernel – only knn results
connectivities_jaccard = [
    [0.0, 0.3333333333333333, 0.0, 0.3333333333333333],
    [0.3333333333333333, 0.0, 0.16666666666666666, 0.3333333333333333],
    [0.0, 0.16666666666666666, 0.0, 0.16666666666666666],
    [0.3333333333333333, 0.3333333333333333, 0.16666666666666666, 0.0],
]

transitions_sym_jaccard = [
    [0.0, 0.4225771273642583, 0.0, 0.4225771273642583],
    [0.4225771273642583, 0.0, 0.4225771273642583, 0.2857142857142857],
    [0.0, 0.4225771273642583, 0.0, 0.4225771273642583],
    [0.4225771273642583, 0.2857142857142857, 0.4225771273642583, 0.0],
]

transitions_jaccard = [
    [0.0, 0.5, 0.0, 0.5],
    [0.35714285714285715, 0.0, 0.35714285714285715, 0.2857142857142857],
    [0.0, 0.5, 0.0, 0.5],
    [0.35714285714285715, 0.2857142857142857, 0.35714285714285715, 0.0],
]


def get_neighbors() -> Neighbors:
    return Neighbors(AnnData(np.array(X)))


@pytest.fixture
def neigh() -> Neighbors:
    return get_neighbors()


@pytest.mark.parametrize("method", ["umap", "gauss", "jaccard"])
def test_distances_euclidean(
    mocker: MockerFixture, neigh: Neighbors, method: Literal["umap", "gauss", "jaccard"]
):
    """Umap, gauss, and jaccard behave the same for distances.

    They call pynndescent for large data.
    """
    from pynndescent import NNDescent

    # When trying to compress a too-small index, pynndescent complains
    mocker.patch.object(NNDescent, "compress_index", return_val=None)

    neigh.compute_neighbors(n_neighbors, method=method)
    np.testing.assert_allclose(neigh.distances.toarray(), distances_euclidean)


@pytest.mark.parametrize(
    ("transformer", "knn"),
    [
        # knn=False trivially returns all distances
        pytest.param(None, False, id="knn=False"),
        # pynndescent returns all distances when data is so small
        pytest.param(
            "pynndescent",
            True,
            id="pynndescent",
            # TODO: remove once https://github.com/lmcinnes/pynndescent/issues/286 is fixed
            marks=pytest.mark.filterwarnings(
                "ignore:Failed to correctly find n_neighbors:UserWarning"
            ),
        ),
        # Explicit brute force also returns all distances
        pytest.param(
            KNeighborsTransformer(n_neighbors=n_neighbors, algorithm="brute"),
            True,
            id="sklearn",
        ),
    ],
)
def test_distances_all(neigh: Neighbors, transformer, knn):
    neigh.compute_neighbors(
        n_neighbors, transformer=transformer, method="gauss", knn=knn
    )
    dists = (
        neigh.distances.toarray()
        if isinstance(neigh.distances, CSBase)
        else neigh.distances
    )
    np.testing.assert_allclose(dists, distances_euclidean_all)


@pytest.mark.parametrize(
    ("method", "conn", "trans", "trans_sym"),
    [
        pytest.param(
            "umap",
            connectivities_umap,
            transitions_umap,
            transitions_sym_umap,
            id="umap",
        ),
        pytest.param(
            "gauss",
            connectivities_gauss_knn,
            transitions_gauss_knn,
            transitions_sym_gauss_knn,
            id="gauss",
        ),
        pytest.param(
            "jaccard",
            connectivities_jaccard,
            transitions_jaccard,
            transitions_sym_jaccard,
            id="jaccard",
        ),
    ],
)
def test_connectivities_euclidean(neigh: Neighbors, method, conn, trans, trans_sym):
    neigh.compute_neighbors(n_neighbors, method=method)
    np.testing.assert_allclose(neigh.connectivities.toarray(), conn)
    neigh.compute_transitions()
    np.testing.assert_allclose(neigh.transitions_sym.toarray(), trans_sym, rtol=1e-5)
    np.testing.assert_allclose(neigh.transitions.toarray(), trans, rtol=1e-5)


def test_gauss_noknn_connectivities_euclidean(neigh):
    neigh.compute_neighbors(n_neighbors, method="gauss", knn=False)
    np.testing.assert_allclose(neigh.connectivities, connectivities_gauss_noknn)
    neigh.compute_transitions()
    np.testing.assert_allclose(
        neigh.transitions_sym, transitions_sym_gauss_noknn, rtol=1e-5
    )
    np.testing.assert_allclose(neigh.transitions, transitions_gauss_noknn, rtol=1e-5)


def test_metrics_argument():
    no_knn_euclidean = get_neighbors()
    no_knn_euclidean.compute_neighbors(
        n_neighbors, method="gauss", knn=False, metric="euclidean"
    )
    no_knn_manhattan = get_neighbors()
    no_knn_manhattan.compute_neighbors(
        n_neighbors, method="gauss", knn=False, metric="manhattan"
    )
    assert not np.allclose(no_knn_euclidean.distances, no_knn_manhattan.distances)


@pytest.fixture
def adata_pca() -> AnnData:
    rng = np.random.default_rng(0)
    adata = AnnData(rng.standard_normal((30, 300)).astype(np.float32))
    sc.pp.pca(adata)
    return adata


@needs.anndata_acc
def test_use_rep_argument(adata_pca: AnnData):
    neigh_pca = Neighbors(adata_pca)
    neigh_pca.compute_neighbors(n_pcs=5, use="obsm.X_pca")
    neigh_none = Neighbors(adata_pca)
    neigh_none.compute_neighbors(n_pcs=5, use=None)
    np.testing.assert_allclose(
        neigh_pca.distances.toarray(), neigh_none.distances.toarray()
    )


@needs.anndata_acc
@pytest.mark.parametrize(
    ("acc", "legacy"),
    [
        pytest.param(lambda: A.X, "X", id="X"),
        pytest.param(lambda: A.obsm["X_pca"], "X_pca", id="obsm"),
    ],
)
def test_use_rep_acc(
    adata_pca: AnnData, acc: Callable[[], RepAcc], legacy: str
) -> None:
    """An accessor `use` is equivalent to the legacy `use_rep` string spelling it."""
    expected = adata_pca.copy()
    with pytest.warns(FutureWarning, match=r"argument use_rep is deprecated"):
        sc.pp.neighbors(expected, n_pcs=5, use_rep=legacy)
    sc.pp.neighbors(adata_pca, n_pcs=5, use=acc())
    np.testing.assert_allclose(
        adata_pca.obsp["distances"].toarray(), expected.obsp["distances"].toarray()
    )


@needs.anndata_acc
def test_use_and_use_rep(adata_pca: AnnData) -> None:
    """`use` and `use_rep` are mutually exclusive."""
    with (
        pytest.warns(FutureWarning, match=r"argument use_rep is deprecated"),
        pytest.raises(TypeError, match=r"Pass either `use` or `use_rep`, not both"),
    ):
        sc.pp.neighbors(adata_pca, use=A.obsm["X_pca"], use_rep="X_pca")


@needs.anndata_acc
@pytest.mark.parametrize(
    ("use", "stored"),
    [
        pytest.param(lambda: A.obsm["X_pca"], dict(use_rep="X_pca"), id="obsm"),
        pytest.param(lambda: A.X, dict(use_rep="X"), id="X"),
        pytest.param(lambda: A.layers["l"], dict(layer="l"), id="layer"),
    ],
)
def test_use_stored(
    adata_pca: AnnData,
    tmp_path: Path,
    use: Callable[[], RepAcc],
    stored: dict[str, str],
) -> None:
    """`use` is stored in `.uns` like its predecessors, and understood by readers."""
    adata_pca.layers["l"] = adata_pca.X.copy()
    sc.pp.neighbors(adata_pca, use=use())
    params = adata_pca.uns["neighbors"]["params"]
    assert {k: params[k] for k in ("use_rep", "layer") if k in params} == stored
    adata_pca.write_h5ad(path := tmp_path / "adata.h5ad")
    adata = anndata.read_h5ad(path)
    sc.tl.umap(adata)  # reads `use_rep`/`layer` back out of `.uns`
    sc.tl.ingest(adata.copy(), adata, embedding_method="umap")


@needs.anndata_acc
def test_use_rep_str_is_legacy(subtests: pytest.Subtests, adata_pca: AnnData) -> None:
    """A deprecated `use_rep` string is an `.obsm` key."""
    expected = adata_pca.copy()
    sc.pp.neighbors(expected, use=A.obsm["X_pca"])
    with subtests.test("obsm key"):
        with pytest.warns(FutureWarning, match=r"argument use_rep is deprecated"):
            sc.pp.neighbors(adata_pca, use_rep="X_pca")
        np.testing.assert_allclose(
            adata_pca.obsp["distances"].toarray(), expected.obsp["distances"].toarray()
        )
    with (
        subtests.test("acc spec rejected"),
        pytest.warns(FutureWarning, match=r"argument use_rep is deprecated"),
        pytest.raises(ValueError, match=r"Did not find obsm\.X_pca"),
    ):
        sc.pp.neighbors(adata_pca, use_rep="obsm.X_pca")


@needs.anndata_acc
@pytest.mark.parametrize(
    ("arg", "value", "exc_type", "match"),
    [
        pytest.param(
            "use",
            lambda: A.varm["PCs"],
            ValueError,
            "aligned to `obs`",
            id="not-obs-aligned",
        ),
        pytest.param(
            "use_rep",
            lambda: "nonexistent",
            ValueError,
            "Did not find nonexistent",
            id="missing",
        ),
        pytest.param(
            "use",
            lambda: "nonexistent",
            ValueError,
            "Cannot parse accessor",
            id="unparsable",
        ),
        pytest.param(
            "use",
            lambda: 1.0,
            TypeError,
            "must be a `LayerAcc`",
            id="wrong-type",
        ),
    ],
)
@pytest.mark.filterwarnings("ignore:.*use_rep is deprecated:FutureWarning")
def test_use_rep_invalid(
    adata_pca: AnnData,
    arg: Literal["use", "use_rep"],
    value: Callable[[], object],
    exc_type: type[Exception],
    match: str,
) -> None:
    """Invalid `use`/`use_rep` arguments are refused with a message saying why."""
    with pytest.raises(exc_type, match=match):
        sc.pp.neighbors(adata_pca, **{arg: value()})  # type: ignore[arg-type]


@pytest.mark.parametrize("conv", [sparse.csr_matrix.toarray, sparse.csr_matrix])  # noqa: TID251
def test_restore_n_neighbors(neigh, conv):
    neigh.compute_neighbors(n_neighbors, method="gauss")

    ad = AnnData(np.array(X))
    # Allow deprecated usage for now
    ad.uns["neighbors"] = dict(connectivities=conv(neigh.connectivities))
    neigh_restored = Neighbors(ad)
    assert neigh_restored.n_neighbors == 1


def test_neighbors_distance_equivalence() -> None:
    adata = pbmc68k_reduced()
    adata_d = adata.copy()

    sc.pp.neighbors(adata)
    # reusing the same distances
    sc.pp.neighbors(adata_d, distances=adata.obsp["distances"])

    np.testing.assert_allclose(
        adata.obsp["connectivities"].toarray(),
        adata_d.obsp["connectivities"].toarray(),
        rtol=1e-5,
    )
    np.testing.assert_allclose(
        adata.obsp["distances"].toarray(),
        adata_d.obsp["distances"].toarray(),
        rtol=1e-5,
    )
    p, p_d = (ad.uns["neighbors"]["params"].copy() for ad in (adata, adata_d))
    assert p.pop("metric") == "euclidean"
    assert p_d.pop("metric") is None
    assert p == p_d


def test_indices_distances_non_constant_neighbors() -> None:
    """A kNN matrix with varying neighbor counts falls back to the per-row path."""
    dist = np.array(
        [
            [0, 1, 2, 3, 0],
            [1, 0, 4, 2, 5],
            [2, 4, 0, 0, 3],
            [3, 2, 0, 0, 6],
            [0, 5, 3, 6, 0],
        ],
        dtype=np.float64,
    )
    d = sparse.csr_matrix(dist)  # noqa: TID251

    with pytest.warns(RuntimeWarning, match=r"no constant number of neighbors"):
        indices, distances = _get_indices_distances_from_sparse_matrix(d, 3)

    np.testing.assert_array_equal(
        indices, [[0, 1, 2], [1, 0, 3], [2, 0, 4], [3, 1, 0], [4, 2, 1]]
    )
    np.testing.assert_array_equal(
        distances, [[0, 1, 2], [0, 1, 2], [0, 2, 3], [0, 2, 3], [0, 3, 5]]
    )


def test_indices_distances_rect_matrix_padded() -> None:
    """Rows with varying neighbor counts are padded, then truncated to the closest."""
    rect = np.array(
        [
            [2, 0, 1, 0],
            [0, 3, 1, 2],
            [4, 0, 0, 1],
        ],
        dtype=np.float64,
    )
    d = sparse.csr_matrix(rect)  # noqa: TID251

    indices, distances = _get_indices_distances_from_rect_matrix(d, 2)

    np.testing.assert_array_equal(indices, [[2, 0], [2, 3], [3, 0]])
    np.testing.assert_array_equal(distances, [[1, 2], [1, 2], [1, 4]])


@needs.scanpy2
@pytest.mark.parametrize(
    ("refine", "method"),
    [("umap", "umap"), ("gauss", "gauss"), ("phenograph", "jaccard")],
)
def test_v2_matches_v1(refine: str, method: _Method) -> None:
    """V2 `n_neighbors` excludes the observation itself; the graphs are the same."""
    adata = pbmc68k_reduced()
    v1 = sc.pp.neighbors(adata, 16, transformer="sklearn", method=method, out=True)
    with sc.settings.override(preset=sc.Preset.ScanpyV2Preview):
        v2 = sc.pp.neighbors(
            adata, use="obsm.X_pca", search=search.sklearn(15), refine=refine, out=True
        )
    # the presets’ umap layouts use different kernels since umap-learn 0.6.1
    atol = 1e-5 if refine == "umap" else 1e-6
    for old, new in zip(v1, v2, strict=True):
        np.testing.assert_allclose(old.toarray(), new.toarray(), atol=atol)


@needs.scanpy2
def test_v2_variable_degree() -> None:
    """`search` may find any number of neighbors, and `refine` may be a callable."""
    adata = pbmc68k_reduced()
    d = pairwise_distances(adata.obsm["X_pca"])
    radius = np.median(np.sort(d, axis=1)[:, 10])
    with sc.settings.override(preset=sc.Preset.ScanpyV2Preview):
        res = sc.pp.neighbors(
            adata,
            use="obsm.X_pca",
            search=RadiusNeighborsTransformer(radius=radius),
            refine=lambda d: d.copy(),
            out=True,
        )
    n_found = np.diff(res.distances.indptr)
    np.testing.assert_array_equal(n_found, (d <= radius).sum(axis=1) - 1)
    assert len(np.unique(n_found)) > 1
    assert not res.distances.diagonal().any()
    np.testing.assert_array_equal(res.connectivities.toarray(), res.distances.toarray())


@needs.scanpy2
def test_v2_distances() -> None:
    """Precomputed `distances` give the same graphs as the search they came from."""
    adata = pbmc68k_reduced()
    with sc.settings.override(preset=sc.Preset.ScanpyV2Preview):
        expected = sc.pp.neighbors(adata, use="obsm.X_pca", out=True)
        actual = sc.pp.neighbors(adata, distances=expected.distances, out=True)
        dense = sc.pp.neighbors(
            adata, distances=expected.distances.toarray(), refine=None, out=True
        )
    for e, a in zip(expected, actual, strict=True):
        np.testing.assert_array_equal(e.toarray(), a.toarray())
    # every off-diagonal entry of dense distances is a neighbor
    np.testing.assert_array_equal(np.diff(dense.distances.indptr), adata.n_obs - 1)


@needs.scanpy2
def test_v2_seurat() -> None:
    """Neighbor sets are the k neighbors plus the observation itself; Jaccard; pruned below 1/15."""
    adata = pbmc68k_reduced()
    k = 10
    x = adata.obsm["X_pca"]
    idx = KNeighborsTransformer().fit(x).kneighbors(x, k + 1, return_distance=False)
    sets = sparse.csr_array(  # noqa: TID251
        (np.ones(idx.size), idx.ravel(), np.arange(0, idx.size + 1, k + 1)),
        shape=(adata.n_obs,) * 2,
    )
    shared = (sets @ sets.T).toarray()
    expected = shared / (2 * (k + 1) - shared)
    expected[expected < 1 / 15] = 0
    np.fill_diagonal(expected, 0)
    with sc.settings.override(preset=sc.Preset.ScanpyV2Preview):
        res = sc.pp.neighbors(
            adata, use="obsm.X_pca", search=search.sklearn(k), refine="seurat", out=True
        )
    np.testing.assert_allclose(res.connectivities.toarray(), expected, rtol=1e-6)


@needs.scanpy2
def test_v2_binary() -> None:
    """Each kNN edge, in either direction, has weight 1."""
    adata = pbmc68k_reduced()
    with sc.settings.override(preset=sc.Preset.ScanpyV2Preview):
        res = sc.pp.neighbors(adata, use="obsm.X_pca", refine="binary", out=True)
    edges = res.distances.toarray() > 0
    np.testing.assert_array_equal(res.connectivities.toarray(), edges | edges.T)


def test_pp_dir() -> None:
    """`pp.neighbors` and `pp.bbknn` are chosen by preset on access, and still listed."""
    assert {"bbknn", "neighbors"} <= set(dir(sc.pp))


@needs.scanpy2
def test_v2_no_zero_weights() -> None:
    """Connectivities that are 0 as float32 aren’t stored, as in umap-learn."""
    x = pbmc68k_reduced().obsm["X_pca"]
    adata = AnnData(np.concatenate([x[:50]] * 4 + [x[50:200]]))  # with duplicates
    with sc.settings.override(preset=sc.Preset.ScanpyV2Preview):
        binary, umap = (
            sc.pp.neighbors(
                adata, use="X", search=search.sklearn(5), refine=refine, out=True
            )
            for refine in ["binary", "umap"]
        )
    assert umap.connectivities.data.all()
    assert umap.connectivities.nnz < binary.connectivities.nnz
    np.testing.assert_array_equal(np.diff(umap.distances.indptr), 5)


@needs.scanpy2
def test_v2_refine_none() -> None:
    """`refine=None` skips refining: only the kNN distances are written."""
    adata = pbmc68k_reduced()
    del adata.obsp["connectivities"], adata.obsp["distances"]
    with sc.settings.override(preset=sc.Preset.ScanpyV2Preview):
        sc.pp.neighbors(adata, use="obsm.X_pca", refine=None)
    assert set(adata.obsp) == {"distances"}
    assert "connectivities_key" not in adata.uns["neighbors"]


@needs.scanpy2
@pytest.mark.parametrize(
    "kwargs",
    [
        dict(local_connectivity=2.5, set_op_mix_ratio=0.3),
        dict(apply_set_operations=False),
    ],
)
def test_v2_umap_options(kwargs: dict[str, object]) -> None:
    """The options are those of `umap.umap_.fuzzy_simplicial_set`."""
    from umap.umap_ import fuzzy_simplicial_set

    x = pbmc68k_reduced().obsm["X_pca"]
    k = 15
    dist, idx = KNeighborsTransformer().fit(x).kneighbors(x, k + 1)
    dist[:, 0] = 0  # the observation itself
    expected = fuzzy_simplicial_set(
        x, k + 1, None, "euclidean", knn_indices=idx, knn_dists=dist, **kwargs
    )[0].toarray()
    np.fill_diagonal(expected, 0)
    with sc.settings.override(preset=sc.Preset.ScanpyV2Preview):
        res = sc.pp.neighbors(
            AnnData(x),
            use="X",
            search=search.sklearn(k),
            refine=partial(refine.umap, **kwargs),
            out=True,
        )
    np.testing.assert_allclose(res.connectivities.toarray(), expected, atol=1e-5)
    # the path for observations with any number of neighbors agrees
    defaults = {
        name: p.default
        for name, p in signature(refine.umap).parameters.items()
        if p.default is not p.empty
    }
    general = _umap_csr(_knn_graph(res.distances), **(defaults | kwargs))
    np.testing.assert_allclose(general.toarray(), expected, atol=1e-5)


@needs.scanpy2
def test_v2_phenograph_symmetrize() -> None:
    """Both directions of an edge are averaged or multiplied, or kept directed."""
    adata = pbmc68k_reduced()
    graphs = {}
    with sc.settings.override(preset=sc.Preset.ScanpyV2Preview):
        for symmetrize in ["mean", "product", None]:
            graphs[symmetrize] = sc.pp.neighbors(
                adata,
                use="obsm.X_pca",
                refine=partial(refine.phenograph, symmetrize=symmetrize),
                out=True,
            )
    directed = graphs[None].connectivities.toarray()
    assert not directed[graphs[None].distances.toarray() == 0].any()
    assert (directed != directed.T).any()
    np.testing.assert_allclose(
        graphs["mean"].connectivities.toarray(), (directed + directed.T) / 2, rtol=1e-6
    )
    np.testing.assert_allclose(
        graphs["product"].connectivities.toarray(), directed * directed.T, rtol=1e-6
    )

    # tools reading the stored graph know that it’s directed
    with sc.settings.override(preset=sc.Preset.ScanpyV2Preview):
        sc.pp.neighbors(
            adata,
            use="obsm.X_pca",
            refine=partial(refine.phenograph, symmetrize=None),
        )
    labels = adata.obs["bulk_labels"].to_numpy()
    assert sc.metrics.modularity(adata, labels) == pytest.approx(
        sc.metrics.modularity(directed, labels, is_directed=True)
    )


@needs.scanpy2
def test_v2_settings_in_uns(tmp_path: Path) -> None:
    """The settings of `search` and of a partial `refine` are stored in `.uns`."""
    adata = pbmc68k_reduced()
    with sc.settings.override(preset=sc.Preset.ScanpyV2Preview):
        sc.pp.neighbors(
            adata,
            use="obsm.X_pca",
            search=search.sklearn(10, metric="cosine"),
            refine=partial(refine.umap, local_connectivity=2),
        )
    params = adata.uns["neighbors"]["params"]
    assert params["search"] == "sklearn.neighbors._graph.KNeighborsTransformer"
    assert params["search_params"]["n_neighbors"] == 10
    assert params["metric"] == params["search_params"]["metric"] == "cosine"
    assert params["refine"] == "umap"
    assert params["refine_params"] == dict(local_connectivity=2)
    adata.write_h5ad(tmp_path / "adata.h5ad")


@needs.scanpy2
@pytest.mark.parametrize(
    ("kwargs", "error", "pattern"),
    [
        pytest.param({}, TypeError, r"Pass `use`", id="no_use"),
        pytest.param(
            dict(use="obsm.X_pca", search="nope"),
            ValueError,
            r"`search` needs to be one of",
            id="search",
        ),
        pytest.param(
            dict(use="obsm.X_pca", refine="nope"),
            ValueError,
            r"`refine` needs to be one of",
            id="refine",
        ),
        pytest.param(
            dict(use="obsm.X_pca", refine=partial(refine.phenograph, symmetrize="x")),
            ValueError,
            r"`symmetrize` needs to be",
            id="symmetrize",
        ),
        pytest.param(
            dict(use="obsm.X_pca", distances=np.zeros((700, 700))),
            TypeError,
            r"can’t be passed if `distances` are given",
            id="use_and_distances",
        ),
        pytest.param(
            dict(distances=np.zeros((3, 3))),
            ValueError,
            r"`distances` need to have shape \(700, 700\)",
            id="distances_shape",
        ),
    ],
)
def test_v2_errors(kwargs: dict, error: type[Exception], pattern: str) -> None:
    adata = pbmc68k_reduced()
    sc.settings.preset = sc.Preset.ScanpyV2Preview
    with pytest.raises(error, match=pattern):
        sc.pp.neighbors(adata, **kwargs)
