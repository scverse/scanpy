from __future__ import annotations

import warnings
from functools import partial
from itertools import combinations
from string import ascii_letters
from typing import TYPE_CHECKING

import anndata
import numpy as np
import pandas as pd
import pytest
import threadpoolctl
from anndata import AnnData
from scipy import sparse

import scanpy as sc
from scanpy.metrics import modularity
from testing.scanpy._helpers.data import pbmc3k, pbmc68k_reduced
from testing.scanpy._pytest.marks import needs
from testing.scanpy._pytest.params import ARRAY_TYPES

if TYPE_CHECKING:
    from collections.abc import Callable, Generator

if TYPE_CHECKING or hasattr(anndata, "acc"):
    from anndata.acc import A


@pytest.fixture(scope="session", params=[sc.metrics.gearys_c, sc.metrics.morans_i])
def metric(request: pytest.FixtureRequest):
    return request.param


@pytest.fixture(params=["single-threaded", "multi-threaded"])
def _threading(request: pytest.FixtureRequest) -> Generator[None]:
    if request.param == "single-threaded":
        with threadpoolctl.threadpool_limits(limits=1):
            yield
    elif request.param == "multi-threaded":
        yield


@pytest.mark.usefixtures("_threading")
def test_consistency(metric) -> None:
    pbmc = pbmc68k_reduced()
    g = pbmc.obsp["connectivities"]
    equality_check = partial(np.testing.assert_allclose, atol=1e-11)

    # This can fail
    equality_check(
        metric(g, pbmc.obs["percent_mito"]),
        metric(g, pbmc.obs["percent_mito"]),
    )
    equality_check(  # Test that series and vectors return same value
        metric(g, pbmc.obs["percent_mito"]),
        metric(g, pbmc.obs["percent_mito"].values),
    )


@needs.anndata_acc
@pytest.mark.usefixtures("_threading")
def test_consistency_use(metric) -> None:
    """Selecting `vals` via an accessor matches passing the same array directly."""
    pbmc = pbmc68k_reduced()
    pbmc.layers["raw"] = pbmc.raw.X.copy()
    g = pbmc.obsp["connectivities"]
    equality_check = partial(np.testing.assert_allclose, atol=1e-11)

    equality_check(
        metric(pbmc, "obsm.X_pca"),
        metric(g, pbmc.obsm["X_pca"].T),
    )
    equality_check(
        metric(pbmc, A.obs["percent_mito"]),
        metric(g, pbmc.obs["percent_mito"]),
    )

    all_genes = metric(pbmc, "layers.raw")
    first_gene = metric(pbmc, A.layers["raw"][:, pbmc.var_names[0]])
    np.testing.assert_allclose(all_genes[0], first_gene, rtol=1e-9)

    # Test that results are similar for sparse and dense reps of same data
    equality_check(
        metric(pbmc, "layers.raw"),
        metric(g, pbmc.layers["raw"].T.toarray()),
    )


@needs.anndata_acc
def test_vals_array(metric) -> None:
    """Passing `vals` as an array with an `AnnData` matches passing an accessor."""
    pbmc = pbmc68k_reduced()
    expected = metric(pbmc, A.obs["percent_mito"])
    np.testing.assert_allclose(metric(pbmc, pbmc.obs["percent_mito"]), expected)


@pytest.mark.parametrize(
    ("metric", "size", "expected"),
    [
        pytest.param(sc.metrics.gearys_c, 30, 0.0, id="gearys_c"),
        pytest.param(sc.metrics.morans_i, 50, 1.0, id="morans_i"),
    ],
)
def test_correctness(metric, size, expected) -> None:
    rng = np.random.default_rng()

    # Test case with perfectly seperated groups
    connected = np.zeros(100)
    connected[rng.choice(100, size=size, replace=False)] = 1
    graph = np.zeros((100, 100))
    graph[np.ix_(connected.astype(bool), connected.astype(bool))] = 1
    graph[np.ix_(~connected.astype(bool), ~connected.astype(bool))] = 1
    graph = sparse.csr_matrix(graph)  # noqa: TID251

    np.testing.assert_equal(metric(graph, connected), expected)
    np.testing.assert_equal(
        metric(graph, connected),
        metric(graph, sparse.csr_matrix(connected)),  # noqa: TID251
    )


@pytest.mark.parametrize(
    "sparse_cls",
    [
        pytest.param(sparse.csr_matrix, id="csr_matrix"),  # noqa: TID251
        pytest.param(sparse.csr_array, id="csr_array"),  # noqa: TID251
        pytest.param(sparse.csc_matrix, id="csc_matrix"),  # noqa: TID251
    ],
)
def test_gearys_c_sparse_large_offset(sparse_cls) -> None:
    """Regression test for scverse/scanpy#4655 (catastrophic cancellation in sparse denom)."""
    graph = sparse.csr_matrix([[0.0, 1.0, 0.0], [1.0, 0.0, 1.0], [0.0, 1.0, 0.0]])  # noqa: TID251

    # Large constant offset relative to spread (exact #4655 repro: C == 0.5)
    vals_offset = np.array([[100000001.0, 100000002.0, 100000003.0]])
    res_dense = sc.metrics.gearys_c(graph, vals_offset)
    res_sparse = sc.metrics.gearys_c(graph, sparse_cls(vals_offset))
    np.testing.assert_allclose(res_dense, [0.5])
    np.testing.assert_allclose(res_sparse, res_dense)

    # Sparse vector with implicit zeros and large offset, plus explicit stored zero
    vals_sparse = np.array([[1e8, 0.0, 1e8 + 2.0]])
    expected_sparse = sc.metrics.gearys_c(graph, vals_sparse)
    np.testing.assert_allclose(
        sc.metrics.gearys_c(graph, sparse_cls(vals_sparse)), expected_sparse
    )
    csr_explicit_zero = sparse.csr_matrix(  # noqa: TID251
        (np.array([1e8, 0.0, 1e8 + 2.0]), np.array([0, 1, 2]), np.array([0, 3])),
        shape=(1, 3),
    )
    np.testing.assert_allclose(
        sc.metrics.gearys_c(graph, csr_explicit_zero), expected_sparse
    )

    # Constant large-offset vector matches dense NaN behavior
    vals_const = np.array([[1e8, 1e8, 1e8], [1e8 + 0.1, 1e8 + 0.1, 1e8 + 0.1]])
    with pytest.warns(
        UserWarning, match=r"2 variables were constant, will return nan for these"
    ):
        const_dense = sc.metrics.gearys_c(graph, vals_const)
    with pytest.warns(
        UserWarning, match=r"2 variables were constant, will return nan for these"
    ):
        const_sparse = sc.metrics.gearys_c(graph, sparse_cls(vals_const))
    np.testing.assert_array_equal(const_dense, [np.nan, np.nan])
    np.testing.assert_array_equal(const_sparse, const_dense)


@pytest.mark.usefixtures("_threading")
@pytest.mark.parametrize(
    "array_type", [*ARRAY_TYPES, pytest.param(sparse.coo_matrix, id="scipy_coo")]
)
def test_graph_metrics_w_constant_values(
    request: pytest.FixtureRequest, metric, array_type
) -> None:
    if "dask" in array_type.__name__:
        reason = "DaskArray not yet supported"
        request.applymarker(pytest.mark.xfail(reason=reason))

    rng = np.random.default_rng()

    # https://github.com/scverse/scanpy/issues/1806
    pbmc = pbmc68k_reduced()
    x_t = pbmc.raw.X.T.copy()
    g = pbmc.obsp["connectivities"].copy()
    equality_check = partial(np.testing.assert_allclose, atol=1e-11)

    const_inds = rng.choice(x_t.shape[0], 10, replace=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", sparse.SparseEfficiencyWarning)
        x_t_zero_vals = x_t.copy()
        x_t_zero_vals[const_inds, :] = 0
        x_t_zero_vals = array_type(x_t_zero_vals)
        x_t_const_vals = x_t.copy()
        x_t_const_vals[const_inds, :] = 42
        x_t_const_vals = array_type(x_t_const_vals)

    results_full = metric(g, array_type(x_t))
    # TODO: Check for warnings
    with pytest.warns(
        UserWarning, match=r"10 variables were constant, will return nan for these"
    ):
        results_const_zeros = metric(g, x_t_zero_vals)
    with pytest.warns(
        UserWarning, match=r"10 variables were constant, will return nan for these"
    ):
        results_const_vals = metric(g, x_t_const_vals)

    assert not np.isnan(results_full).any()
    equality_check(results_const_zeros, results_const_vals)
    np.testing.assert_array_equal(np.nan, results_const_zeros[const_inds])
    np.testing.assert_array_equal(np.nan, results_const_vals[const_inds])

    non_const_mask = ~np.isin(np.arange(x_t.shape[0]), const_inds)
    equality_check(results_full[non_const_mask], results_const_zeros[non_const_mask])


@needs.anndata_acc
@pytest.mark.parametrize(
    ("graph", "deprecated"),
    [
        pytest.param("foo", "use_graph", id="use_graph"),
        pytest.param("foo", "neighbors_key", id="neighbors_key"),
    ],
)
def test_metrics_graph(metric, graph: str, deprecated: str) -> None:
    """`use` picks the graph, like the deprecated `use_graph`/`neighbors_key`."""
    rng = np.random.default_rng()
    adata = AnnData(rng.normal(size=(10, 20)))
    sc.pp.neighbors(adata, out=A.obsp["foo"])  # also writes `.uns['foo']`
    expected = metric(adata, use=A.obsp["foo"])
    with pytest.warns(FutureWarning, match=rf"argument {deprecated} is deprecated"):
        res = metric(adata, **{deprecated: graph})
    np.testing.assert_allclose(res, expected)
    # only the graph is needed
    adata = AnnData(adata.X, obsp=dict(bar=adata.obsp["foo"]))
    metric(adata, use="obsp.bar")


@needs.anndata_acc
@pytest.mark.filterwarnings("ignore:.*argument (use_graph|neighbors_key) is deprecated")
@pytest.mark.parametrize(
    ("params", "err_cls", "pattern"),
    [
        pytest.param(
            lambda: dict(use_graph="foo", neighbors_key="bar"),
            TypeError,
            r"both",
            id="both",
        ),
        pytest.param(
            lambda: dict(use=A.obsp["foo"], use_graph="foo"),
            TypeError,
            r"only one",
            id="both_use",
        ),
        pytest.param(lambda: dict(use_graph="foo"), KeyError, r"foo", id="no_graph"),
        pytest.param(
            lambda: dict(neighbors_key="bar"),
            ValueError,
            r"pp\.neighbors",
            id="no_key",
        ),
        pytest.param(dict, ValueError, r"pp\.neighbors", id="nothing"),
        pytest.param(lambda: dict(use=A.X), TypeError, r"obsp", id="not_graph"),
    ],
)
def test_metrics_graph_params_errors(
    metric,
    params: Callable[[], dict[str, object]],
    err_cls: type[Exception],
    pattern: str,
) -> None:
    adata = AnnData(shape=(10, 20))
    with pytest.raises(err_cls, match=pattern):
        metric(adata, **params())


def test_confusion_matrix():
    mtx = sc.metrics.confusion_matrix(["a", "b"], ["c", "d"], normalize=False)
    assert mtx.loc["a", "c"] == 1
    assert mtx.loc["a", "d"] == 0
    assert mtx.loc["b", "d"] == 1
    assert mtx.loc["b", "c"] == 0

    mtx = sc.metrics.confusion_matrix(["a", "b"], ["c", "d"], normalize=True)
    assert mtx.loc["a", "c"] == 1.0
    assert mtx.loc["a", "d"] == 0.0
    assert mtx.loc["b", "d"] == 1.0
    assert mtx.loc["b", "c"] == 0.0

    mtx = sc.metrics.confusion_matrix(
        ["a", "a", "b", "b"], ["c", "d", "c", "d"], normalize=True
    )
    assert np.all(mtx == 0.5)


@pytest.mark.flaky(reruns=5)  # possible that #classes > #samples÷2
def test_confusion_matrix_randomized() -> None:
    rng = np.random.default_rng()

    chars = np.array(list(ascii_letters))
    pos = rng.choice(len(chars), size=rng.integers(50, 150))
    a = chars[pos]
    b = rng.permutation(chars)[pos]
    df = pd.DataFrame({"a": a, "b": b})

    pd.testing.assert_frame_equal(
        sc.metrics.confusion_matrix("a", "b", df),
        sc.metrics.confusion_matrix(df["a"], df["b"]),
    )
    pd.testing.assert_frame_equal(
        sc.metrics.confusion_matrix(df["a"].values, df["b"].values),
        sc.metrics.confusion_matrix(a, b),
    )


def test_confusion_matrix_api() -> None:
    rng = np.random.default_rng()

    data = pd.DataFrame({
        "a": rng.integers(5, size=100),
        "b": rng.integers(5, size=100),
    })
    expected = sc.metrics.confusion_matrix(data["a"], data["b"])

    pd.testing.assert_frame_equal(expected, sc.metrics.confusion_matrix("a", "b", data))

    pd.testing.assert_frame_equal(
        expected, sc.metrics.confusion_matrix("a", data["b"], data)
    )

    pd.testing.assert_frame_equal(
        expected, sc.metrics.confusion_matrix(data["a"], "b", data)
    )


@pytest.mark.parametrize("is_directed", [False, True], ids=["undirected", "directed"])
@pytest.mark.parametrize("use_sparse", [False, True], ids=["dense", "sparse"])
@needs.igraph
def test_modularity_sample_structure(*, use_sparse: bool, is_directed: bool) -> None:
    """Sample graph with clear community structure (dense & sparse, directed & undirected)."""
    # 4 node adjacency matrix with two separate 2-node communities
    mat = np.array([
        [1, 1, 0, 0],
        [1, 1, 0, 0],
        [0, 0, 1, 1],
        [0, 0, 1, 1],
    ])
    labels = ["A", "A", "B", "B"]
    adj = sparse.csr_matrix(mat) if use_sparse else mat  # noqa: TID251

    score = modularity(adj, labels, is_directed=is_directed)

    # Modularity should be between 0 and 1
    assert 0 <= score <= 1


@needs.igraph
def test_modularity_single_community() -> None:
    """Edge case when all nodes belong to the same community/cluster."""
    # fully connected graph sample
    adj = np.ones((4, 4)) - np.eye(4)
    labels = ["A", "A", "A", "A"]

    score = modularity(adj, labels, is_directed=False)

    # modularity should be 0
    assert score == pytest.approx(0.0, rel=1e-6)


@needs.igraph
def test_modularity_invalid_labels() -> None:
    """Invalid input, labels length does not match adjacency matrix size."""
    import igraph as ig

    adj = np.eye(4)
    labels = ["A", "A", "B"]

    with pytest.raises(ig.InternalError, match=r"Membership vector size differs"):
        modularity(adj, labels, is_directed=False)


@pytest.mark.parametrize(
    ("labels", "is_directed", "pat"),
    [
        pytest.param("col_name", False, r"labels.*array", id="label-no_sequence"),
        pytest.param(["A", "A", "B"], None, r"is_directed", id="is_directed-missing"),
    ],
)
@needs.igraph
def test_modularity_adj_errors(labels: object, is_directed: object, pat: str) -> None:
    """Invalid parameters for non-anndata usage."""
    adj = np.eye(3)
    with pytest.raises(TypeError, match=pat):
        modularity(adj, labels, is_directed=is_directed)  # type: ignore


@needs.igraph
@pytest.mark.parametrize(
    "preset",
    [sc.Preset.ScanpyV1, pytest.param(sc.Preset.ScanpyV2Preview, marks=needs.scanpy2)],
)
def test_modularity_adata(
    monkeypatch: pytest.MonkeyPatch, subtests: pytest.Subtests, preset: sc.Preset
) -> None:
    """Test domain and API of modularity score."""
    # get_igraph_from_adjacency works very slightly differently in scanpy 2
    sc.settings.preset = preset
    adata = pbmc3k()
    sc.pp.pca(adata)
    sc.pp.neighbors(adata)
    sc.tl.leiden(adata, flavor="igraph")

    # V1 strings are column names, V2 ones are resolved
    labels = "leiden" if preset is sc.Preset.ScanpyV1 else "obs.leiden"
    scores = {}
    with monkeypatch.context() as m:
        # make sure we don’t calculate it
        m.delattr(sc.metrics._metrics, "modularity_array")
        scores["retrieve"] = modularity(adata, mode="retrieve")  # default labels
    del adata.uns["leiden"]["modularity"]  # make sure it’s not retrieved
    scores["calculate"] = modularity(adata, labels=labels, mode="calculate")
    assert "modularity" not in adata.uns["leiden"]
    scores["update"] = modularity(adata, labels=labels, mode="update")

    for name, s in scores.items():
        with subtests.test("bounds", score=name):
            assert 0 <= s <= 1
    for (n0, s0), (n1, s1) in combinations(scores.items(), 2):
        with subtests.test("equality", l=n0, r=n1):
            assert s0 == s1
    with subtests.test("update"):
        assert adata.uns["leiden"]["modularity"] is scores["update"]


@pytest.mark.parametrize(
    ("labels", "args", "pat"),
    [
        pytest.param(
            ["A"] * 3, dict(mode="retrieve"), r"labels.*reference", id="labels"
        ),
        pytest.param("label", dict(is_directed=True), r"undirected", id="is_directed"),
    ],
)
def test_modularity_adata_errors(
    labels: object, args: dict[str, object], pat: str
) -> None:
    """Invalid parameters for anndata usage."""
    adata = AnnData(
        obs=dict(label=["A", "A", "B"]),
        obsp=dict(connectivities=np.eye(3)),
        uns=dict(neighbors=dict(params={})),
    )
    with pytest.raises(ValueError, match=pat):
        modularity(adata, labels, **args)  # type: ignore


@needs.igraph
def test_modularity_order() -> None:
    """Modularity should be the same no matter the order of the labels."""
    adj = np.array([
        [1, 1, 0, 0],
        [1, 1, 0, 0],
        [0, 0, 1, 1],
        [0, 0, 1, 1],
    ])
    labels1 = ["A", "A", "B", "B"]
    labels2 = ["B", "B", "A", "A"]

    score_1 = modularity(adj, labels1, is_directed=False)
    score_2 = modularity(adj, labels2, is_directed=False)

    assert score_1 == score_2


@needs.igraph
def test_modularity_disconnected_graph() -> None:
    """Modularity on disconnected graph like edge-case behavior in some algorithms."""
    adj = np.zeros((4, 4))
    labels = ["A", "B", "C", "D"]

    score = modularity(adj, labels, is_directed=False)

    # Modularity should be undefined for disconnected graphs
    assert np.isnan(score)
