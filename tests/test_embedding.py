from __future__ import annotations

import sys
from functools import partial
from types import ModuleType
from typing import TYPE_CHECKING

import numpy as np
import pytest
from numpy.testing import assert_array_almost_equal, assert_array_equal, assert_raises
from sklearn.mixture import GaussianMixture

import scanpy as sc
from testing.scanpy._helpers.data import pbmc68k_reduced
from testing.scanpy._pytest.marks import needs

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Literal

    from anndata import AnnData


@pytest.mark.parametrize(
    ("out", "key_obsm", "key_uns"),
    [
        pytest.param(False, "X_tsne", "tsne", id="default"),
        pytest.param(
            "obsm.custom", "custom", "custom", marks=needs.anndata_acc, id="acc"
        ),
    ],
)
def test_tsne(*, out: str | bool, key_obsm: str, key_uns: str):
    pbmc = pbmc68k_reduced()[:200].copy()

    euclidean1, euclidean2, cosine = (pbmc.copy() for _ in range(3))
    sc.tl.tsne(euclidean1, metric="euclidean")
    sc.tl.tsne(euclidean2, metric="euclidean", n_jobs=2, out=out)
    sc.tl.tsne(cosine, metric="cosine")

    # Reproducibility
    np.testing.assert_equal(euclidean1.obsm["X_tsne"], euclidean2.obsm[key_obsm])
    # Metric has some effect
    assert not np.array_equal(euclidean1.obsm["X_tsne"], cosine.obsm["X_tsne"])

    # Params are recorded
    assert euclidean1.uns["tsne"]["params"]["n_jobs"] == sc.settings.n_jobs
    assert euclidean2.uns[key_uns]["params"]["n_jobs"] == 2
    assert cosine.uns["tsne"]["params"]["n_jobs"] == sc.settings.n_jobs
    assert euclidean1.uns["tsne"]["params"]["metric"] == "euclidean"
    assert euclidean2.uns[key_uns]["params"]["metric"] == "euclidean"
    assert cosine.uns["tsne"]["params"]["metric"] == "cosine"


def test_tsne_max_iter() -> None:
    pbmc = pbmc68k_reduced()[:200].copy()

    default, explicit_default, short = (pbmc.copy() for _ in range(3))
    sc.tl.tsne(default)
    sc.tl.tsne(explicit_default, max_iter=1000)
    sc.tl.tsne(short, max_iter=250)

    # `None` keeps sklearn’s default of 1000 iterations
    np.testing.assert_equal(default.obsm["X_tsne"], explicit_default.obsm["X_tsne"])
    # `max_iter` reaches sklearn
    assert not np.array_equal(default.obsm["X_tsne"], short.obsm["X_tsne"])

    # Params are recorded only when set
    assert "max_iter" not in default.uns["tsne"]["params"]
    assert short.uns["tsne"]["params"]["max_iter"] == 250


@pytest.mark.parametrize("max_iter", [None, 300])
def test_tsne_max_iter_multicore(
    monkeypatch: pytest.MonkeyPatch, max_iter: int | None
) -> None:
    """MulticoreTSNE is called with `n_iter`, its name for `max_iter`."""
    seen: dict[str, object] = {}

    class FakeMulticoreTSNE:
        def __init__(self, **kwargs: object) -> None:
            seen.update(kwargs)

        def fit_transform(self, x: np.ndarray) -> np.ndarray:
            return np.zeros((x.shape[0], 2))

    module = ModuleType("MulticoreTSNE")
    module.MulticoreTSNE = FakeMulticoreTSNE
    monkeypatch.setitem(sys.modules, "MulticoreTSNE", module)

    pbmc = pbmc68k_reduced()[:200].copy()
    with pytest.warns(FutureWarning, match=r"use_fast_tsne"):
        sc.tl.tsne(pbmc, use_fast_tsne=True, max_iter=max_iter)

    assert "max_iter" not in seen
    assert seen.get("n_iter") == max_iter


@pytest.mark.parametrize(
    ("out", "key_obsm", "key_uns"),
    [
        pytest.param(False, "X_umap", "umap", id="default"),
        pytest.param(
            "obsm.custom", "custom", "custom", marks=needs.anndata_acc, id="acc"
        ),
    ],
)
def test_umap_init_dtype(*, out: str | bool, key_obsm: str, key_uns: str):
    pbmc1 = pbmc68k_reduced()[:100, :].copy()
    pbmc2 = pbmc1.copy()
    for pbmc, dtype, o in [(pbmc1, np.float32, False), (pbmc2, np.float64, out)]:
        sc.tl.umap(pbmc, init_pos=pbmc.obsm["X_pca"][:, :2].astype(dtype), out=o)

    # check that embeddings are close for different dtypes
    assert_array_almost_equal(pbmc1.obsm["X_umap"], pbmc2.obsm[key_obsm])

    # check that params are recorded
    assert pbmc1.uns["umap"]["params"]["a"] == pbmc2.uns[key_uns]["params"]["a"]
    assert pbmc1.uns["umap"]["params"]["b"] == pbmc2.uns[key_uns]["params"]["b"]


@needs.igraph
@pytest.mark.parametrize(
    "func",
    [
        pytest.param(sc.tl.umap, id="umap"),
        pytest.param(partial(sc.tl.draw_graph, layout="fr"), id="draw_graph"),
    ],
)
@pytest.mark.parametrize(
    "acc",
    [
        pytest.param(False, id="str"),
        pytest.param(True, id="acc", marks=needs.anndata_uns_acc),
    ],
)
def test_init_paga(func: Callable[..., object], *, acc: bool) -> None:
    pbmc = pbmc68k_reduced()[:100, :].copy()
    pbmc.uns.pop("paga", None)
    if acc:
        from anndata.acc import A

        out = init_pos = A.uns["mine"]
    else:
        out, init_pos = False, "paga"
    res = sc.tl.paga(pbmc, out=True)
    sc.tl.paga(pbmc, out=out)
    # usually computed by `sc.pl.paga` (tested together in scanpy-v1-plotting)
    pbmc.uns["mine" if acc else "paga"]["pos"] = np.random.default_rng(0).random((
        len(res["sizes"]),
        2,
    ))
    func(pbmc, init_pos=init_pos)
    if acc:
        with pytest.raises(ValueError, match=r"not a result of `tl\.paga`"):
            func(pbmc, init_pos=A.uns["umap"])


@pytest.mark.parametrize(
    "preset",
    [
        pytest.param(sc.Preset.ScanpyV1, id="v1"),
        # umap-learn ≥0.6’s new layout is compiled for float32 graphs only
        pytest.param(sc.Preset.ScanpyV2Preview, marks=needs.scanpy2, id="v2"),
    ],
)
def test_umap_preserves_connectivities(preset: sc.Preset) -> None:
    # https://github.com/scverse/scanpy/issues/4028
    pbmc = pbmc68k_reduced()[:100, :].copy()  # load before preset: cached
    conn = pbmc.obsp["connectivities"]
    assert conn.dtype == np.float64
    data_before = conn.data.copy()
    nnz_before = conn.nnz

    sc.settings.preset = preset
    sc.tl.umap(pbmc)

    assert_array_equal(data_before, conn.data)
    assert conn.nnz == nnz_before
    assert (conn.data == 0).sum() == 0, "CSR should have no explicit zeros"
    assert ("X_umap" if preset is sc.Preset.ScanpyV1 else "umap") in pbmc.obsm


@pytest.mark.parametrize(
    "preset",
    [
        pytest.param(sc.Preset.ScanpyV1, id="v1"),
        pytest.param(sc.Preset.ScanpyV2Preview, marks=needs.scanpy2, id="v2"),
    ],
)
@pytest.mark.parametrize(
    "func",
    [
        pytest.param(sc.tl.umap, id="umap"),
        pytest.param(
            partial(sc.tl.draw_graph, layout="fr"), marks=needs.igraph, id="draw_graph"
        ),
    ],
)
def test_init_pos_unknown(preset: sc.Preset, func: Callable[..., object]) -> None:
    """Strings are options (or, with V1, `.obsm` keys), never resolved."""
    pbmc = pbmc68k_reduced()[:100, :].copy()  # load before preset: cached
    sc.settings.preset = preset
    with pytest.raises(ValueError, match=r"Unknown `init_pos` 'spectal'"):
        func(pbmc, init_pos="spectal")
    with pytest.raises(ValueError, match=r"Unknown `init_pos` 'obsm\.X_pca'"):
        func(pbmc, init_pos="obsm.X_pca")


@pytest.mark.parametrize(
    ("preset", "key_obsm", "key_uns"),
    [
        pytest.param(sc.Preset.ScanpyV1, "X_umap", "umap", id="v1"),
        pytest.param(
            sc.Preset.ScanpyV2Preview, "umap", "umap", marks=needs.scanpy2, id="v2"
        ),
    ],
)
def test_densmap(preset: sc.Preset, key_obsm: str, key_uns: str) -> None:
    # don’t subset: that leaves cells with no neighbors, which densMAP can’t handle
    pbmc = pbmc68k_reduced()  # load before preset: cached
    sc.settings.preset = preset

    # Checking that the results are reproducible
    sc.tl.umap(pbmc, method="densmap", rng=0)
    d1 = pbmc.obsm[key_obsm].copy()
    sc.tl.umap(pbmc, method="densmap", rng=0)
    d2 = pbmc.obsm[key_obsm].copy()
    assert_array_equal(d1, d2)
    assert pbmc.uns[key_uns]["params"]["dens_lambda"] == 2.0

    # Checking if specifying rng works, arrays shouldn't be equal
    sc.tl.umap(pbmc, method="densmap", rng=1234)
    d3 = pbmc.obsm[key_obsm].copy()
    assert_raises(AssertionError, assert_array_equal, d1, d3)

    # Checking if specifying dens_lambda works, arrays shouldn't be equal
    sc.tl.umap(pbmc, method="densmap", method_kwds=dict(dens_lambda=2.3456), rng=0)
    d4 = pbmc.obsm[key_obsm].copy()
    assert_raises(AssertionError, assert_array_equal, d1, d4)
    assert pbmc.uns[key_uns]["params"]["dens_lambda"] == 2.3456


@needs.anndata_acc
def test_densmap_out_acc(pbmc_small: AnnData) -> None:
    """An explicit `out` is used for densMAP too."""
    sc.tl.umap(pbmc_small, method="densmap", out="obsm.custom", rng=0)
    assert "custom" in pbmc_small.obsm
    assert "dens_lambda" in pbmc_small.uns["custom"]["params"]


def test_densmap_has_a_distance_for_every_edge(monkeypatch: pytest.MonkeyPatch) -> None:
    """The distances given to densMAP are symmetric and cover the graph, as in umap-learn’s `UMAP`."""
    import umap.umap_

    pbmc = pbmc68k_reduced()
    embed = umap.umap_.simplicial_set_embedding
    passed: dict[str, object] = {}

    def spy(*args, densmap_kwds, **kwargs):
        passed.update(densmap_kwds)
        return embed(*args, densmap_kwds=densmap_kwds, **kwargs)

    monkeypatch.setattr(umap.umap_, "simplicial_set_embedding", spy)
    sc.tl.umap(pbmc, method="densmap", rng=0)

    dists = passed["graph_dists"]
    assert (dists != dists.T).nnz == 0
    edges = pbmc.obsp["connectivities"].tocoo()
    assert np.all(np.asarray(dists[edges.row, edges.col]) > 0)


def test_umap_raises_for_unsupported_method():
    pbmc = pbmc68k_reduced()[:100].copy()
    with pytest.raises(ValueError, match=r"Unknown method 'method_does_not_exist'"):
        sc.tl.umap(pbmc, method="method_does_not_exist")


def test_densmap_raises_for_unknown_method_kwds():
    pbmc = pbmc68k_reduced()[:100].copy()
    with pytest.raises(TypeError, match=r"Unknown `method_kwds`.*'lambda'"):
        sc.tl.umap(pbmc, method="densmap", method_kwds=dict(**{"lambda": 1.0}))


def get_mean_ellipse_area(gm: GaussianMixture) -> np.floating:
    """Get the mean of the ellipse areas of a fitted Gaussian mixture model’s components.

    Adapted from https://scikit-learn.org/stable/auto_examples/mixture/plot_gmm_covariances.html
    """
    result = []
    covariances = np.asarray(gm.covariances_, dtype=np.float64)
    for i in range(gm.n_components):
        v, _ = np.linalg.eigh(covariances[i][:2, :2])
        width, height = 2.0 * np.sqrt(2.0) * np.sqrt(v)
        result.append(np.pi * width * height)
    return np.mean(np.array(result))


def test_densmap_differs_from_umap():
    """DensMAP clusters’ GMM ellipses have a larger area on average than UMAP’s."""
    pbmc = pbmc68k_reduced()
    rng = 1234
    n_components = pbmc.obs["louvain"].nunique()
    mean_areas = {}
    for method in ["densmap", "umap"]:
        x_map = sc.tl.umap(pbmc, method=method, rng=rng, out=True)
        gm = GaussianMixture(n_components=n_components, random_state=rng).fit(x_map)
        mean_areas[method] = get_mean_ellipse_area(gm)
    assert mean_areas["densmap"] > mean_areas["umap"]


@pytest.mark.parametrize("rng_arg", ["rng", "random_state"])
def test_diffmap(
    subtests: pytest.Subtests, rng_arg: Literal["rng", "random_state"]
) -> None:
    pbmc = pbmc68k_reduced()

    d1, d2, d3 = (
        sc.tl.diffmap(pbmc, out=True, **{rng_arg: seed}) for seed in (0, 0, 1234)
    )

    with subtests.test("reproducible"):
        assert_array_equal(d1, d2)
    with subtests.test("different embedding"):
        assert_raises(AssertionError, assert_array_equal, d1, d3)


@pytest.mark.parametrize(
    ("out", "key_obsm", "key_uns", "is_dict"),
    [
        pytest.param(False, "X_diffmap", "diffmap_evals", False, id="default"),
        pytest.param(
            *("obsm.custom", "custom", "custom", True),
            marks=needs.anndata_acc,
            id="acc",
        ),
        pytest.param(sc.Preset.ScanpyV1, "X_diffmap", "diffmap_evals", False, id="v1"),
        pytest.param(
            *(sc.Preset.ScanpyV2Preview, "diffmap", "diffmap", True),
            marks=needs.scanpy2,
            id="v2",
        ),
    ],
)
def test_diffmap_out(
    *,
    out: str | sc.Preset | bool,
    key_obsm: str,
    key_uns: str,
    is_dict: bool,
) -> None:
    adata = pbmc68k_reduced()[:300, :100].copy()
    if isinstance(out, sc.Preset):
        sc.settings.preset = out
        out = False
    sc.tl.diffmap(adata, out=out)
    assert key_obsm in adata.obsm
    assert key_uns in adata.uns
    assert isinstance(adata.uns[key_uns], dict if is_dict else np.ndarray)


@needs.igraph
@pytest.mark.parametrize(
    ("out", "key_obsm", "key_uns"),
    [
        pytest.param(False, "X_draw_graph_fr", "draw_graph", id="default"),
        pytest.param(
            "obsm.custom", "custom", "custom", marks=needs.anndata_acc, id="acc"
        ),
        pytest.param(sc.Preset.ScanpyV1, "X_draw_graph_fr", "draw_graph", id="v1"),
        pytest.param(
            *(sc.Preset.ScanpyV2Preview, "graph_fr", "graph_fr"),
            marks=needs.scanpy2,
            id="v2",
        ),
    ],
)
def test_draw_graph_out(
    *, out: str | sc.Preset | bool, key_obsm: str, key_uns: str
) -> None:
    adata = pbmc68k_reduced()[:100, :100].copy()
    if isinstance(out, sc.Preset):
        sc.settings.preset = out
        out = False
    sc.tl.draw_graph(adata, layout="fr", out=out)
    assert key_obsm in adata.obsm
    assert key_uns in adata.uns


EMBEDDINGS = [
    pytest.param(sc.tl.tsne, id="tsne"),
    pytest.param(sc.tl.diffmap, id="diffmap"),
    pytest.param(
        lambda a, **kw: sc.tl.draw_graph(a, layout="fr", **kw),
        marks=needs.igraph,
        id="draw_graph",
    ),
]


@pytest.fixture
def pbmc_small() -> AnnData:
    adata = pbmc68k_reduced()[:100, :50].copy()
    sc.pp.neighbors(adata)  # the subset’s graph has isolated cells
    return adata


@needs.anndata_acc
@pytest.mark.parametrize("func", EMBEDDINGS)
@pytest.mark.parametrize("as_str", [True, False], ids=["str", "acc"])
def test_embedding_out_acc(
    pbmc_small: AnnData, func: Callable[..., object], *, as_str: bool
) -> None:
    """An accessor `out` is used literally, and `.uns` follows it."""
    from anndata.acc import A

    obsm_before = set(pbmc_small.obsm)
    func(pbmc_small, out="obsm.m_{layout}" if as_str else A.obsm["m_{layout}"])
    assert set(pbmc_small.obsm) - obsm_before == {"m_{layout}"}
    assert "m_{layout}" in pbmc_small.uns


@pytest.mark.parametrize("func", EMBEDDINGS)
def test_embedding_out_true(pbmc_small: AnnData, func: Callable[..., object]) -> None:
    """`out=True` returns the embedding and writes nothing."""
    before = pbmc_small.copy()
    emb = func(pbmc_small, out=True)
    assert isinstance(emb, np.ndarray)
    assert emb.shape[0] == pbmc_small.n_obs
    assert pbmc_small.obsm.keys() == before.obsm.keys()
    assert pbmc_small.uns.keys() == before.uns.keys()
    with (
        pytest.warns(FutureWarning, match=r"argument copy is deprecated"),
        pytest.raises(ValueError, match=r"`copy=True` cannot be used"),
    ):
        func(pbmc_small, out=True, copy=True)


@needs.anndata_acc
@pytest.mark.parametrize(
    ("func", "new", "old", "pat"),
    [
        pytest.param(
            sc.tl.tsne,
            dict(out="obsm.k"),
            dict(key_added="k"),
            r"argument key_added is deprecated",
            id="tsne-key_added",
        ),
        pytest.param(
            partial(sc.tl.draw_graph, layout="fr"),
            dict(out="obsm.X_draw_graph_k"),
            dict(key_added_ext="k"),
            r"argument key_added_ext is deprecated",
            marks=needs.igraph,
            id="draw_graph-key_added_ext",
        ),
        pytest.param(
            partial(sc.tl.draw_graph, layout="fr"),
            dict(init_pos=None),
            dict(init_pos=False),
            r"`init_pos=False` is deprecated",
            marks=needs.igraph,
            id="draw_graph-init_pos",
        ),
    ],
)
def test_deprecated_args(
    pbmc_small: AnnData,
    func: Callable[..., object],
    new: dict[str, object],
    old: dict[str, object],
    pat: str,
) -> None:
    """Deprecated arguments work like their replacements, but warn."""
    expected = pbmc_small.copy()
    func(expected, **new)
    with pytest.warns(FutureWarning, match=pat):
        func(pbmc_small, **old)
    assert pbmc_small.obsm.keys() == expected.obsm.keys()
