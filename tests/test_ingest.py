from __future__ import annotations

from typing import TYPE_CHECKING

import anndata
import numpy as np
import pytest
from scipy import sparse
from sklearn.metrics import pairwise_distances
from sklearn.neighbors import KDTree, RadiusNeighborsTransformer
from umap import UMAP

import scanpy as sc
from scanpy import settings
from scanpy.tools._umap import _umap_layout_kw
from testing.scanpy._helpers.data import pbmc68k_reduced
from testing.scanpy._pytest.marks import needs

if TYPE_CHECKING or hasattr(anndata, "acc"):
    from anndata.acc import A

X = np.array(
    [
        [1.0, 2.5, 3.0, 5.0, 8.7],
        [4.2, 7.0, 9.0, 11.0, 7.0],
        [5.1, 2.0, 9.0, 4.0, 9.0],
        [7.0, 9.4, 6.8, 9.1, 8.0],
        [8.9, 8.6, 9.6, 1.0, 2.0],
        [6.5, 8.9, 2.2, 4.5, 8.9],
    ],
    dtype=np.float32,
)

T = np.array([[2.0, 3.5, 4.0, 1.0, 4.7], [3.2, 2.0, 5.0, 5.0, 8.0]], dtype=np.float32)


@pytest.fixture
def adatas():
    pbmc = pbmc68k_reduced()
    n_split = 500
    adata_ref = sc.AnnData(pbmc.X[:n_split, :], obs=pbmc.obs.iloc[:n_split])
    adata_new = sc.AnnData(pbmc.X[n_split:, :])

    sc.pp.pca(adata_ref)
    sc.pp.neighbors(adata_ref)
    sc.tl.umap(adata_ref)

    return adata_ref, adata_new


def test_representation(adatas):
    adata_ref = adatas[0].copy()
    adata_new = adatas[1].copy()

    ing = sc.tl.Ingest(adata_ref)
    ing.fit(adata_new)

    assert ing._use_rep == "X_pca"
    assert ing._obsm["rep"].shape == (adata_new.n_obs, settings.N_PCS)
    assert ing._pca_centered

    sc.pp.pca(adata_ref, n_comps=30, zero_center=False)
    sc.pp.neighbors(adata_ref)

    ing = sc.tl.Ingest(adata_ref)
    ing.fit(adata_new)

    assert ing._use_rep == "X_pca"
    assert ing._obsm["rep"].shape == (adata_new.n_obs, 30)
    assert not ing._pca_centered

    with pytest.warns(FutureWarning, match=r"argument use_rep is deprecated"):
        sc.pp.neighbors(adata_ref, use_rep="X")

    ing = sc.tl.Ingest(adata_ref)
    ing.fit(adata_new)

    assert ing._use_rep == "X"
    assert ing._obsm["rep"] is adata_new.X


@needs.anndata_acc
def test_representation_acc(adatas) -> None:
    """`use` is stored in `.uns` like `use_rep`, and used for the new data."""
    adata_ref, adata_new = (a.copy() for a in adatas)
    adata_new.obsm["X_pca"] = adata_ref.obsm["X_pca"][: adata_new.n_obs]
    sc.pp.neighbors(adata_ref, use=A.obsm["X_pca"])

    ing = sc.tl.Ingest(adata_ref)
    ing.fit(adata_new)

    assert ing._use_rep == "X_pca"
    np.testing.assert_array_equal(ing._obsm["rep"], adata_new.obsm["X_pca"])


@needs.anndata_acc
@pytest.mark.parametrize("as_sparse", [False, True])
def test_pca_transform_uses_reference_mean(
    as_sparse, monkeypatch: pytest.MonkeyPatch
) -> None:
    mask = np.tile([True, False, True, True, True], 12)
    ref_values = np.tile(X, (1, 12))
    query_values = np.tile(T, (1, 12))
    ref_values[:, ~mask] = np.nan
    query_values[:, ~mask] = np.inf
    if as_sparse:
        ref_x = sparse.csr_matrix(ref_values)  # noqa: TID251
        query_x = sparse.csr_matrix(query_values)  # noqa: TID251
    else:
        ref_x = ref_values
        query_x = query_values
    adata_ref = sc.AnnData(ref_x)
    adata_new = sc.AnnData(query_x)
    adata_ref.var["selected"] = mask
    sc.pp.pca(adata_ref, n_comps=3, mask="var.selected")
    sc.pp.neighbors(adata_ref, n_neighbors=3, n_pcs=2)
    ing = sc.tl.Ingest(adata_ref)

    if as_sparse:

        def fail_toarray(*args, **kwargs) -> None:
            pytest.fail("PCA ingest must not densify the query matrix")

        monkeypatch.setattr(type(adata_new.X), "toarray", fail_toarray)

    expected = (query_values[:, mask] - ref_values[:, mask].mean(axis=0)) @ (
        adata_ref.varm["PCs"][mask]
    )
    ing.fit(adata_new)
    np.testing.assert_allclose(ing._obsm["rep"], expected[:, :2], rtol=1e-5, atol=1e-5)
    ing.map_embedding("pca")
    np.testing.assert_allclose(ing._obsm["X_pca"], expected, rtol=1e-5, atol=1e-5)

    individual = []
    for i in range(adata_new.n_obs):
        ing.fit(adata_new[[i]].copy())
        ing.map_embedding("pca")
        individual.append(ing._obsm["X_pca"])
    individual = np.vstack(individual)
    np.testing.assert_allclose(individual, expected, rtol=1e-5, atol=1e-5)


@pytest.mark.parametrize("uneven", [False, True], ids=["even", "uneven"])
def test_neighbors(adatas, *, uneven: bool) -> None:
    adata_ref = adatas[0].copy()
    adata_new = adatas[1].copy()
    if uneven:  # e.g. from a transformer that finds fewer neighbors for some observations (#2635)
        d = adata_ref.obsp["distances"].tocsr()
        d.data[d.indptr[1:-1:2] - 1] = 0  # remove a neighbor from every other row
        d.eliminate_zeros()
        adata_ref.obsp["distances"] = d

    ing = sc.tl.Ingest(adata_ref)
    ing.fit(adata_new)
    ing.neighbors(k=10)
    indices = ing._indices

    tree = KDTree(adata_ref.obsm["X_pca"])
    true_indices = tree.query(ing._obsm["rep"], 10, return_distance=False)

    num_correct = 0.0
    for i in range(adata_new.n_obs):
        num_correct += np.sum(np.isin(true_indices[i], indices[i]))
    percent_correct = num_correct / (adata_new.n_obs * 10)

    assert percent_correct > 0.99


@pytest.mark.parametrize("n", [8, 12])
def test_neighbors_defaults(adatas, n):
    adata_ref = adatas[0].copy()
    adata_new = adatas[1].copy()

    sc.pp.neighbors(adata_ref, n_neighbors=n)

    ing = sc.tl.Ingest(adata_ref)
    ing.fit(adata_new)
    ing.neighbors()
    assert ing._indices.shape[1] == n


# https://github.com/lmcinnes/umap/issues/1174
@pytest.mark.filterwarnings("ignore:.*renamed to.*ensure_all_finite:FutureWarning")
@pytest.mark.parametrize("minimal_ref", [False, True], ids=["full_ref", "minimal_ref"])
def test_ingest_function(
    adatas: tuple[sc.AnnData, sc.AnnData], *, minimal_ref: bool
) -> None:
    adata_ref, adata_new = (ad.copy() for ad in adatas)
    if minimal_ref:
        # PCA from old scanpy versions has no `.uns["pca"]["params"]` (#4507)
        del adata_ref.uns["pca"]["params"]
        del adata_ref.obsp["connectivities"]  # only `distances` are required

    sc.tl.ingest(
        adata_new,
        adata_ref,
        obs="bulk_labels",
        embedding_method=["umap", "pca"],
    )

    assert "bulk_labels" in adata_new.obs
    assert "X_umap" in adata_new.obsm
    assert "X_pca" in adata_new.obsm

    with pytest.warns(FutureWarning, match=r"argument inplace is deprecated"):
        ad = sc.tl.ingest(
            adata_new,
            adata_ref,
            obs="bulk_labels",
            embedding_method=["umap", "pca"],
            inplace=False,
        )

    assert "bulk_labels" in ad.obs
    assert "X_umap" in ad.obsm
    assert "X_pca" in ad.obsm


# https://github.com/lmcinnes/umap/issues/1174
@pytest.mark.filterwarnings("ignore:.*renamed to.*ensure_all_finite:FutureWarning")
@pytest.mark.filterwarnings("ignore:.*argument use_rep is deprecated:FutureWarning")
@pytest.mark.parametrize(
    "compatibility_layout",
    [
        pytest.param(True, id="compat"),
        pytest.param(
            False,
            id="modern",
            marks=[
                needs.scanpy2,  # runs `pp.neighbors` under `ScanpyV2Preview`
                pytest.mark.skipif(
                    not _umap_layout_kw(compatibility_layout=False),
                    reason="needs umap-learn ≥0.6",
                ),
            ],
        ),
    ],
)
def test_ingest_map_embedding_umap(*, compatibility_layout: bool) -> None:
    adata_ref = sc.AnnData(X)
    adata_new = sc.AnnData(T)

    # the preset’s layout also selects the kernel for the connectivities
    if compatibility_layout:
        sc.pp.neighbors(
            adata_ref, method="umap", use_rep="X", n_neighbors=4, random_state=0
        )
        sc.tl.umap(adata_ref, random_state=0, compatibility_layout=True)
    else:
        with sc.settings.override(preset=sc.Preset.ScanpyV2Preview):
            # 3 neighbors besides the observation itself, like `n_neighbors=4`
            sc.pp.neighbors(adata_ref, use=A.X, search=sc.neighbors.search.sklearn(3))
            sc.tl.umap(adata_ref, random_state=0, compatibility_layout=False)

    ing = sc.tl.Ingest(adata_ref)
    ing.fit(adata_new)
    ing.map_embedding(method="umap")

    # ingest replicates the pipeline `tl.umap` used
    reducer = UMAP(
        min_dist=0.5,
        random_state=0,
        n_neighbors=4,
        n_jobs=1,
        **_umap_layout_kw(compatibility_layout=compatibility_layout),
    )
    reducer.fit(X)
    umap_transformed_t = reducer.transform(T)

    assert np.allclose(ing._obsm["X_umap"], umap_transformed_t)


@needs.scanpy2
@pytest.mark.parametrize("radius", [False, True], ids=["knn", "radius"])
def test_v2(*, radius: bool) -> None:
    """Ingest a graph from V2’s `pp.neighbors`, which may have any number of neighbors per observation."""
    pbmc = pbmc68k_reduced()
    adata_ref, adata_new = sc.AnnData(pbmc.X[:500]), sc.AnnData(pbmc.X[500:])
    with sc.settings.override(preset=sc.Preset.ScanpyV2Preview):
        sc.pp.pca(adata_ref)
        x = adata_ref.obsm["pca"]
        # a radius that gives every observation at least 15 neighbors, some many more
        r = np.sort(pairwise_distances(x), axis=1)[:, 15].max()
        search = RadiusNeighborsTransformer(radius=r) if radius else None
        sc.pp.neighbors(adata_ref, use=A.obsm["pca"], search=search)
        sc.tl.umap(adata_ref)

        ing = sc.tl.Ingest(adata_ref)
        ing.fit(adata_new)
        ing.map_embedding("umap")

    assert ing._obsm["X_umap"].shape == (adata_new.n_obs, 2)


def test_ingest_backed(adatas, tmp_path):
    adata_ref = adatas[0].copy()
    adata_new = adatas[1].copy()

    adata_new.write_h5ad(f"{tmp_path}/new.h5ad")

    adata_new = anndata.read_h5ad(f"{tmp_path}/new.h5ad", backed="r")

    ing = sc.tl.Ingest(adata_ref)
    with pytest.raises(
        NotImplementedError,
        match=f"Ingest.fit is not implemented for matrices of type {type(adata_new.X)}",
    ):
        ing.fit(adata_new)
