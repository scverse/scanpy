from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

import scanpy as sc
from testing.scanpy._helpers.data import pbmc68k_reduced
from testing.scanpy._pytest.marks import needs

n_neighbors = 5
key = "test"


@pytest.mark.parametrize("groupby", ["bulk_labels", ["bulk_labels", "phase"]])
@pytest.mark.parametrize(
    ("kw", "path"),
    [
        pytest.param({}, None, id="default"),
        pytest.param(dict(key_added="custom"), ("custom",), id="key_added"),
        pytest.param(
            dict(out="uns.custom"), ("custom",), marks=needs.anndata_uns_acc, id="str"
        ),
        pytest.param(
            dict(out=lambda acc: acc.uns["nested"]["custom"]),
            ("nested", "custom"),
            marks=needs.anndata_uns_acc,
            id="nested",
        ),
    ],
)
def test_dendrogram_out(groupby, kw: dict, path: tuple[str, ...] | None) -> None:
    adata = pbmc68k_reduced()
    if callable(out := kw.get("out")):
        from anndata.acc import A

        adata.uns["nested"] = {}
        kw = dict(out=out(A))
    if "key_added" in kw:
        with pytest.warns(FutureWarning, match=r"argument key_added is deprecated"):
            sc.tl.dendrogram(adata, groupby=groupby, **kw)
    else:
        sc.tl.dendrogram(adata, groupby=groupby, **kw)
    if path is None:
        groupby = groupby if isinstance(groupby, list) else [groupby]
        path = (f"dendrogram_{'_'.join(groupby)}",)
    item = adata.uns
    for k in path:
        item = item[k]
    assert "dendrogram_info" in item


def test_dendrogram_out_true():
    """`out=True` returns the info and writes nothing."""
    adata = pbmc68k_reduced()
    before = set(adata.uns)
    dat = sc.tl.dendrogram(adata, groupby="bulk_labels", out=True)
    assert "dendrogram_info" in dat
    assert set(adata.uns) == before


def test_dendrogram_deprecated_args():
    adata = pbmc68k_reduced()
    with pytest.warns(FutureWarning, match=r"argument inplace is deprecated"):
        dat = sc.tl.dendrogram(adata, groupby="bulk_labels", inplace=False)
    assert "dendrogram_info" in dat
    assert "dendrogram_bulk_labels" not in adata.uns


REP_PCA_0 = [
    *(1.50808525e00, -1.67258829e-01, -7.12063432e-01, -2.07935140e-01),
    *(-3.55730444e-01, -2.24421427e-01, -1.46907698e-02, -7.01090470e-02),
    *(-1.31467551e-01, -3.75757217e-02, -1.07698059e-02, -4.37555499e-02),
    *(1.06897885e-02, 1.10454357e-03, -5.37674241e-02, -4.94170748e-03),
    *(1.11988001e-02, -4.48330259e-03, -2.56892946e-02, -3.50749046e-02),
    *(-3.15931924e-02, 2.84416862e-02, -3.70664597e-02, -2.38820408e-02),
    *(-4.57040370e-02, 2.99325008e-02, 9.56365839e-03, -4.28026691e-02),
    *(5.36734704e-03, -3.08445804e-02, -1.16719725e-02, -2.35078149e-02),
    *(2.87542702e-04, -1.70532353e-02, -1.79676879e-02, -3.09410989e-02),
    *(-1.09178647e-02, -1.60753895e-02, -1.04769412e-02, -1.36501975e-02),
    *(-6.83976896e-03, -1.17562497e-02, -4.65345643e-02, 1.91588048e-02),
    *(-1.38043752e-02, 4.75460896e-03, -1.41307563e-02, -1.03387292e-02),
    *(-1.68043356e-02, 1.33516011e-03),
]
REP_PCA_1_6 = [
    *(-2.70745814e-01, -3.45929652e-01, 6.27844110e-02, -8.34012777e-02),
    *(-1.08290315e-01, -1.38125733e-01, -2.57148240e-02, -2.73127705e-02),
    *(-1.45030200e-01, -6.88858554e-02, -4.28490154e-02, -1.88931823e-02),
    *(-2.56232135e-02, -7.66322482e-03, -5.49384989e-02, -1.43514248e-02),
    *(2.42769364e-02, -3.01547404e-02, -3.37253511e-02, -3.81337740e-02),
    *(-3.42049589e-03, -4.34436463e-03, -4.15385924e-02, -2.66448390e-02),
    *(-2.74285320e-02, 1.47806173e-02, 1.19129466e-02, -6.70884028e-02),
    *(2.58150720e-03, -1.64280720e-02, -1.07431635e-02, -3.04328315e-02),
    *(-3.82748269e-03, -2.95090005e-02, -3.10521629e-02, -3.43420058e-02),
    *(-4.49432433e-03, -2.15906072e-02, -1.23507539e-02, -2.88041346e-02),
    *(-7.31994957e-03, -7.28111062e-03, -7.61008039e-02, 2.40524579e-02),
    *(-1.20806806e-02, 5.05997473e-03, -2.53410172e-02, -1.83318909e-02),
    *(-1.81263424e-02, -3.35110351e-03),
]
REP_PCA = np.array([REP_PCA_0, *([REP_PCA_1_6] * 6)], dtype=np.float32)


def test_dendrogram_cor():
    rep = sc.AnnData(
        sparse.csr_matrix(  # noqa: TID251
            (
                np.array([1.2762934659055623, 1.6916760106710726, 1.6916760106710726]),
                np.array([12, 5, 44]),
                np.array([0, 0, 0, 0, 0, 1, 2, 3]),
            ),
            shape=(7, 51),
        ),
        dict(leiden=pd.Categorical(["372", "366", "357", "357", "357", "357", "357"])),
        obsm=dict(X_pca=REP_PCA),
    )
    sc.tl.dendrogram(rep, groupby="leiden")


@needs.anndata_acc
def test_dendrogram_groupby_ref():
    """`groupby` takes references like `A.obs['bulk_labels']`."""
    from anndata.acc import A

    adata = pbmc68k_reduced()
    sc.tl.dendrogram(adata, groupby=[A.obs["bulk_labels"], "phase"])
    assert "dendrogram_bulk_labels_phase" in adata.uns


@pytest.mark.filterwarnings("ignore:.*argument use_raw is deprecated:FutureWarning")
@pytest.mark.parametrize(
    ("has_raw", "use_raw"), [(True, None), (True, False), (False, None)]
)
def test_dendrogram_var_names(*, has_raw: bool, use_raw: bool | None) -> None:
    """Only `var_names` are used, from `.raw` or `.X` depending on `use_raw` (#1549)."""
    adata = pbmc68k_reduced()
    genes = adata.var_names[:20]
    if not has_raw:
        del adata.raw
    if has_raw and use_raw is None:
        df = adata.raw[:, genes].to_adata().to_df()
        adata = adata[:, 20:].copy()  # now `genes` are only in `.raw`
    else:
        df = adata[:, genes].to_df()
    dat = sc.tl.dendrogram(
        adata, "bulk_labels", var_names=genes, use_raw=use_raw, out=True
    )
    expected = df.groupby(adata.obs["bulk_labels"], observed=True).mean().T.corr()
    np.testing.assert_allclose(dat["correlation_matrix"], expected)


@pytest.mark.parametrize(
    ("var_names", "error", "msg"),
    [
        pytest.param(
            ["CD79A", "nope", "n_genes"],  # `n_genes` is an `.obs` column
            KeyError,
            r"\['nope', 'n_genes'\] are not in `adata\.raw\.var_names`",
            id="missing",
        ),
        pytest.param(
            ["CD79A"],
            ValueError,
            r"undefined for categories \['CD4\+/CD25 T Reg', .* pass more `var_names`",
            id="one_gene",
        ),
        pytest.param(
            ["CD4", "CD2"],  # neither is expressed in CD34+ cells
            ValueError,
            r"undefined for categories \['CD34\+'\] of 'bulk_labels'",
            id="equal_means",
        ),
    ],
)
def test_dendrogram_var_names_error(
    var_names: list[str], error: type[Exception], msg: str
) -> None:
    """Unknown names raise, and so do lists that leave correlations undefined."""
    with pytest.raises(error, match=msg):
        sc.tl.dendrogram(pbmc68k_reduced(), "bulk_labels", var_names=var_names)


def test_dendrogram_unused_categories(caplog: pytest.LogCaptureFixture) -> None:
    """Categories without observations go last instead of failing (#2418)."""
    from scipy.cluster.hierarchy import is_valid_linkage

    adata = pbmc68k_reduced()
    used = adata.obs["bulk_labels"].cat.categories
    sc.tl.dendrogram(adata, groupby="bulk_labels")
    expected = adata.uns["dendrogram_bulk_labels"]

    adata.obs["bulk_labels"] = adata.obs["bulk_labels"].cat.add_categories([
        "empty1",
        "empty2",
    ])
    caplog.clear()
    dat = sc.tl.dendrogram(adata, groupby="bulk_labels", out=True)
    assert "['empty1', 'empty2']" in caplog.text
    assert "no observations" in caplog.text

    n = len(used)
    assert dat["categories_ordered"] == [
        *expected["categories_ordered"],
        "empty1",
        "empty2",
    ]
    assert dat["categories_idx_ordered"] == [
        *expected["categories_idx_ordered"],
        n,
        n + 1,
    ]
    assert is_valid_linkage(dat["linkage"])
    # same tree over the used categories, with cluster ids shifted past the new leaves
    z, z_exp = dat["linkage"][: n - 1], expected["linkage"]
    np.testing.assert_array_equal(z[:, 2:], z_exp[:, 2:])
    np.testing.assert_array_equal(
        z[:, :2], np.where(z_exp[:, :2] < n, z_exp[:, :2], z_exp[:, :2] + 2)
    )
    corr = dat["correlation_matrix"]
    assert corr.shape == (n + 2, n + 2)
    np.testing.assert_allclose(corr[:n, :n], expected["correlation_matrix"])
    assert np.isnan(corr[n:]).all()
    assert np.isnan(corr[:, n:]).all()
