from __future__ import annotations

from functools import partial
from itertools import chain, repeat
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, ImplicitModificationWarning
from scipy import sparse

import scanpy as sc
from testing.scanpy._helpers.data import pbmc68k_reduced
from testing.scanpy._pytest.marks import needs

if TYPE_CHECKING:
    from pathlib import Path


# Override so warning gets caught
def transpose_adata(adata: AnnData, *, expect_duplicates: bool = False) -> AnnData:
    if not expect_duplicates:
        return adata.T
    with pytest.warns(UserWarning, match=r"Observation names are not unique"):
        return adata.T


TRANSPOSE_PARAMS = pytest.mark.parametrize(
    ("dim", "transform", "func"),
    [
        ("obs", lambda x, expect_duplicates=False: x, sc.get.obs_df),
        ("var", transpose_adata, sc.get.var_df),
    ],
    ids=["obs_df", "var_df"],
)


@pytest.fixture
def adata() -> AnnData:
    """Create a tiny AnnData.

    `adata.X` is `np.ones((2, 2))`.
    `adata.layers['double']` is sparse `np.ones((2,2)) * 2` to also test sparse matrices.
    """
    return AnnData(
        X=np.ones((2, 2), dtype=int),
        obs=pd.DataFrame(
            {"obs1": [0, 1], "obs2": ["a", "b"]}, index=["cell1", "cell2"]
        ),
        var=pd.DataFrame(
            {"gene_symbols": ["genesymbol1", "genesymbol2"]}, index=["gene1", "gene2"]
        ),
        layers={"double": sparse.csr_matrix(np.ones((2, 2)), dtype=int) * 2},  # noqa: TID251
    )


########################
# obs_df, var_df tests #
########################


@pytest.mark.filterwarnings(
    "ignore:.*argument (layer|use_raw) is deprecated:FutureWarning"
)
def test_obs_df(adata: AnnData):
    adata.obsm["eye"] = np.eye(2, dtype=int)
    adata.obsm["sparse"] = sparse.csr_matrix(np.eye(2), dtype="float64")  # noqa: TID251

    # make raw with different genes than adata
    adata.raw = AnnData(
        X=np.array([[1, 2, 3], [2, 4, 6]], dtype=np.float64),
        var=pd.DataFrame(
            {"gene_symbols": ["raw1", "raw2", "raw3"]},
            index=["gene2", "gene3", "gene4"],
        ),
    )
    pd.testing.assert_frame_equal(
        sc.get.obs_df(
            adata, keys=["gene2", "obs1"], obsm_keys=[("eye", 0), ("sparse", 1)]
        ),
        pd.DataFrame(
            {"gene2": [1, 1], "obs1": [0, 1], "eye-0": [1, 0], "sparse-1": [0.0, 1.0]},
            index=adata.obs_names,
        ),
    )
    pd.testing.assert_frame_equal(
        sc.get.obs_df(
            adata,
            keys=["genesymbol2", "obs1"],
            obsm_keys=[("eye", 0), ("sparse", 1)],
            gene_symbols="gene_symbols",
        ),
        pd.DataFrame(
            {
                "genesymbol2": [1, 1],
                "obs1": [0, 1],
                "eye-0": [1, 0],
                "sparse-1": [0.0, 1.0],
            },
            index=adata.obs_names,
        ),
    )
    pd.testing.assert_frame_equal(
        sc.get.obs_df(adata, keys=["gene2", "obs1"], layer="double"),
        pd.DataFrame({"gene2": [2, 2], "obs1": [0, 1]}, index=adata.obs_names),
    )

    pd.testing.assert_frame_equal(
        sc.get.obs_df(
            adata,
            keys=["raw2", "raw3", "obs1"],
            gene_symbols="gene_symbols",
            use_raw=True,
        ),
        pd.DataFrame(
            {"raw2": [2.0, 4.0], "raw3": [3.0, 6.0], "obs1": [0, 1]},
            index=adata.obs_names,
        ),
    )
    # test only obs
    pd.testing.assert_frame_equal(
        sc.get.obs_df(adata, keys=["obs1", "obs2"]),
        pd.DataFrame({"obs1": [0, 1], "obs2": ["a", "b"]}, index=["cell1", "cell2"]),
    )
    # test only var
    pd.testing.assert_frame_equal(
        sc.get.obs_df(adata, keys=["gene1", "gene2"]),
        pd.DataFrame({"gene1": [1, 1], "gene2": [1, 1]}, index=adata.obs_names),
    )
    pd.testing.assert_frame_equal(
        sc.get.obs_df(adata, keys=["gene1", "gene2"]),
        pd.DataFrame({"gene1": [1, 1], "gene2": [1, 1]}, index=adata.obs_names),
    )
    # test handling of duplicated keys (in this case repeated gene names)
    pd.testing.assert_frame_equal(
        sc.get.obs_df(adata, keys=["gene1", "gene2", "gene1", "gene1"]),
        pd.DataFrame(
            {"gene1": [1, 1], "gene2": [1, 1]},
            index=adata.obs_names,
        )[["gene1", "gene2", "gene1", "gene1"]],
    )

    badkeys = ["badkey1", "badkey2"]
    with pytest.raises(KeyError) as badkey_err:
        sc.get.obs_df(adata, keys=badkeys)
    with pytest.raises(AssertionError):
        sc.get.obs_df(adata, keys=["gene1"], use_raw=True, layer="double")
    assert all(badkey_err.match(k) for k in badkeys)

    # test non unique index
    with pytest.warns(UserWarning, match=r"Observation names are not unique"):
        adata = sc.AnnData(
            np.arange(16).reshape(4, 4),
            obs=pd.DataFrame(index=["a", "a", "b", "c"]),
            var=pd.DataFrame(index=[f"gene{i}" for i in range(4)]),
        )
    df = sc.get.obs_df(adata, ["gene1"])
    pd.testing.assert_index_equal(df.index, adata.obs_names)


@needs.anndata_acc
def test_df_mapping(adata: AnnData):
    from anndata.acc import A

    adata.obsm["eye"] = np.eye(2, dtype=int)
    res = sc.get.df(
        adata,
        {
            "cell_obs": A.obs["obs1"],
            "gene_expr": A.X[:, "gene1"],
            "eye_col0": A.obsm["eye"][:, 0],
        },
    )
    expected = pd.DataFrame(
        {"cell_obs": [0, 1], "gene_expr": [1, 1], "eye_col0": [1, 0]},
        index=adata.obs_names,
    )
    pd.testing.assert_frame_equal(res, expected)


@needs.anndata_acc
def test_df_mapping_var(adata: AnnData):
    from anndata.acc import A

    adata.varm["pcs"] = np.eye(2, dtype=float)
    res = sc.get.df(
        adata,
        {
            "symbols": A.var["gene_symbols"],
            "pc0": A.varm["pcs"][:, 0],
        },
        dim="var",
    )
    expected = pd.DataFrame(
        {"symbols": ["genesymbol1", "genesymbol2"], "pc0": [1.0, 0.0]},
        index=adata.var_names,
    )
    pd.testing.assert_frame_equal(res, expected)


@needs.anndata_acc
def test_df_iterable_same_source(adata: AnnData):
    from anndata.acc import A

    res = sc.get.df(adata, [A.obs["obs1"], A.obs["obs2"]])
    expected = pd.DataFrame(
        {"obs1": [0, 1], "obs2": ["a", "b"]},
        index=adata.obs_names,
    )
    pd.testing.assert_frame_equal(res, expected)


@needs.anndata_acc
def test_df_iterable_multisource_error(adata: AnnData):
    from anndata.acc import A

    with pytest.raises(ValueError, match="Pass a mapping"):
        sc.get.df(adata, [A.obs["obs1"], A.var["gene_symbols"]])


@needs.anndata_acc
def test_df_dimension_mismatch_error(adata: AnnData):
    from anndata.acc import A

    with pytest.raises(ValueError, match="expected dimension"):
        sc.get.df(adata, {"col": A.var["gene_symbols"]}, dim="obs")


@needs.anndata_acc
def test_df_collision_error(adata: AnnData):
    from anndata.acc import A

    with pytest.raises(ValueError, match="Duplicate column name"):
        sc.get.df(adata, [A.obs["obs1"], A.obs["obs1"]])


def test_df_strings(adata: AnnData):
    res = sc.get.df(adata, {"o1": "obs1", "o2": "obs2"})
    expected = pd.DataFrame(
        {"o1": [0, 1], "o2": ["a", "b"]},
        index=adata.obs_names,
    )
    pd.testing.assert_frame_equal(res, expected)

    res_iter = sc.get.df(adata, ["obs1", "obs2"])
    expected_iter = pd.DataFrame(
        {"obs1": [0, 1], "obs2": ["a", "b"]},
        index=adata.obs_names,
    )
    pd.testing.assert_frame_equal(res_iter, expected_iter)


def test_df_var_strings(adata: AnnData):
    res = sc.get.df(adata, {"sym": "gene_symbols"}, dim="var")
    expected = pd.DataFrame(
        {"sym": ["genesymbol1", "genesymbol2"]},
        index=adata.var_names,
    )
    pd.testing.assert_frame_equal(res, expected)


def test_df_empty(adata: AnnData):
    res = sc.get.df(adata, {})
    expected = pd.DataFrame(index=adata.obs_names)
    pd.testing.assert_frame_equal(res, expected)


def test_df_invalid_type(adata: AnnData):
    with pytest.raises(TypeError, match="must be a Mapping or an Iterable"):
        sc.get.df(adata, 42)


@needs.anndata_acc
def test_df_multidim_array(adata: AnnData):
    from anndata.acc import A

    adata.obsm["mat"] = np.array([[1.0, 2.0], [3.0, 4.0]])
    res = sc.get.df(adata, {"matrix": A.obsm["mat"]})
    expected = pd.DataFrame(
        {"matrix_0": [1.0, 3.0], "matrix_1": [2.0, 4.0]},
        index=adata.obs_names,
    )
    pd.testing.assert_frame_equal(res, expected)


def test_df_dataframe_and_series_chunks(adata: AnnData):
    df_multi = pd.DataFrame(
        {"col_a": [10, 20], "col_b": [30, 40]}, index=adata.obs_names
    )
    df_single = pd.DataFrame({"only": [5, 6]}, index=adata.obs_names)
    s = pd.Series([100, 200], index=adata.obs_names, name="s_orig")
    res = sc.get.df(
        adata,
        {
            "multi": df_multi,
            "single": df_single,
            "series": s,
        },
    )
    expected = pd.DataFrame(
        {
            "multi_col_a": [10, 20],
            "multi_col_b": [30, 40],
            "single": [5, 6],
            "series": [100, 200],
        },
        index=adata.obs_names,
    )
    pd.testing.assert_frame_equal(res, expected)


def test_df_sparse_and_2d_array_chunks(adata: AnnData):
    sp = sparse.csr_matrix([[1], [2]])  # noqa: TID251
    arr_2d_single = np.array([[3], [4]])
    res = sc.get.df(
        adata,
        {
            "sparse_col": sp,
            "arr_single": arr_2d_single,
        },
    )
    expected = pd.DataFrame(
        {"sparse_col": [1, 2], "arr_single": [3, 4]},
        index=adata.obs_names,
    )
    pd.testing.assert_frame_equal(res, expected)


def test_df_errors(adata: AnnData):
    with pytest.raises(ValueError, match="Unsupported array dimensionality 3"):
        sc.get.df(adata, {"bad_ndim": np.zeros((2, 2, 2))})

    df1 = pd.DataFrame({"x": [1, 2]}, index=adata.obs_names)
    with pytest.raises(ValueError, match="Duplicate column name"):
        sc.get.df(
            adata,
            {
                "dup_x": df1,
                "dup": pd.DataFrame({"x": [3, 4], "y": [5, 6]}, index=adata.obs_names),
            },
        )

    with pytest.raises(
        ValueError, match="All accessors must align along expected dimension"
    ):
        sc.get.df(adata, {"o": "obs1"}, dim="var")

    with pytest.raises(
        ValueError, match="All accessors must align along the same dimension"
    ):
        sc.get.df(adata, {"o": "obs1", "v": "gene_symbols"})


def test_repeated_gene_symbols():
    """Gene symbols column allows repeats, but we can't unambiguously get data for these values."""
    gene_symbols = [f"symbol_{i}" for i in ["a", "b", "b", "c"]]
    var_names = pd.Index([f"id_{i}" for i in ["a", "b.1", "b.2", "c"]])
    adata = sc.AnnData(
        np.arange(3 * 4, dtype=np.float32).reshape((3, 4)),
        var=pd.DataFrame({"gene_symbols": gene_symbols}, index=var_names),
    )

    with pytest.raises(KeyError, match="symbol_b"):
        sc.get.obs_df(adata, ["symbol_b"], gene_symbols="gene_symbols")

    expected = pd.DataFrame(
        np.arange(3 * 4).reshape((3, 4))[:, [0, 3]].astype(np.float32),
        index=adata.obs_names,
        columns=["symbol_a", "symbol_c"],
    )
    result = sc.get.obs_df(adata, ["symbol_a", "symbol_c"], gene_symbols="gene_symbols")

    pd.testing.assert_frame_equal(expected, result)


def test_backed_vs_memory(tmp_path: Path) -> None:
    """Compares backed vs. memory."""
    adata = pbmc68k_reduced()
    adata_file = tmp_path / "adata.h5ad"
    adata.write_h5ad(adata_file)
    adata_backed = sc.io.read(adata_file, backed="r")

    # use non-sequential list of genes
    genes = list(adata.var_names[20::-2])
    obs_names = ["bulk_labels", "n_genes"]
    pd.testing.assert_frame_equal(
        sc.get.obs_df(adata, keys=genes + obs_names),
        sc.get.obs_df(adata_backed, keys=genes + obs_names),
    )

    # use non-sequential list of cell indices
    cell_indices = list(adata.obs_names[30::-2])
    pd.testing.assert_frame_equal(
        sc.get.var_df(adata, keys=[*cell_indices, "highly_variable"]),
        sc.get.var_df(adata_backed, keys=[*cell_indices, "highly_variable"]),
    )


def test_column_content():
    """Uses a larger dataset to test column order and content."""
    adata = pbmc68k_reduced()

    # test that columns content is correct for obs_df
    cols = ["louvain", "n_counts", "n_genes"]
    query = [*cols, "CST3", "NKG7", "GNLY"]
    df = sc.get.obs_df(adata, query)
    for col in query:
        assert col in df
        np.testing.assert_array_equal(query, df.columns)
        np.testing.assert_array_equal(
            df[col].values, adata.obs[col] if col in cols else adata[:, col].X.ravel()
        )

    # test that columns content is correct for var_df
    cell_ids = list(adata.obs.sample(5).index)
    query = [*cell_ids, "highly_variable", "dispersions_norm", "dispersions"]
    df = sc.get.var_df(adata, query)
    np.testing.assert_array_equal(query, df.columns)
    for col in query:
        np.testing.assert_array_equal(
            df[col].values,
            adata[col, :].X.ravel() if col in cell_ids else adata.var[col],
        )


@pytest.mark.filterwarnings(
    "ignore:.*argument (layer|use_raw) is deprecated:FutureWarning"
)
def test_var_df(adata: AnnData):
    adata.varm["eye"] = np.eye(2, dtype=int)
    adata.varm["sparse"] = sparse.csr_matrix(np.eye(2), dtype="float64")  # noqa: TID251

    pd.testing.assert_frame_equal(
        sc.get.var_df(
            adata,
            keys=["cell2", "gene_symbols"],
            varm_keys=[("eye", 0), ("sparse", 1)],
        ),
        pd.DataFrame(
            {
                "cell2": [1, 1],
                "gene_symbols": ["genesymbol1", "genesymbol2"],
                "eye-0": [1, 0],
                "sparse-1": [0.0, 1.0],
            },
            index=adata.var_names,
        ),
    )
    pd.testing.assert_frame_equal(
        sc.get.var_df(adata, keys=["cell1", "gene_symbols"], layer="double"),
        pd.DataFrame(
            {"cell1": [2, 2], "gene_symbols": ["genesymbol1", "genesymbol2"]},
            index=adata.var_names,
        ),
    )
    # test only cells
    pd.testing.assert_frame_equal(
        sc.get.var_df(adata, keys=["cell1", "cell2"]),
        pd.DataFrame(
            {"cell1": [1, 1], "cell2": [1, 1]},
            index=adata.var_names,
        ),
    )
    # test only var columns
    pd.testing.assert_frame_equal(
        sc.get.var_df(adata, keys=["gene_symbols"]),
        pd.DataFrame(
            {"gene_symbols": ["genesymbol1", "genesymbol2"]},
            index=adata.var_names,
        ),
    )

    # test handling of duplicated keys (in this case repeated cell names)
    pd.testing.assert_frame_equal(
        sc.get.var_df(adata, keys=["cell1", "cell2", "cell2", "cell1"]),
        pd.DataFrame(
            {"cell1": [1, 1], "cell2": [1, 1]},
            index=adata.var_names,
        )[["cell1", "cell2", "cell2", "cell1"]],
    )

    badkeys = ["badkey1", "badkey2"]
    with pytest.raises(KeyError) as badkey_err:
        sc.get.var_df(adata, keys=badkeys)
    assert all(badkey_err.match(k) for k in badkeys)


@TRANSPOSE_PARAMS
def test_just_mapping_keys(dim, transform, func):
    # https://github.com/scverse/scanpy/issues/1634
    # Test for error where just passing obsm_keys, but not keys, would cause error.
    mapping_attr = f"{dim}m"
    kwargs = {f"{mapping_attr}_keys": [("array", 0), ("array", 1)]}

    adata = transform(
        sc.AnnData(
            X=np.zeros((5, 5)),
            obsm={
                "array": np.arange(10).reshape((5, 2)),
            },
        )
    )

    expected = pd.DataFrame(
        np.arange(10).reshape((5, 2)),
        index=getattr(adata, f"{dim}_names"),
        columns=["array-0", "array-1"],
    )
    result = func(adata, **kwargs)

    pd.testing.assert_frame_equal(expected, result)


##################################
# Test errors for obs_df, var_df #
##################################


def test_non_unique_cols_value_error():
    n_cells, n_genes = 5, 3
    adata = sc.AnnData(
        X=np.zeros((n_cells, n_genes)),
        obs=pd.DataFrame(
            np.arange(n_cells * 2).reshape((n_cells, 2)),
            columns=["repeated_col", "repeated_col"],
            index=[f"cell_{i}" for i in range(n_cells)],
        ),
        var=pd.DataFrame(
            index=[f"gene_{i}" for i in range(n_genes)],
        ),
    )
    with pytest.raises(ValueError, match=r"adata\.obs contains duplicated columns"):
        sc.get.obs_df(adata, ["repeated_col"])


@pytest.mark.filterwarnings("ignore:Variable names are not unique:UserWarning")
def test_non_unique_var_index_value_error():
    adata = sc.AnnData(
        X=np.ones((2, 3)),
        obs=pd.DataFrame(index=["cell-0", "cell-1"]),
        var=pd.DataFrame(index=["gene-0", "gene-0", "gene-1"]),
    )
    with pytest.raises(ValueError, match=r"adata\.var_names contains duplicated items"):
        sc.get.obs_df(adata, ["gene-0"])


def test_keys_in_both_obs_and_var_index_value_error():
    n_cells, n_genes = 5, 3
    adata = sc.AnnData(
        X=np.zeros((n_cells, n_genes)),
        obs=pd.DataFrame(
            np.arange(n_cells),
            columns=["var_id"],
            index=[f"cell_{i}" for i in range(n_cells)],
        ),
        var=pd.DataFrame(
            index=["var_id"] + [f"gene_{i}" for i in range(n_genes - 1)],
        ),
    )
    with pytest.raises(KeyError, match="var_id"):
        sc.get.obs_df(adata, ["var_id"])


@TRANSPOSE_PARAMS
def test_repeated_cols(dim, transform, func) -> None:
    with pytest.warns(ImplicitModificationWarning):
        adata = AnnData(
            np.ones((5, 10)),
            obs=pd.DataFrame(
                np.ones((5, 2)), columns=["a_column_name", "a_column_name"]
            ),
            var=pd.DataFrame(index=[f"gene-{i}" for i in range(10)]),
        )
    adata = transform(adata)
    # (?s) is inline re.DOTALL
    with pytest.raises(ValueError, match=rf"(?s)^adata\.{dim}.*a_column_name.*$"):
        func(adata, ["gene_5"])


@TRANSPOSE_PARAMS
def test_repeated_index_vals(dim, transform, func):
    # This one could be reverted, see:
    # https://github.com/scverse/scanpy/pull/1583#issuecomment-770641710
    alt_dim = ["obs", "var"][dim == "obs"]

    with pytest.warns(UserWarning, match=r"Variable names are not unique"):
        adata = AnnData(
            np.ones((5, 10)),
            var=pd.DataFrame(
                index=["repeated_id"] * 2 + [f"gene-{i}" for i in range(8)]
            ),
        )

    adata = transform(adata, expect_duplicates=True)

    with pytest.raises(
        ValueError,
        match=rf"(?s)adata\.{alt_dim}_names.*{alt_dim}_names_make_unique",
    ):
        func(adata, "gene_5")


@pytest.fixture(
    params=[
        "obs_df",
        "var_df",
        "obs_df:use_raw",
        "obs_df:gene_symbols",
        "obs_df:gene_symbols,use_raw",
    ]
)
def shared_key_adata(request):
    kind = request.param
    adata = sc.AnnData(
        np.arange(50).reshape((5, 10)),
        obs=dict(var_id=np.zeros(5)),
        var=pd.DataFrame(index=["var_id"] + [f"gene_{i}" for i in range(1, 10)]),
    )
    if kind == "obs_df":
        return (
            adata,
            sc.get.obs_df,
            r"'var_id'.* adata\.obs .* adata.var_names",
        )
    elif kind == "var_df":
        return (
            adata.T,
            sc.get.var_df,
            r"'var_id'.* adata\.var .* adata.obs_names",
        )
    elif kind == "obs_df:use_raw":
        adata.raw = adata
        adata.var_names = [f"gene_{i}" for i in range(10)]
        return (
            adata,
            partial(sc.get.obs_df, use_raw=True),
            r"'var_id'.* adata\.obs .* adata\.raw\.var_names",
        )
    elif kind == "obs_df:gene_symbols":
        adata.var["gene_symbols"] = adata.var_names
        adata.var_names = [f"gene_{i}" for i in range(10)]
        return (
            adata,
            partial(sc.get.obs_df, gene_symbols="gene_symbols"),
            r"'var_id'.* adata\.obs .* adata\.var\['gene_symbols'\]",
        )
    elif kind == "obs_df:gene_symbols,use_raw":
        base = adata.copy()
        adata.var["gene_symbols"] = adata.var_names
        adata.var_names = [f"gene_{i}" for i in range(10)]
        base.raw = adata
        return (
            base,
            partial(
                sc.get.obs_df,
                gene_symbols="gene_symbols",
                use_raw=True,
            ),
            r"'var_id'.* adata\.obs .* adata\.raw\.var\['gene_symbols'\]",
        )
    else:
        pytest.fail("add branch for new kind")


@pytest.mark.filterwarnings(
    "ignore:.*argument (layer|use_raw) is deprecated:FutureWarning"
)
def test_shared_key_errors(shared_key_adata):
    adata, func, regex = shared_key_adata

    # This should error
    with pytest.raises(KeyError, match=regex):
        func(adata, keys=["var_id"])

    # This shouldn't error
    _ = func(adata, keys=["gene_2"])


##############################
# rank_genes_groups_df tests #
##############################


@pytest.fixture(scope="module")
def adata_rgg_module() -> AnnData:
    a = np.zeros((20, 3))
    a[:10, 0] = 5
    adata = AnnData(
        a,
        obs=pd.DataFrame(
            {"celltype": list(chain(repeat("a", 10), repeat("b", 10)))},
            index=[f"cell{i}" for i in range(a.shape[0])],
        ),
        var=pd.DataFrame(index=[f"gene{i}" for i in range(a.shape[1])]),
    )
    sc.tl.rank_genes_groups(adata, groupby="celltype", method="wilcoxon", pts=True)
    return adata


@pytest.fixture
def adata_rgg(adata_rgg_module: AnnData) -> AnnData:
    return adata_rgg_module.copy()


def test_rank_genes_groups_df(adata_rgg: AnnData) -> None:
    dedf = sc.get.rank_genes_groups_df(adata_rgg, "a")
    assert dedf["pvals"].value_counts()[1.0] == 2
    adata_rgg.var["sym"] = adata_rgg.var_names.str.upper()
    dedf_sym = sc.get.rank_genes_groups_df(adata_rgg, "a", gene_symbols="sym")
    assert (dedf_sym["sym"] == dedf["names"].str.upper()).all()
    assert sc.get.rank_genes_groups_df(adata_rgg, "a", log2fc_max=0.1).shape[0] == 2
    assert sc.get.rank_genes_groups_df(adata_rgg, "a", log2fc_min=0.1).shape[0] == 1
    assert sc.get.rank_genes_groups_df(adata_rgg, "a", pval_cutoff=0.9).shape[0] == 1


def test_rank_genes_groups_df_error(adata_rgg: AnnData):
    with pytest.raises(KeyError):
        sc.get.rank_genes_groups_df(adata_rgg, "missing")


def test_rank_genes_groups_df_explicit_key(adata_rgg: AnnData):
    dedf = sc.get.rank_genes_groups_df(adata_rgg, "a")
    del adata_rgg.uns["rank_genes_groups"]
    sc.tl.rank_genes_groups(
        adata_rgg,
        groupby="celltype",
        method="wilcoxon",
        key_added="different",
        pts=True,
    )
    dedf2 = sc.get.rank_genes_groups_df(adata_rgg, "a", key="different")

    pd.testing.assert_frame_equal(dedf, dedf2)
    assert "pct_nz_group" in dedf2.columns
    assert "pct_nz_reference" in dedf2.columns


@pytest.mark.parametrize("index_name", [None, "pr1388"])
def test_rank_genes_groups_df_all_groups(adata_rgg: AnnData, index_name: str | None):
    if index_name is not None:
        adata_rgg.var_names.name = index_name
    dedf = sc.get.rank_genes_groups_df(adata_rgg, group=None)
    assert "a" in dedf["group"].unique()
    assert "b" in dedf["group"].unique()


##################
# _get_arr tests #
##################


@pytest.mark.parametrize(
    ("kw", "cls", "msg"),
    [
        pytest.param(
            dict(layer="a", obsm="b"),
            ValueError,
            r"Only one of `layer`, or `obsm` can be specified.",
            id="layer_and_obsm",
        ),
        pytest.param(dict(layer="b"), KeyError, r"'b'", id="missing_layer"),
    ],
)
def test_get_arr_errors(kw: sc.get._Rep, cls: type[Exception], msg: str) -> None:
    adata = AnnData(
        np.zeros((10, 10)),
        layers={"a": np.zeros((10, 10))},
        obsm={"b": np.zeros((10, 5))},
    )
    with pytest.raises(cls, match=msg):
        sc.get._get_arr(adata, **kw)


@pytest.mark.parametrize(
    "out",
    [
        pytest.param(None, id="default"),
        pytest.param("obsm.p", marks=needs.anndata_acc, id="acc"),
        pytest.param("obsm.X_pca", marks=needs.anndata_acc, id="acc-default"),
    ],
)
def test_pca(out: str | None) -> None:
    """`get.pca`’s `use` finds what `pp.pca` wrote with the same `out`."""
    adata = pbmc68k_reduced()
    sc.pp.pca(adata, n_comps=5, out=out or False)
    pca_adata = sc.get.pca(adata, use=out)

    assert pca_adata.shape == (adata.n_obs, 5)
    assert list(pca_adata.var_names) == [f"PC{i}" for i in range(1, 6)]
    assert np.all(np.diff(pca_adata.var["variance"]) <= 0)


@needs.anndata_acc
def test_obs_var_df_use(adata: AnnData) -> None:
    """`use` picks the layer, like the deprecated `layer`."""
    from anndata.acc import A

    pd.testing.assert_frame_equal(
        sc.get.obs_df(adata, keys=["gene2", "obs1"], use=A.layers["double"]),
        pd.DataFrame({"gene2": [2, 2], "obs1": [0, 1]}, index=adata.obs_names),
    )
    pd.testing.assert_frame_equal(
        sc.get.var_df(adata, keys=["cell1"], use="layers.double"),
        pd.DataFrame({"cell1": [2, 2]}, index=adata.var_names),
    )
    with pytest.raises(TypeError, match=r"`use` must be a layer"):
        sc.get.obs_df(adata, keys=["gene2"], use=A.obsm["eye"])
