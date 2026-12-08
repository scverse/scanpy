from __future__ import annotations

from contextlib import nullcontext
from typing import TYPE_CHECKING

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

import scanpy as sc
from scanpy._compat import CSBase, DaskArray
from scanpy._utils import _resolve_axis, get_literal_vals
from scanpy.get._aggregated import AggType
from testing.scanpy._helpers import assert_equal
from testing.scanpy._helpers.data import pbmc3k_processed
from testing.scanpy._pytest.marks import needs
from testing.scanpy._pytest.params import ARRAY_TYPES as ARRAY_TYPES_ALL
from testing.scanpy._pytest.params import (
    ARRAY_TYPES_DASK,
    ARRAY_TYPES_MEM,
    as_dense_jax_array,
    param_with,
)

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Literal

    from anndata.acc import AdAcc
    from numpy.typing import NDArray

    from scanpy._compat import CSRBase

VALID_ARRAY_TYPES = [
    param_with(
        at,
        marks=[
            pytest.mark.xfail(reason="aggregate not implemented for array-api arrays")
        ],
    )
    if at.id == "jax_array"
    else at
    for at in ARRAY_TYPES_ALL
    if at.id
    not in {
        "dask_array_dense",
        "dask_array_sparse",
    }
]


@pytest.fixture(params=get_literal_vals(AggType))
def metric(request: pytest.FixtureRequest) -> AggType:
    return request.param


def xfail_dask_median(
    adata: ad.AnnData,
    metric: AggType,
    request: pytest.FixtureRequest,
) -> None:
    if isinstance(adata.X, DaskArray) and metric == "median":
        reason = "Median calculation not implemented for Dask"
        request.applymarker(pytest.mark.xfail(reason=reason))


@pytest.mark.parametrize("axis", [0, 1])
@pytest.mark.parametrize("typ", ["str", pytest.param("ref", marks=needs.anndata_acc)])
def test_mask(axis: Literal[0, 1] | None, typ: Literal["str", "ref"]) -> None:
    blobs = sc.datasets.blobs()
    mask = blobs.obs["blobs"] == 0
    blobs.obs["mask_col"] = mask
    if axis == 1:
        blobs = blobs.T
    if typ == "str":
        ref = "mask_col"
    elif typ == "ref":
        from anndata.acc import A

        ref = A.obs["mask_col"] if axis == 0 else A.var["mask_col"]

    by_ref = sc.get.aggregate(blobs, "blobs", "sum", axis=axis, mask=ref)
    by_value = sc.get.aggregate(blobs, "blobs", "sum", axis=axis, mask=mask)

    assert_equal(by_ref, by_value)
    assert np.all(by_ref["0"].layers["sum"] == 0)


@pytest.mark.parametrize("array_type", VALID_ARRAY_TYPES)
@pytest.mark.parametrize("use_mask", [True, False], ids=["masked", "unmasked"])
@pytest.mark.parametrize("with_na", [True, False], ids=["na", "no_na"])
@pytest.mark.parametrize(
    "remove_unused_categories", [True, False], ids=["removed_unused", "all_categories"]
)
def test_aggregate_vs_pandas(
    metric: AggType,
    array_type,
    request: pytest.FixtureRequest,
    *,
    use_mask: bool,
    with_na: bool,
    remove_unused_categories: bool,
) -> None:
    adata = pbmc3k_processed().raw.to_adata()
    cat_col = adata.obs["louvain"]
    categories = cat_col.cat.categories
    with ad.settings.override(remove_unused_categories=remove_unused_categories):
        adata = adata[cat_col.isin(categories[:5]), :1_000].copy()
    adata.X = array_type(adata.X)
    if with_na:
        nas = list(range(0, adata.shape[0], 5))
        adata.obs.iloc[nas, adata.obs.columns.get_loc("louvain")] = pd.NA
    kwargs = {}
    if use_mask:
        mask = np.ones(adata.shape[0], dtype=bool)
        for excluded in range(0, adata.shape[0], 4):
            mask[excluded] = False
        kwargs["mask"] = mask
    xfail_dask_median(adata, metric, request)
    adata.obs["percent_mito_binned"] = pd.cut(adata.obs["percent_mito"], bins=5)
    result = sc.get.aggregate(
        adata, ["louvain", "percent_mito_binned"], metric, **kwargs
    )
    if isinstance(adata.X, DaskArray):
        adata.X = adata.X.compute()
    if use_mask:
        adata = adata[mask]
    if metric == "count_nonzero":
        expected = (
            (adata.to_df() != 0)
            .astype(np.float64)
            .join(adata.obs[["louvain", "percent_mito_binned"]])
            .groupby(["louvain", "percent_mito_binned"], observed=True)
            .agg("sum")
        )
    else:
        expected = (
            adata
            .to_df()
            .astype(np.float64)
            .join(adata.obs[["louvain", "percent_mito_binned"]])
            .groupby(["louvain", "percent_mito_binned"], observed=True)
            .agg(metric)
        )
    expected.index = expected.index.to_frame().astype("string").agg("_".join, axis=1)
    expected.index.name = None
    expected.columns.name = None
    if isinstance(result.layers[metric], DaskArray):
        result.layers[metric] = result.layers[metric].compute()
    result_df = result.to_df(layer=metric)
    result_df.index.name = None
    result_df.columns.name = None
    expected_counts = adata.obs.groupby(
        ["louvain", "percent_mito_binned"], observed=True
    ).size()
    assert result.obs["n_obs_aggregated"].tolist() == expected_counts.tolist()
    pd.testing.assert_frame_equal(result_df, expected, check_dtype=False, atol=1e-5)


@pytest.mark.parametrize("array_type", VALID_ARRAY_TYPES)
def test_aggregate_axis(
    array_type, metric: AggType, request: pytest.FixtureRequest
) -> None:
    adata = pbmc3k_processed().raw.to_adata()
    adata = adata[
        adata.obs["louvain"].isin(adata.obs["louvain"].cat.categories[:5]), :1_000
    ].copy()
    adata.X = array_type(adata.X)
    xfail_dask_median(adata, metric, request)
    expected = sc.get.aggregate(adata, ["louvain"], metric)
    actual = sc.get.aggregate(adata.T, ["louvain"], metric, axis=1)
    actual = actual.T
    assert_equal(expected, actual)


@pytest.mark.filterwarnings(
    "ignore:.*argument (layer|obsm|varm) is deprecated:FutureWarning"
)
def test_aggregate_entry() -> None:
    args = ("blobs", ["mean", "var", "count_nonzero"])

    adata = sc.datasets.blobs()
    x_result = sc.get.aggregate(adata, *args)
    # layer adata
    layer_adata = ad.AnnData(
        obs=adata.obs,
        var=adata.var,
        layers={"test": adata.X.copy()},
    )
    layer_result = sc.get.aggregate(layer_adata, *args, layer="test")
    obsm_adata = ad.AnnData(
        obs=adata.obs,
        var=adata.var,
        obsm={"test": adata.X.copy()},
    )
    obsm_result = sc.get.aggregate(obsm_adata, *args, obsm="test")
    varm_adata = ad.AnnData(
        obs=adata.var,
        var=adata.obs,
        varm={"test": adata.X.copy()},
    )
    varm_result = sc.get.aggregate(varm_adata, *args, varm="test")

    x_result_min = x_result.copy()
    del x_result_min.var
    x_result_min.var_names = [str(x) for x in np.arange(x_result_min.n_vars)]

    assert_equal(x_result, layer_result)
    assert_equal(x_result_min, obsm_result)
    assert_equal(x_result.layers, obsm_result.layers)
    assert_equal(x_result.layers, varm_result.T.layers)


def to_bad_chunking(x: CSRBase) -> DaskArray:
    import dask.array as da

    return da.from_array(
        x,
        chunks=(x.shape[0] // 2, x.shape[1] // 2),
        meta=sparse.csr_matrix(np.array([])),  # noqa: TID251
    )


def to_csc(x: CSRBase) -> DaskArray:
    import dask.array as da

    return da.from_array(
        x.tocsc(),
        chunks=(x.shape[0] // 2, x.shape[1]),
        meta=sparse.csc_matrix(np.array([])),  # noqa: TID251
    )


@needs.dask
@pytest.mark.parametrize(
    ("func", "error_msg"),
    [
        pytest.param(
            to_bad_chunking, r"Feature axis must be unchunked", id="bad_chunking"
        ),
    ],
)
def test_aggregate_bad_dask_array(
    func: Callable[[CSRBase], DaskArray], error_msg: str
) -> None:
    adata = pbmc3k_processed().raw.to_adata()
    adata.X = func(adata.X)
    # The implementation now rechunks the array to make the feature axis unchunked
    # instead of raising; ensure aggregation completes and returns a dask layer.
    result = sc.get.aggregate(adata, ["louvain"], "sum")
    assert isinstance(result.layers["sum"], DaskArray)


@needs.dask
@pytest.mark.parametrize("func", [["count_nonzero"], ["sum", "mean", "count_nonzero"]])
def test_aggregate_dask_multiple_funcs(func: list[AggType]) -> None:
    """A multi-func list incl. count_nonzero/sum must survive `.compute()` on dask."""
    import dask.array as da

    adata = sc.datasets.blobs()
    dask_adata = adata.copy()
    dask_adata.X = da.from_array(adata.X, chunks=(adata.shape[0] // 2, -1))
    expected = sc.get.aggregate(adata, "blobs", func=func)
    result = sc.get.aggregate(dask_adata, "blobs", func=func)
    for f in func:
        np.testing.assert_allclose(
            np.asarray(expected.layers[f]), np.asarray(result.layers[f])
        )


@pytest.mark.parametrize("axis_name", ["obs", "var"])
def test_aggregate_axis_specification(axis_name: Literal["obs", "var"]) -> None:
    axis, axis_name = _resolve_axis(axis_name)
    by = "blobs" if axis == 0 else "labels"

    adata = sc.datasets.blobs()
    adata.var["labels"] = np.tile(["a", "b"], adata.shape[1])[: adata.shape[1]]

    agg_index = sc.get.aggregate(adata, by=by, func="mean", axis=axis)
    agg_name = sc.get.aggregate(adata, by=by, func="mean", axis=axis_name)

    np.testing.assert_equal(agg_index.layers["mean"], agg_name.layers["mean"])

    if axis_name == "obs":
        agg_unspecified = sc.get.aggregate(adata, by=by, func="mean")
        np.testing.assert_equal(agg_name.layers["mean"], agg_unspecified.layers["mean"])


@pytest.mark.parametrize(
    ("matrix", "df", "keys", "metrics", "expected"),
    [
        pytest.param(
            np.block([
                [np.ones((2, 2)), np.zeros((2, 2))],
                [np.zeros((2, 2)), np.ones((2, 2))],
            ]),
            pd.DataFrame(
                {
                    "a": ["a", "a", "b", "b"],
                    "b": ["c", "d", "d", "d"],
                },
                index=["a_c", "a_d", "b_d1", "b_d2"],
            ),
            ["a", "b"],
            ["count_nonzero"],  # , "sum", "mean"],
            ad.AnnData(
                obs=pd.DataFrame(
                    {
                        "a": pd.Categorical(["a", "a", "b"]),
                        "b": pd.Categorical(["c", "d", "d"]),
                        "n_obs_aggregated": [1, 1, 2],
                    },
                    index=["a_c", "a_d", "b_d"],
                ),
                var=pd.DataFrame(index=[f"gene_{i}" for i in range(4)]),
                layers={
                    "count_nonzero": np.array([
                        [1, 1, 0, 0],
                        [1, 1, 0, 0],
                        [0, 0, 2, 2],
                    ]),
                    # "sum": np.array([[2, 0], [0, 2]]),
                    # "mean": np.array([[1, 0], [0, 1]]),
                },
            ),
            id="count_nonzero",
        ),
        pytest.param(
            np.block([
                [np.ones((2, 2)), np.zeros((2, 2))],
                [np.zeros((2, 2)), np.ones((2, 2))],
            ]),
            pd.DataFrame(
                {
                    "a": ["a", "a", "b", "b"],
                    "b": ["c", "d", "d", "d"],
                },
                index=["a_c", "a_d", "b_d1", "b_d2"],
            ),
            ["a", "b"],
            ["sum", "mean", "count_nonzero"],
            ad.AnnData(
                obs=pd.DataFrame(
                    {
                        "a": pd.Categorical(["a", "a", "b"]),
                        "b": pd.Categorical(["c", "d", "d"]),
                        "n_obs_aggregated": [1, 1, 2],
                    },
                    index=["a_c", "a_d", "b_d"],
                ),
                var=pd.DataFrame(index=[f"gene_{i}" for i in range(4)]),
                layers={
                    "sum": np.array([[1, 1, 0, 0], [1, 1, 0, 0], [0, 0, 2, 2]]),
                    "mean": np.array([[1, 1, 0, 0], [1, 1, 0, 0], [0, 0, 1, 1]]),
                    "count_nonzero": np.array([
                        [1, 1, 0, 0],
                        [1, 1, 0, 0],
                        [0, 0, 2, 2],
                    ]),
                },
            ),
            id="sum-mean-count_nonzero",
        ),
        pytest.param(
            np.block([
                [np.ones((2, 2)), np.zeros((2, 2))],
                [np.zeros((2, 2)), np.ones((2, 2))],
            ]),
            pd.DataFrame(
                {
                    "a": ["a", "a", "b", "b"],
                    "b": ["c", "d", "d", "d"],
                },
                index=["a_c", "a_d", "b_d1", "b_d2"],
            ),
            ["a", "b"],
            ["mean"],
            ad.AnnData(
                obs=pd.DataFrame(
                    {
                        "a": pd.Categorical(["a", "a", "b"]),
                        "b": pd.Categorical(["c", "d", "d"]),
                        "n_obs_aggregated": [1, 1, 2],
                    },
                    index=["a_c", "a_d", "b_d"],
                ),
                var=pd.DataFrame(index=[f"gene_{i}" for i in range(4)]),
                layers={
                    "mean": np.array([[1, 1, 0, 0], [1, 1, 0, 0], [0, 0, 1, 1]]),
                },
            ),
            id="mean",
        ),
        pytest.param(
            # explicit stored zero at (0, 0) must not be counted
            sparse.csr_array(([0.0, 3.0], ([0, 0], [0, 1])), shape=(1, 2)),  # noqa: TID251
            pd.DataFrame({"a": ["a"]}, index=["a"]),
            ["a"],
            ["count_nonzero"],
            ad.AnnData(
                obs=pd.DataFrame(
                    {"a": pd.Categorical(["a"]), "n_obs_aggregated": [1]}, index=["a"]
                ),
                var=pd.DataFrame(index=[f"gene_{i}" for i in range(2)]),
                layers={"count_nonzero": sparse.csr_array(np.array([[0, 1]]))},  # noqa: TID251
            ),
            id="count_nonzero-explicit-zero",
        ),
    ],
)
def test_aggregate_examples(
    matrix: NDArray[np.int64],
    df: pd.DataFrame,
    keys: list[str],
    metrics: list[AggType],
    expected: ad.AnnData,
) -> None:
    adata = ad.AnnData(
        X=matrix,
        obs=df,
        var=pd.DataFrame(index=[f"gene_{i}" for i in range(matrix.shape[1])]),
    )
    result = sc.get.aggregate(adata, by=keys, func=metrics)

    assert_equal(expected, result)


@pytest.mark.parametrize(
    ("label_cols", "expected"),
    [
        pytest.param(
            dict(
                a=pd.Categorical(["a", "b", "c"]),
                b=pd.Categorical(["d", "d", "f"]),
                c=pd.Categorical(["g", "h", "h"]),
            ),
            pd.Categorical(["a_d_g", "b_d_h", "c_f_h"]),
            id="three",
        ),
        pytest.param(
            dict(
                a=pd.Categorical(["a", "b", "c"]),
                b=pd.Categorical(["d", "d", "f"]),
            ),
            pd.Categorical(["a_d", "b_d", "c_f"]),
            id="two-1",
        ),
        pytest.param(
            dict(
                a=pd.Categorical(["a", "b", "c"]),
                c=pd.Categorical(["g", "h", "h"]),
            ),
            pd.Categorical(["a_g", "b_h", "c_h"]),
            id="two-2",
        ),
        pytest.param(
            dict(
                b=pd.Categorical(["d", "d", "f"]),
                c=pd.Categorical(["g", "h", "h"]),
            ),
            pd.Categorical(["d_g", "d_h", "f_h"]),
            id="two-3",
        ),
        pytest.param(
            dict(
                a=pd.Categorical(["a_b", "a"]),
                b=pd.Categorical(["c", "b_c"]),
            ),
            pd.Categorical(["a_b_c-1", "a_b_c"], categories=["a_b_c", "a_b_c-1"]),
            id="colliding-labels",
        ),
    ],
)
def test_combine_categories(
    label_cols: dict[str, pd.Categorical], expected: pd.Categorical
) -> None:
    from scanpy.get._aggregated import _combine_categories

    label_df = pd.DataFrame(label_cols)
    result, result_label_df = _combine_categories(label_df)

    assert isinstance(result, pd.Categorical)

    pd.testing.assert_extension_array_equal(result, expected)

    pd.testing.assert_index_equal(result.categories, result_label_df.index)

    reconstructed_df = (
        label_df.set_axis(result.astype(str)).loc[result.categories].astype(str)
    ).astype("category")
    pd.testing.assert_frame_equal(reconstructed_df, result_label_df)


@pytest.mark.parametrize("array_type", VALID_ARRAY_TYPES)
@pytest.mark.parametrize("keep_sparse", [True, False])
def test_aggregate_arraytype(
    array_type, metric: AggType, *, keep_sparse: bool, request: pytest.FixtureRequest
) -> None:
    adata = pbmc3k_processed().raw.to_adata()
    adata = adata[
        adata.obs["louvain"].isin(adata.obs["louvain"].cat.categories[:5]), :1_000
    ].copy()
    adata.X = array_type(adata.X)
    xfail_dask_median(adata, metric, request)
    aggregate = sc.get.aggregate(adata, ["louvain"], metric, keep_sparse=keep_sparse)

    # Resolve dask if present for type assertions
    layer = aggregate.layers[metric]

    if isinstance(adata.X, DaskArray):
        assert isinstance(layer, DaskArray)
        layer = layer.compute()
        adata.X = adata.X.compute()

        # Determine expected sparsity concisely
        if metric in {"mean", "var"}:
            expected_sparse = False
        elif metric in {"count_nonzero", "sum"}:
            expected_sparse = isinstance(adata.X, CSBase) and keep_sparse
        else:
            expected_sparse = False

        if expected_sparse:
            assert isinstance(layer, CSBase)
        else:
            assert isinstance(layer, np.ndarray)


@pytest.mark.filterwarnings(
    "ignore:.*argument (layer|obsm|varm) is deprecated:FutureWarning"
)
def test_aggregate_obsm_varm() -> None:
    adata_obsm = sc.datasets.blobs()
    adata_obsm.obs["blobs"] = adata_obsm.obs["blobs"].astype(str)
    adata_obsm.obsm["test"] = adata_obsm.X[:, ::2].copy()
    adata_varm = adata_obsm.T.copy()

    result_obsm = sc.get.aggregate(adata_obsm, "blobs", ["sum", "mean"], obsm="test")
    result_varm = sc.get.aggregate(adata_varm, "blobs", ["sum", "mean"], varm="test")

    assert_equal(result_obsm, result_varm.T)

    expected_sum = (
        pd
        .DataFrame(adata_obsm.obsm["test"], index=adata_obsm.obs_names)
        .groupby(adata_obsm.obs["blobs"], observed=True)
        .sum()
    )
    expected_mean = (
        pd
        .DataFrame(adata_obsm.obsm["test"], index=adata_obsm.obs_names)
        .groupby(adata_obsm.obs["blobs"], observed=True)
        .mean()
    )

    assert_equal(expected_sum.values, result_obsm.layers["sum"])
    assert_equal(expected_mean.values, result_obsm.layers["mean"])


@needs.anndata_acc
def test_aggregate_obsp_varp() -> None:
    from anndata.acc import A

    adata_obsp = sc.datasets.blobs()
    adata_obsp.obs["blobs"] = adata_obsp.obs["blobs"].astype(str)
    rng = np.random.default_rng(0)
    adata_obsp.obsp["test"] = rng.random((adata_obsp.n_obs, adata_obsp.n_obs))
    adata_varp = adata_obsp.T.copy()

    result_obsp = sc.get.aggregate(
        adata_obsp, A.obs["blobs"], "sum", use=A.obsp["test"]
    )
    result_varp = sc.get.aggregate(
        adata_varp, A.var["blobs"], "sum", use=A.varp["test"]
    )

    assert_equal(result_obsp, result_varp.T)

    expected_sum = (
        pd
        .DataFrame(adata_obsp.obsp["test"], index=adata_obsp.obs_names)
        .groupby(adata_obsp.obs["blobs"], observed=True)
        .sum()
    )
    assert_equal(expected_sum.values, result_obsp.layers["sum"])
    assert_equal(adata_obsp.obs_names, result_obsp.var_names)


@pytest.mark.filterwarnings(
    "ignore:.*argument (layer|obsm|varm) is deprecated:FutureWarning"
)
def test_aggregate_obsm_labels() -> None:
    from itertools import chain, repeat

    label_counts = [("a", 5), ("b", 3), ("c", 4)]
    blocks = [sparse.csr_array(np.ones((n, 1))) for _, n in label_counts]  # noqa: TID251
    obs_names = pd.Index([
        f"cell_{i:02d}" for i in range(sum(b.shape[0] for b in blocks))
    ])
    entry = pd.DataFrame(
        sparse.block_diag(blocks).toarray(),
        columns=[f"dim_{i}" for i in range(len(label_counts))],
        index=obs_names,
    )

    adata = ad.AnnData(
        obs=pd.DataFrame(
            {
                "labels": list(
                    chain.from_iterable(repeat(l, n) for (l, n) in label_counts)
                )
            },
            index=obs_names,
        ),
        var=pd.DataFrame(index=["gene_0"]),
        obsm={"entry": entry},
    )

    expected = ad.AnnData(
        obs=pd.DataFrame(
            {
                "labels": pd.Categorical([lc[0] for lc in label_counts]),
                "n_obs_aggregated": [lc[1] for lc in label_counts],
            },
            index=[lc[0] for lc in label_counts],
        ),
        var=pd.DataFrame(index=[f"dim_{i}" for i in range(3)]),
        layers={
            "sum": np.diag([n for _, n in label_counts]),
        },
    )
    result = sc.get.aggregate(adata, by="labels", func="sum", obsm="entry")
    assert_equal(expected, result)


@needs.anndata_acc
@pytest.mark.parametrize("axis", ["obs", "var"])
@pytest.mark.parametrize("attr", [pytest.param(None, id="x"), "layers", "obsm", "varm"])
@pytest.mark.parametrize("by", ["blobs", ["blobs", "extra"]], ids=["single", "multi"])
@pytest.mark.parametrize("use_str", [False, True], ids=["acc", "str"])
@pytest.mark.filterwarnings(
    "ignore:.*argument (layer|obsm|varm) is deprecated:FutureWarning"
)
def test_acc_api(
    *,
    axis: Literal["obs", "var"],
    attr: Literal["obsm", "varm", "layers"] | None,
    by: str | list[str],
    use_str: bool,
) -> None:
    if (attr == "obsm" and axis == "var") or (attr == "varm" and axis == "obs"):
        pytest.skip()

    from anndata.acc import A

    adata = sc.datasets.blobs()
    adata.obs["blobs"] = adata.obs["blobs"].astype(str)
    adata.obs["extra"] = np.tile(["a", "b"], adata.n_obs)[: adata.n_obs]
    if attr == "layers":
        adata.layers["test"] = adata.X.copy()
        del adata.X
    elif attr in {"obsm", "varm"}:
        adata.obsm["test"] = adata.X[:, ::2].copy()
        del adata.X
    if axis == "var":
        adata = adata.T.copy()

    old = sc.get.aggregate(
        *(adata, by, ["sum", "mean"]),
        axis=axis,
        **({} if attr is None else {attr.removesuffix("s"): "test"}),
    )
    use = A.X if attr is None else getattr(A, attr)["test"]
    new = sc.get.aggregate(
        *(adata, getattr(A, axis)[by], ["sum", "mean"]),
        use=("X" if attr is None else f"{attr}.test") if use_str else use,
    )

    assert_equal(old, new)


@needs.anndata_acc
@pytest.mark.parametrize(
    ("mk_args", "exc_cls", "pat"),
    [
        pytest.param(
            lambda _: dict(axis=0), TypeError, r"axis.*cannot be used", id="axis"
        ),
        pytest.param(
            lambda _: dict(layer="x"),
            TypeError,
            r"use.*cannot be combined.*layer",
            id="layer",
        ),
        pytest.param(
            lambda a: dict(use=a.obsm["test"][:, 0]),
            TypeError,
            r"`use` must be a `LayerAcc`.*or.*`MultiAcc`",
            id="use-type",
        ),
        pytest.param(
            lambda a: dict(by=[a.obs["blobs"], a.var.index]),
            ValueError,
            "same single axis",
            id="by-dims",
        ),
        pytest.param(
            lambda a: dict(by=[a.obs["blobs"], a.X[:, "0"]]),
            ValueError,
            "same source",
            id="by-sources",
        ),
        pytest.param(
            lambda a: dict(use=a.varm["test"]),
            ValueError,
            r"`dim`.*'obs'.*`use`.*.var.",
            id="use-dim",
        ),
    ],
)
@pytest.mark.filterwarnings(
    "ignore:.*argument (layer|obsm|varm) is deprecated:FutureWarning"
)
def test_acc_api_errors(
    mk_args: Callable[[AdAcc], dict], exc_cls: type[Exception], pat: str
) -> None:
    from anndata.acc import A

    adata = sc.datasets.blobs()
    adata.obs["blobs"] = adata.obs["blobs"].astype(str)
    adata.varm["test"] = adata.X.T[:, ::2].copy()
    adata.obsp["connectivities"] = np.eye(adata.n_obs)
    kwargs = mk_args(A)
    kwargs.setdefault("by", A.obs["blobs"])

    with pytest.raises(exc_cls, match=pat):
        sc.get.aggregate(adata, func="sum", **kwargs)


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        pytest.param(
            dict(layer="test", obsm="test"),
            r"Only one of `layer`, or `obsm` can be specified",
            id="layer-and-obsm",
        ),
        pytest.param(
            dict(obsm="test", axis=1),
            r"`obsm` cannot be used when `dim` is `var`",
            id="obsm-axis-var",
        ),
        pytest.param(
            dict(varm="test", axis=0),
            r"`varm` cannot be used when `dim` is `obs`",
            id="varm-axis-obs",
        ),
        pytest.param(dict(axis="foo"), r"was 'foo'", id="bad-axis-value"),
    ],
)
@pytest.mark.filterwarnings(
    "ignore:.*argument (layer|obsm|varm) is deprecated:FutureWarning"
)
def test_old_api_errors(kwargs: dict, match: str) -> None:
    adata = sc.datasets.blobs()
    adata.layers["test"] = adata.X.copy()
    adata.obsm["test"] = adata.X.copy()
    adata.varm["test"] = np.column_stack([adata.X[0], adata.X[1]])
    with pytest.raises((TypeError, ValueError), match=match):
        sc.get.aggregate(adata, by="blobs", func="sum", **kwargs)


def test_error_by_invalid_type() -> None:
    adata = sc.datasets.blobs()
    with pytest.raises(TypeError, match=r"not iterable"):
        sc.get.aggregate(adata, 123, "sum")  # type: ignore[arg-type]


def test_error_dispatch_not_implemented() -> None:
    adata = sc.datasets.blobs()
    with pytest.raises(NotImplementedError):
        sc.get.aggregate(adata.X, adata.obs["blobs"], "sum")  # type: ignore[arg-type]


@needs.anndata_acc
def test_by_obsm_slice() -> None:
    """Test that not only `.obs`/`.var` are supported."""
    from anndata.acc import A

    adata = sc.datasets.blobs()
    adata.obs["blobs"] = adata.obs["blobs"].astype(str)
    adata.obsm["thing"] = np.column_stack([
        adata.obs["blobs"].astype(int).to_numpy(),
        np.zeros(adata.n_obs, dtype=int),
    ])

    result = sc.get.aggregate(adata, by=A.obsm["thing"][:, 0], func=["sum", "mean"])
    expected = sc.get.aggregate(adata, by="blobs", func=["sum", "mean"])

    np.testing.assert_allclose(result.layers["sum"], expected.layers["sum"])
    np.testing.assert_allclose(result.layers["mean"], expected.layers["mean"])
    pd.testing.assert_series_equal(
        result.obs["n_obs_aggregated"], expected.obs["n_obs_aggregated"]
    )


def test_factors() -> None:
    from itertools import product

    obs = pd.DataFrame(product(range(5), repeat=4), columns=list("abcd"))
    obs.index = [f"cell_{i:04d}" for i in range(obs.shape[0])]
    adata = ad.AnnData(
        X=np.arange(obs.shape[0]).reshape(-1, 1),
        obs=obs,
    )

    res = sc.get.aggregate(adata, by=["a", "b", "c", "d"], func="sum")
    np.testing.assert_equal(res.layers["sum"], adata.X)


def test_nan() -> None:
    x = np.arange(6) + np.arange(6)[:, None]
    obs = pd.DataFrame(
        dict(
            cell_type=[np.nan, np.nan, "B", "C", "B", "B"],
            sample_id=["s1", "s1", "s1", "s2", "s2", "s2"],
            patient_type=[*(["responder"] * 3), *(["control"] * 3)],
        ),
        index=[f"cell{i}" for i in range(x.shape[0])],
    )
    adata = ad.AnnData(x, obs=obs)

    adata_agg = sc.get.aggregate(
        adata, by=["sample_id", "patient_type", "cell_type"], func="sum"
    )

    assert adata_agg.obs.index.tolist() == [
        "s1_responder_B",
        "s2_control_B",
        "s2_control_C",
    ]
    assert adata_agg.obs["n_obs_aggregated"].tolist() == [1, 2, 1]


def _to_dense_array(x):
    """Normalize various array-like objects to a dense numpy array for comparison.

    Handles `DaskArray` by computing, sparse matrices by converting to dense,
    and ensures a numpy ndarray is returned.
    """
    if isinstance(x, DaskArray):
        x = x.compute()
    if isinstance(x, CSBase):
        x = x.toarray()
    return np.asarray(x)


@needs.dask
@pytest.mark.parametrize("array_type", ARRAY_TYPES_DASK)
def test_aggregate_dask_vs_regular(
    array_type, metric: AggType, request: pytest.FixtureRequest
):
    adata = pbmc3k_processed().raw.to_adata()
    adata = adata[
        adata.obs["louvain"].isin(adata.obs["louvain"].cat.categories[:5]), :1_000
    ].copy()

    # expected result
    expected = sc.get.aggregate(adata, ["louvain"], metric)

    # create dask array
    adata.X = array_type(adata.X)
    xfail_dask_median(adata, metric, request)

    # dask result
    dask_res = sc.get.aggregate(adata, ["louvain"], metric)

    # check results
    a = _to_dense_array(expected.layers[metric])
    b = _to_dense_array(dask_res.layers[metric])
    np.testing.assert_allclose(a, b, atol=1e-6)


@pytest.mark.parametrize("array_type", ARRAY_TYPES_MEM)
def test_var_no_catastrophic_cancellation(
    request: pytest.FixtureRequest, array_type
) -> None:
    # Values of the form `offset + tiny_noise` make the textbook two-pass
    # formula sum(x**2)/n - (sum(x)/n)**2 lose ~all precision: both terms are
    # ~n*offset**2 ≈ 1e19 in float64 (precision ~1e3) but their difference is
    # the variance ~1e-3, far below the rounding noise. Welford's online
    # algorithm avoids the subtraction entirely.
    if array_type is as_dense_jax_array:
        request.applymarker(
            pytest.mark.xfail(reason="aggregate not implemented for jax arrays")
        )
    n_per_group, n_features = 1000, 4
    offset, std = 1e8, 1e-3
    groups = ["a", "b"]
    x = np.vstack([
        offset
        + std * np.random.default_rng().standard_normal((n_per_group, n_features))
        for _ in groups
    ])
    obs = pd.DataFrame(
        {"group": pd.Categorical(np.repeat(groups, n_per_group))},
        index=[f"cell_{i}" for i in range(x.shape[0])],
    )
    adata = ad.AnnData(X=array_type(x), obs=obs)

    expected = np.vstack([
        np.var(x[i * n_per_group : (i + 1) * n_per_group], axis=0, ddof=0)
        for i in range(len(groups))
    ])
    # Sanity: textbook formula on this data is either catastrophically wrong by a large magnitude relative to the expected
    # or the sum-sq and sq-sum in naive are literally identical due to precision errors at the upper bound of the range.
    naive = np.vstack([
        (xg**2).mean(axis=0) - xg.mean(axis=0) ** 2
        for xg in (
            x[i * n_per_group : (i + 1) * n_per_group] for i in range(len(groups))
        )
    ])
    diff_magnitude = np.abs(naive - expected) / expected
    all_large = (diff_magnitude > 1e5).all()
    if not all_large:
        does_naive_fully_cancel = naive == 0
        assert does_naive_fully_cancel.any()
        assert (diff_magnitude[does_naive_fully_cancel] == 1).all()

    result = sc.get.aggregate(adata, by="group", func="var", dof=0).layers["var"]
    if isinstance(result, DaskArray):
        result = result.compute()
    np.testing.assert_allclose(result, expected, rtol=1e-4)


@needs.dask
@pytest.mark.parametrize("dof", [0, 1, 4])
def test_aggregate_var_group_matches_dof(dof: int) -> None:
    # Guards that a one-observation (or n_obs==dof) group's variance is nan (not 0), and that a
    # group split into single-observation chunks keeps its correct variance
    # rather than being corrupted to nan by the dask per-chunk combine.
    import dask.array as da

    run_size = max(1, dof)
    x = np.array(([1.0] * run_size) + ([2.0] * run_size) + ([3.0] * run_size)).reshape(
        3 * run_size, 1
    )
    obs = pd.DataFrame(
        {
            "group": pd.Categorical(
                (["a"] * run_size) + (["b"] * run_size) + (["a"] * run_size)
            )
        },
        index=[f"cell_{i}" for i in range(x.shape[0])],
    )
    with (
        pytest.warns(RuntimeWarning, match=r".*groups \['b'\] will be nan.*")
        if dof > 0
        else nullcontext()
    ):
        in_memory = sc.get.aggregate(
            ad.AnnData(X=x, obs=obs), "group", "var", dof=dof
        ).layers["var"]
    # tests chunks that contain run_size item i.e., chunk matches dof
    dask_x = da.from_array(x, chunks=(run_size, -1))
    dask = (
        sc.get
        .aggregate(ad.AnnData(X=dask_x, obs=obs), "group", "var", dof=dof)
        .layers["var"]
        .compute()
    )
    # equal_nan=True by default
    np.testing.assert_allclose(in_memory, dask)
    var = dict(zip(["a", "b"], in_memory[:, 0], strict=True))
    for cat in ["a", "b"]:
        with (
            pytest.warns(
                RuntimeWarning, match=r"((Degrees of freedom.*)|(.*invalid value.*))"
            )
            if dof > 0 and cat == "b"
            else nullcontext()
        ):
            np.testing.assert_equal(
                var[cat], np.var(x[(obs["group"] == cat).to_numpy()], ddof=dof)
            )
