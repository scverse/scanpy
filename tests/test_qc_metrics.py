from __future__ import annotations

from contextlib import nullcontext
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from anndata.tests.helpers import assert_equal
from fast_array_utils import stats
from scipy import sparse

import scanpy as sc
from scanpy._compat import CSCBase, DaskArray
from scanpy.preprocessing._qc import (
    describe_obs,
    describe_var,
    top_proportions,
    top_segment_proportions,
)
from testing.scanpy._helpers import as_sparse_dask_matrix, maybe_dask_process_context
from testing.scanpy._pytest.marks import needs
from testing.scanpy._pytest.params import ARRAY_TYPES, ARRAY_TYPES_MEM

if TYPE_CHECKING:
    from typing import Literal


@pytest.fixture
def adata() -> AnnData:
    rng = np.random.default_rng()
    a = rng.binomial(100, 0.005, (1000, 1000))
    adata = AnnData(
        sparse.csr_matrix(a),  # noqa: TID251
        obs=pd.DataFrame(index=[f"cell{i}" for i in range(a.shape[0])]),
        var=pd.DataFrame(index=[f"gene{i}" for i in range(a.shape[1])]),
    )
    return adata


def prepare_adata(adata: AnnData) -> AnnData:
    if isinstance(adata.X, DaskArray):
        adata.X = adata.X.rechunk((10, -1))
    adata.var["mito"] = np.concatenate((
        np.ones(100, dtype=bool),
        np.zeros(900, dtype=bool),
    ))
    adata.var["negative"] = False
    return adata


@pytest.fixture(params=ARRAY_TYPES)
def adata_prepared(request: pytest.FixtureRequest, adata: AnnData) -> AnnData:
    adata.X = request.param(adata.X)
    return prepare_adata(adata)


@pytest.mark.parametrize(
    "a",
    [np.ones((100, 100)), sparse.csr_matrix(np.ones((100, 100)))],  # noqa: TID251
    ids=["dense", "sparse"],
)
def test_proportions(a):
    prop = top_proportions(a, 100)
    assert (prop[:, -1] == 1).all()
    assert np.array_equal(np.sort(prop, axis=1), prop)
    assert np.apply_along_axis(lambda x: len(np.unique(x)) == 1, 0, prop).all()
    assert (prop[:, 49] == 0.5).all()


def test_segments_binary():
    a = np.concatenate([np.zeros((300, 50)), np.ones((300, 50))], 1)
    a = np.apply_along_axis(np.random.permutation, 1, a)
    seg = top_segment_proportions(a, [25, 50, 100])
    assert (seg[:, 0] == 0.5).all()
    assert (top_segment_proportions(a, [25]) == 0.5).all()
    assert (seg[:, 1] == 1.0).all()
    assert (seg[:, 2] == 1.0).all()
    segfull = top_segment_proportions(a, np.arange(100) + 1)
    propfull = top_proportions(a, 100)
    assert (segfull == propfull).all()


@pytest.mark.parametrize(
    "array_type", [*ARRAY_TYPES, pytest.param(sparse.coo_matrix, id="scipy_coo")]
)
def test_top_segments(request: pytest.FixtureRequest, array_type):
    if "dask" in array_type.__name__ and "1d_chunked" not in array_type.__name__:
        reason = "DaskArray with feature axis chunking not yet supported"
        request.applymarker(pytest.mark.xfail(reason=reason))
    a = array_type(np.ones((300, 100)))
    is_csc_dask = isinstance(a, DaskArray) and isinstance(a._meta, CSCBase)
    with (
        maybe_dask_process_context(),
        pytest.raises(ValueError, match=r"DaskArray must have csr")
        if is_csc_dask
        else nullcontext(),
    ):
        seg = top_segment_proportions(a, [50, 100])
    if is_csc_dask:
        return
    assert (seg[:, 0] == 0.5).all()
    assert (seg[:, 1] == 1.0).all()


@pytest.mark.parametrize(
    "array_type", [*ARRAY_TYPES, pytest.param(sparse.coo_matrix, id="scipy_coo")]
)
def test_top_proportions(request: pytest.FixtureRequest, array_type):
    if "dask" in array_type.__name__:
        reason = "DaskArray not yet supported"
        request.applymarker(pytest.mark.xfail(reason=reason))
    a = array_type(np.ones((300, 100)))
    # while dask is xfailed, since this relies on numba, we need to run it in the threaded context.
    with maybe_dask_process_context():
        segfull = top_segment_proportions(a, np.arange(100) + 1)
    propfull = top_proportions(a, 100)
    assert (segfull == propfull).all()


@pytest.mark.parametrize(
    "dtype",
    [np.int8, np.int16, np.uint8, np.uint16, np.uint32],
    ids=lambda d: d.__name__,
)
def test_top_segments_sparse_small_int(dtype):
    """Row sums must not overflow or fail for small integer dtypes."""
    dense = (
        np.random
        .default_rng(0)
        .integers(1, min(np.iinfo(dtype).max, 1000), (3, 60))
        .astype(dtype)
    )
    ns = np.array([5, 10])
    expected = top_segment_proportions(dense, ns)
    result = top_segment_proportions(sparse.csr_matrix(dense), ns)  # noqa: TID251
    np.testing.assert_allclose(result, expected)


# While many of these are trivial,
# they’re also just making sure the metrics are there
def test_qc_metrics(adata_prepared: AnnData):
    is_csc_dask = isinstance(adata_prepared.X, DaskArray) and isinstance(
        adata_prepared.X._meta, CSCBase
    )
    with (
        maybe_dask_process_context(),
        (
            pytest.raises(ValueError, match=r"DaskArray must have csr")
            if is_csc_dask
            else nullcontext()
        ),
    ):
        sc.pp.calculate_qc_metrics(
            adata_prepared, qc_vars=["mito", "negative"], out=False
        )
    if is_csc_dask:
        return
    x = (
        adata_prepared.X.compute()
        if isinstance(adata_prepared.X, DaskArray)
        else adata_prepared.X
    )
    max_x = x.max(axis=0)
    if isinstance(max_x, sparse.coo_matrix | sparse.coo_array):
        max_x = max_x.toarray()
    elif isinstance(max_x, DaskArray):
        max_x = max_x.compute()
    assert (adata_prepared.obs["n_genes_by_counts"] < adata_prepared.shape[1]).all()
    assert (
        adata_prepared.obs["n_genes_by_counts"]
        >= adata_prepared.obs["log1p_n_genes_by_counts"]
    ).all()
    assert (
        adata_prepared.obs["total_counts"] == stats.sum(adata_prepared.X, axis=1)
    ).all()
    assert (
        adata_prepared.obs["total_counts"] >= adata_prepared.obs["log1p_total_counts"]
    ).all()
    assert (
        adata_prepared.obs["total_counts_mito"]
        >= adata_prepared.obs["log1p_total_counts_mito"]
    ).all()
    assert (adata_prepared.obs["total_counts_negative"] == 0).all()
    assert (
        adata_prepared.obs["pct_counts_in_top_50_genes"]
        <= adata_prepared.obs["pct_counts_in_top_100_genes"]
    ).all()
    for col in filter(lambda x: "negative" not in x, adata_prepared.obs.columns):
        assert (adata_prepared.obs[col] >= 0).all()  # Values should be positive or zero
        assert (adata_prepared.obs[col] != 0).any().all()  # Nothing should be all zeros
        if col.startswith("pct_counts_in_top"):
            assert (adata_prepared.obs[col] <= 100).all()
            assert (adata_prepared.obs[col] >= 0).all()
    for col in adata_prepared.var.columns:
        assert (adata_prepared.var[col] >= 0).all()
    assert (adata_prepared.var["mean_counts"] < np.ravel(max_x)).all()
    assert (
        adata_prepared.var["mean_counts"] >= adata_prepared.var["log1p_mean_counts"]
    ).all()
    assert (
        adata_prepared.var["total_counts"] >= adata_prepared.var["log1p_total_counts"]
    ).all()


def test_qc_metrics_idempotent(adata_prepared: AnnData):
    is_csc_dask = isinstance(adata_prepared.X, DaskArray) and isinstance(
        adata_prepared.X._meta, CSCBase
    )
    with (
        maybe_dask_process_context(),
        (
            pytest.raises(ValueError, match=r"DaskArray must have csr")
            if is_csc_dask
            else nullcontext()
        ),
    ):
        sc.pp.calculate_qc_metrics(
            adata_prepared, qc_vars=["mito", "negative"], out=False
        )
        old_obs, old_var = adata_prepared.obs.copy(), adata_prepared.var.copy()
        sc.pp.calculate_qc_metrics(
            adata_prepared, qc_vars=["mito", "negative"], out=False
        )
    if is_csc_dask:
        return
    assert set(adata_prepared.obs.columns) == set(old_obs.columns)
    assert set(adata_prepared.var.columns) == set(old_var.columns)
    for col in adata_prepared.obs:
        assert np.allclose(adata_prepared.obs[col], old_obs[col])
    for col in adata_prepared.var:
        assert np.allclose(adata_prepared.var[col], old_var[col])


def test_qc_metrics_no_log1p(adata_prepared: AnnData):
    with (
        maybe_dask_process_context(),
        (
            pytest.raises(ValueError, match=r"DaskArray must have csr")
            if isinstance(adata_prepared.X, DaskArray)
            and isinstance(adata_prepared.X._meta, CSCBase)
            else nullcontext()
        ),
    ):
        sc.pp.calculate_qc_metrics(
            adata_prepared, qc_vars=["mito", "negative"], log1p=False, out=False
        )
    assert not np.any(adata_prepared.obs.columns.str.startswith("log1p_"))
    assert not np.any(adata_prepared.var.columns.str.startswith("log1p_"))


@needs.dask
@pytest.mark.parametrize("log1p", [True, False], ids=["log1p", "no_log1p"])
def test_dask_against_in_memory(adata, log1p):
    adata_as_dask = adata.copy()
    adata_as_dask.X = as_sparse_dask_matrix(adata.X)
    adata = prepare_adata(adata)
    adata_as_dask = prepare_adata(adata_as_dask)
    with maybe_dask_process_context():
        sc.pp.calculate_qc_metrics(
            adata_as_dask, qc_vars=["mito", "negative"], log1p=log1p, out=False
        )
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mito", "negative"], log1p=log1p, out=False
    )
    assert_equal(adata, adata_as_dask)


@pytest.fixture
def adata_mito() -> AnnData:
    rng = np.random.default_rng()
    return AnnData(
        X=rng.binomial(100, 0.005, (1000, 1000)),
        var=dict(
            mito=np.concatenate((np.ones(100, dtype=bool), np.zeros(900, dtype=bool)))
        ),
    )


@pytest.mark.parametrize("cls", ARRAY_TYPES_MEM)
@pytest.mark.parametrize(
    "qc_var_kind",
    [
        "str",
        "list",
        *(
            pytest.param(k, marks=needs.anndata_acc)
            for k in ["ref", "mapping", "multi"]
        ),
    ],
)
def test_qc_metrics_format(
    cls,
    adata_mito: AnnData,
    qc_var_kind: Literal["str", "list", "ref", "mapping", "multi"],
) -> None:
    """All forms of `qc_vars` name the metrics `mito`."""
    adata_mito.varm["masks"] = adata_mito.var[["mito"]]
    adata_mito.varm["arr"] = adata_mito.var[["mito"]].to_numpy()
    if qc_var_kind in {"str", "list"}:
        qc_var_param = "mito" if qc_var_kind == "str" else ["mito"]
    else:
        from anndata.acc import A

        qc_var_param = dict(
            ref=[A.var["mito"]],
            mapping={"mito": A.varm["arr"][:, 0]},
            multi=A.varm["masks"],
        )[qc_var_kind]
        with pytest.raises(ValueError, match=r"same source"):
            sc.pp.calculate_qc_metrics(
                adata_mito, qc_vars=[A.var["mito"], A.varm["arr"][:, 0]]
            )
    var = adata_mito.var.copy()
    sc.pp.calculate_qc_metrics(adata_mito, qc_vars=qc_var_param, out=False)
    adata = AnnData(X=cls(adata_mito.X), var=var, varm=adata_mito.varm)
    sc.pp.calculate_qc_metrics(adata, qc_vars=qc_var_param, out=False)
    assert "pct_counts_mito" in adata.obs  # named after the column
    assert np.allclose(adata.obs, adata_mito.obs)
    for col in adata.var:  # np.allclose doesn't like mix of types
        assert np.allclose(adata.var[col], adata_mito.var[col])


def test_qc_metrics_percentage(adata_mito: AnnData) -> None:  # In response to #421
    sc.pp.calculate_qc_metrics(adata_mito, percent_top=[])
    sc.pp.calculate_qc_metrics(adata_mito, percent_top=())
    sc.pp.calculate_qc_metrics(adata_mito, percent_top=None)
    sc.pp.calculate_qc_metrics(adata_mito, percent_top=[1, 2, 3, 10])
    sc.pp.calculate_qc_metrics(adata_mito, percent_top=[1])
    with pytest.raises(IndexError):
        sc.pp.calculate_qc_metrics(adata_mito, percent_top=[1, 2, 3, -5])
    with pytest.raises(IndexError):
        sc.pp.calculate_qc_metrics(adata_mito, percent_top=[20, 30, 1001])


@needs.anndata_acc
@pytest.mark.filterwarnings("ignore:.*use_raw is deprecated:FutureWarning")
def test_layer_raw(adata: AnnData):
    adata = adata.copy()
    adata.raw = adata.copy()
    adata.layers["counts"] = adata.X.copy()
    obs_orig, var_orig = sc.pp.calculate_qc_metrics(adata)
    sc.pp.log1p(adata)  # To be sure they aren't reusing it
    obs_layer, var_layer = sc.pp.calculate_qc_metrics(adata, use="layers.counts")
    obs_raw, var_raw = sc.pp.calculate_qc_metrics(adata, use_raw=True)
    assert np.allclose(obs_orig, obs_layer)
    assert np.allclose(obs_orig, obs_raw)
    assert np.allclose(var_orig, var_layer)
    assert np.allclose(var_orig, var_raw)


def test_inner_methods(adata: AnnData):
    adata = adata.copy()
    full_inplace = adata.copy()
    partial_inplace = adata.copy()
    obs_orig, var_orig = sc.pp.calculate_qc_metrics(adata)
    assert np.all(obs_orig == describe_obs(adata))
    assert np.all(var_orig == describe_var(adata))
    sc.pp.calculate_qc_metrics(full_inplace, out=False)
    describe_obs(partial_inplace, inplace=True)
    describe_var(partial_inplace, inplace=True)
    assert np.all(full_inplace.obs == partial_inplace.obs)
    assert np.all(full_inplace.var == partial_inplace.var)
    assert np.all(partial_inplace.obs[obs_orig.columns] == obs_orig)
    assert np.all(partial_inplace.var[var_orig.columns] == var_orig)


@needs.anndata_acc
def test_qc_metrics_out_acc(adata: AnnData) -> None:
    """A single accessor writes both tables as whole DataFrames named after it."""
    from anndata.acc import A

    adata = prepare_adata(adata)
    obs, var = sc.pp.calculate_qc_metrics(adata, qc_vars=["mito"], out=True)
    obs_cols, var_cols = set(adata.obs), set(adata.var)
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mito"], out=A.obsm["qc"])
    pd.testing.assert_frame_equal(adata.obsm["qc"], obs)
    pd.testing.assert_frame_equal(adata.varm["qc"], var)
    assert set(adata.obs) == obs_cols
    assert set(adata.var) == var_cols


@needs.anndata_acc
def test_qc_metrics_out_mapping(adata: AnnData) -> None:
    """A mapping writes only the tables it names, as whole `.obsm`/`.varm` DataFrames."""
    from anndata.acc import A

    adata = prepare_adata(adata)
    obs_before, var_before = adata.obs.copy(), adata.var.copy()
    obs, var = sc.pp.calculate_qc_metrics(adata, qc_vars=["mito"], out=True)
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mito"], out={"obs": A.obsm["qc"], "var": "varm.qc"}
    )
    pd.testing.assert_frame_equal(adata.obsm["qc"], obs)
    pd.testing.assert_frame_equal(adata.varm["qc"], var)
    pd.testing.assert_frame_equal(adata.obs, obs_before)
    pd.testing.assert_frame_equal(adata.var, var_before)

    sc.pp.calculate_qc_metrics(adata, out={"obs": A.obsm["only_obs"]})
    assert "only_obs" not in adata.varm
    with pytest.raises(TypeError, match=r"must be written to one of \['obsm'\]"):
        sc.pp.calculate_qc_metrics(adata, out={"obs": A.obs["x"]})


@pytest.mark.parametrize(
    "sparse_cls",
    [sparse.csr_array, sparse.csc_array],  # noqa: TID251
)
def test_sparse_qc_fallback_and_nonbool_masks(sparse_cls) -> None:
    rng = np.random.default_rng(42)
    dense = rng.integers(0, 10, size=(12, 20)).astype(np.float32)
    dense[dense < 5] = 0

    # Non-boolean integer masks fall back cleanly to match dense behavior
    var = pd.DataFrame(
        {
            "qc_a": np.array(
                [2 if j % 3 == 0 else 0 for j in range(20)], dtype=np.int64
            ),
            "qc_b": np.array(
                [5 if j % 4 == 0 else 0 for j in range(20)], dtype=np.int64
            ),
            "qc_bool": np.array([j % 3 == 0 for j in range(20)], dtype=bool),
        },
        index=[f"g{j}" for j in range(20)],
    )
    adata_sp = AnnData(sparse_cls(dense), var=var.copy())
    adata_dn = AnnData(dense.copy(), var=var.copy())
    obs_sp, var_sp = sc.pp.calculate_qc_metrics(
        adata_sp, qc_vars=["qc_a", "qc_b"], percent_top=None
    )
    obs_dn, var_dn = sc.pp.calculate_qc_metrics(
        adata_dn, qc_vars=["qc_a", "qc_b"], percent_top=None
    )
    pd.testing.assert_frame_equal(obs_sp, obs_dn, check_dtype=False)
    pd.testing.assert_frame_equal(var_sp, var_dn, check_dtype=False)

    # Explicit stored zeros in sparse matrix with boolean qc_vars
    sp_with_zeros = sparse_cls(dense)
    sp_with_zeros.data[0] = 0
    dense_with_zero = sp_with_zeros.toarray()
    obs_z_sp, var_z_sp = sc.pp.calculate_qc_metrics(
        AnnData(sp_with_zeros, var=var.copy()), qc_vars=["qc_bool"], percent_top=None
    )
    obs_z_dn, var_z_dn = sc.pp.calculate_qc_metrics(
        AnnData(dense_with_zero, var=var.copy()), qc_vars=["qc_bool"], percent_top=None
    )
    pd.testing.assert_frame_equal(obs_z_sp, obs_z_dn, check_dtype=False)
    pd.testing.assert_frame_equal(var_z_sp, var_z_dn, check_dtype=False)

    # Fallback path for n_qc > 64 boolean qc_vars
    from scanpy.preprocessing._qc import _sparse_qc_stats

    many_masks = {
        f"q{k}": np.array([(j + k) % 3 == 0 for j in range(20)]) for k in range(65)
    }
    assert _sparse_qc_stats(sparse_cls(dense), many_masks) is None
