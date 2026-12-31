from __future__ import annotations

import warnings
from contextlib import nullcontext
from importlib.util import find_spec
from typing import TYPE_CHECKING, NamedTuple

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from anndata.tests.helpers import asarray, assert_equal
from fast_array_utils import conv
from numpy.testing import assert_allclose
from scipy import sparse

import scanpy as sc
from scanpy._compat import CSBase
from scanpy._utils.random import _LegacyRng
from scanpy.preprocessing._simple import _downsample_array
from testing.scanpy._helpers import (
    check_rep_mutation,
    check_rep_results,
    maybe_dask_process_context,
)
from testing.scanpy._helpers.data import pbmc3k, pbmc68k_reduced
from testing.scanpy._pytest.marks import needs
from testing.scanpy._pytest.params import (
    ARRAY_TYPES,
    ARRAY_TYPES_SPARSE,
    as_dense_jax_array,
)

if TYPE_CHECKING:
    from collections.abc import Callable
    from pathlib import Path
    from typing import Any, Literal

    from numpy.typing import DTypeLike, NDArray


class _MatrixFormat(NamedTuple):
    callback: Callable[[NDArray], CSBase | NDArray]
    is_sparse: bool

    def __call__(self, x: NDArray) -> CSBase | NDArray:
        return self.callback(x)


@pytest.fixture(params=[np.asarray, sparse.csr_matrix, sparse.csc_matrix])  # noqa: TID251
def count_matrix_format(request: pytest.FixtureRequest) -> _MatrixFormat:
    is_sparse = isinstance(request.param, type) and issubclass(request.param, CSBase)
    return _MatrixFormat(request.param, is_sparse=is_sparse)


@pytest.fixture(params=[np.int64, np.float32, np.float64])
def dtype(request: pytest.FixtureRequest) -> DTypeLike:
    return request.param


@pytest.fixture(params=[True, False], ids=["zero_center", "no_zero_center"])
def zero_center(request: pytest.FixtureRequest) -> bool:
    return request.param


def test_log1p(tmp_path: Path) -> None:
    rng = np.random.default_rng()
    a = rng.random((200, 10)).astype(np.float32)
    a_log = np.log1p(a)
    ad = AnnData(a.copy())
    ad2 = AnnData(a.copy())
    ad3 = AnnData(a.copy())
    ad3.filename = tmp_path / "test.h5ad"
    sc.pp.log1p(ad)
    assert np.allclose(ad.X, a_log)
    sc.pp.log1p(ad2, chunked=True)
    assert np.allclose(ad2.X, ad.X)
    sc.pp.log1p(ad3, chunked=True)
    assert np.allclose(ad3.X, ad.X)

    # Test base
    ad4 = AnnData(a)
    sc.pp.log1p(ad4, base=2)
    assert np.allclose(ad4.X, a_log / np.log(2))


@pytest.fixture(params=[None, 2])
def base(request):
    return request.param


@pytest.mark.filterwarnings(r"ignore:.*argument (obsm|layer).*deprecated:FutureWarning")
@pytest.mark.parametrize(
    ("kwargs", "expect_warning"),
    [
        pytest.param({}, True, id="X"),
        pytest.param({"layer": "spliced"}, False, id="layer"),
        pytest.param({"obsm": "rep"}, False, id="obsm"),
        pytest.param({"use": "obsm.rep"}, False, id="use", marks=needs.anndata_acc),
    ],
)
def test_log1p_already_transformed_warning(
    caplog: pytest.LogCaptureFixture, kwargs: dict[str, str], *, expect_warning: bool
) -> None:
    """Only warn when the representation being transformed is `X`."""
    a = np.random.default_rng(0).random((20, 5)).astype(np.float32)
    adata = AnnData(a.copy(), layers={"spliced": a.copy()}, obsm={"rep": a.copy()})
    sc.pp.log1p(adata)
    caplog.clear()
    sc.pp.log1p(adata, **kwargs)
    assert ("already log-transformed" in caplog.text) is expect_warning


def test_log1p_rep(count_matrix_format: _MatrixFormat, base, dtype: DTypeLike) -> None:
    x = count_matrix_format(
        np.abs(sparse.random(100, 200, density=0.3, dtype=dtype)).toarray()
    )
    check_rep_mutation(sc.pp.log1p, x, base=base)
    check_rep_results(_log1p_no_marker, x, base=base)


def _log1p_no_marker(adata: AnnData, **kwargs) -> None:
    """`sc.pp.log1p`, minus the `.X`-only `.uns['log1p']` (see `test_log1p_marks_only_x`)."""
    sc.pp.log1p(adata, **kwargs)
    adata.uns.pop("log1p", None)


def _random_probs(n: int, frac_zero: float) -> NDArray[np.float64]:
    """Generate a random probability distribution of `n` values between 0 and 1."""
    rng = np.random.default_rng()
    probs = rng.integers(0, 10000, n).astype(np.float64)
    probs[probs < np.quantile(probs, frac_zero)] = 0
    probs /= probs.sum()
    np.testing.assert_almost_equal(probs.sum(), 1)
    return probs


@pytest.mark.parametrize("array_type", ARRAY_TYPES)
@pytest.mark.parametrize("which", ["copy", "inplace", "array"])
@pytest.mark.parametrize(
    ("axis", "f_or_n", "replace"),
    [
        pytest.param(0, 40, False, id="obs-40-no_replace"),
        pytest.param(0, 0.1, False, id="obs-0.1-no_replace"),
        pytest.param(0, 201, True, id="obs-201-replace"),
        pytest.param(0, 1, True, id="obs-1-replace"),
        pytest.param(1, 10, False, id="var-10-no_replace"),
        pytest.param(1, 11, True, id="var-11-replace"),
        pytest.param(1, 2.0, True, id="var-2.0-replace"),
    ],
)
@pytest.mark.parametrize(
    "ps",
    [
        dict(obs=None, var=None),
        dict(obs=np.tile([True, False], 100), var=np.tile([True, False], 5)),
        dict(obs=_random_probs(200, 0.3), var=_random_probs(10, 0.7)),
    ],
    ids=["all", "mask", "p"],
)
def test_sample(
    *,
    request: pytest.FixtureRequest,
    array_type: Callable[[np.ndarray], np.ndarray | CSBase],
    which: Literal["copy", "inplace", "array"],
    axis: Literal[0, 1],
    f_or_n: float | int,  # noqa: PYI041
    replace: bool,
    ps: dict[Literal["obs", "var"], NDArray[np.bool] | None],
):
    adata = AnnData(array_type(np.ones((200, 10))))
    p = ps["obs" if axis == 0 else "var"]
    expected = int(adata.shape[axis] * f_or_n) if isinstance(f_or_n, float) else f_or_n
    if p is not None and not replace and expected > (n_possible := (p != 0).sum()):
        reason = f"Can’t draw {expected} out of {n_possible}"
        request.applymarker(pytest.mark.xfail(reason=reason))

    # ignoring this warning declaratively is a pain so do it here
    if find_spec("dask"):
        import dask.array as da

        warnings.filterwarnings("ignore", category=da.PerformanceWarning)
    # can’t guarantee that duplicates are drawn when `replace=True`,
    # so we just ignore the warning instead using `with pytest.warns(...)`
    warnings.filterwarnings(
        "ignore" if replace else "error", r".*names are not unique", UserWarning
    )
    rv = sc.pp.sample(
        adata.X if which == "array" else adata,
        f_or_n if isinstance(f_or_n, float) else None,
        n=f_or_n if isinstance(f_or_n, int) else None,
        replace=replace,
        axis=axis,
        # `copy` only effects AnnData inputs
        copy=dict(copy=True, inplace=False, array=False)[which],
        p=p,
    )

    match which:
        case "copy":
            subset = rv
            assert rv is not adata
            assert adata.shape == (200, 10)
        case "inplace":
            subset = adata
            assert rv is None
        case "array":
            subset, indices = rv
            assert len(indices) == expected
            assert adata.shape == (200, 10)
        case _:
            pytest.fail(f"Unknown `{which=}`")

    assert subset.shape == ((expected, 10) if axis == 0 else (200, expected))


@pytest.mark.parametrize(
    ("args", "exc", "pattern"),
    [
        pytest.param(
            dict(), TypeError, r"Either `fraction` or `n` must be set", id="empty"
        ),
        pytest.param(
            dict(n=10, fraction=0.2),
            TypeError,
            r"Providing both `fraction` and `n` is not allowed",
            id="both",
        ),
        pytest.param(
            dict(fraction=2),
            ValueError,
            r"If `replace=False`, `fraction=2` needs to be",
            id="frac>1",
        ),
        pytest.param(
            dict(fraction=-0.3),
            ValueError,
            r"`fraction=-0\.3` needs to be nonnegative",
            id="frac<0",
        ),
        pytest.param(
            dict(n=3, p=np.ones(200, dtype=np.int32)),
            ValueError,
            r"mask/probabilities array must be boolean or floating point",
            id="type(p)",
        ),
    ],
)
def test_sample_error(args: dict[str, Any], exc: type[Exception], pattern: str):
    adata = AnnData(np.ones((200, 10)))
    with pytest.raises(exc, match=pattern):
        sc.pp.sample(adata, **args)


def test_sample_backwards_compat():
    expected = np.array([
        *[26, 86, 2, 55, 75, 93, 16, 73, 54, 95],
        *[53, 92, 78, 13, 7, 30, 22, 24, 33, 8],
    ])
    legacy_result, indices = sc.pp.subsample(np.arange(100), n_obs=20)
    assert np.array_equal(indices, legacy_result), "arange choices should match indices"
    assert np.array_equal(legacy_result, expected)


def test_sample_copy_backed(tmp_path):
    rng = np.random.default_rng()
    adata_m = AnnData(rng.random((200, 10)).astype(np.float32))
    adata_d = adata_m.copy()
    adata_d.filename = tmp_path / "test.h5ad"

    assert sc.pp.sample(adata_d, n=40, copy=True).shape == (40, 10)
    np.testing.assert_array_equal(
        sc.pp.sample(adata_m, n=40, copy=True, rng=0).X,
        sc.pp.sample(adata_d, n=40, copy=True, rng=0).X,
    )


def test_sample_copy_backed_error(tmp_path: Path) -> None:
    rng = np.random.default_rng()
    adata_d = AnnData(rng.random((200, 10)).astype(np.float32))
    adata_d.filename = tmp_path / "test.h5ad"
    with pytest.raises(NotImplementedError):
        sc.pp.sample(adata_d, n=40, copy=False)


@pytest.mark.parametrize("array_type", ARRAY_TYPES)
@pytest.mark.parametrize("max_value", [None, 1.0], ids=["no_clip", "clip"])
def test_scale_matrix_types(
    *,
    array_type: Callable,
    zero_center: bool,
    max_value: float | None,
):
    adata = pbmc68k_reduced()
    adata.X = adata.raw.X
    adata_casted = adata.copy()
    adata_casted.X = array_type(adata_casted.raw.X)
    warn_ctx = pytest.warns(UserWarning, match=r"zero-centering.*densifies")
    with warn_ctx if zero_center else nullcontext():
        sc.pp.scale(adata, zero_center=zero_center, max_value=max_value)
        adata.X = conv.to_dense(adata.X)
    with (
        (
            warn_ctx
            if zero_center
            and any(pat in array_type.__name__ for pat in ("sparse", "csc", "csr"))
            else nullcontext()
        ),
        maybe_dask_process_context(),
    ):
        sc.pp.scale(adata_casted, zero_center=zero_center, max_value=max_value)
        if is_dask := ("dask" in array_type.__name__):
            assert not isinstance(adata_casted.X._meta, np.matrix)
        adata_casted.X = conv.to_dense(adata_casted.X, to_cpu_memory=True)
    assert_allclose(
        adata_casted.X,
        adata.X,
        rtol=1e-1 if is_dask else 1e-5,
        atol=1e-1 if is_dask else 1e-5,
    )


@pytest.mark.parametrize("array_type", ARRAY_TYPES_SPARSE)
def test_scale_zero_center_warns_dask_sparse(array_type):
    adata = pbmc68k_reduced()
    adata.X = adata.raw.X
    adata_casted = adata.copy()
    adata_casted.X = array_type(adata_casted.raw.X)
    with pytest.warns(UserWarning, match=r"zero-center.*densifies"):
        sc.pp.scale(adata_casted)
    with pytest.warns(UserWarning, match=r"zero-center.*densifies"):
        sc.pp.scale(adata)
    assert_allclose(adata_casted.X, adata.X, rtol=1e-5, atol=1e-5)


def test_scale():
    adata = pbmc68k_reduced()
    adata.X = adata.raw.X
    v = adata[:, 0 : adata.shape[1] // 2]
    # Should turn view to copy https://github.com/scverse/anndata/issues/171#issuecomment-508689965
    assert v.is_view
    with (
        pytest.warns(UserWarning, match=r"zero-center.*densifies"),
        pytest.warns(UserWarning, match=r"Received a view"),
    ):
        sc.pp.scale(v)
    assert not v.is_view
    assert_allclose(v.X.var(axis=0), np.ones(v.shape[1]), atol=0.01)
    assert_allclose(v.X.mean(axis=0), np.zeros(v.shape[1]), atol=0.00001)


def test_scale_rep(*, count_matrix_format: _MatrixFormat, zero_center: bool) -> None:
    """Test that it doesn't matter where the array being scaled is in the anndata object."""
    x = count_matrix_format(sparse.random(100, 200, density=0.3).toarray())
    ctx = (
        pytest.warns(UserWarning, match=r"zero-center.*densifies")
        if zero_center and count_matrix_format.is_sparse
        else nullcontext()
    )
    with ctx:
        check_rep_mutation(sc.pp.scale, x, zero_center=zero_center)
    with ctx:
        check_rep_results(sc.pp.scale, x, zero_center=zero_center)


def test_scale_array(*, count_matrix_format: _MatrixFormat, zero_center: bool) -> None:
    """Test that running sc.pp.scale on an anndata object and an array returns the same results."""
    x = count_matrix_format(sparse.random(100, 200, density=0.3).toarray())
    adata = AnnData(X=x.copy())

    ctx = (
        pytest.warns(UserWarning, match=r"zero-center.*densifies")
        if zero_center and count_matrix_format.is_sparse
        else nullcontext()
    )
    with ctx:
        sc.pp.scale(adata, zero_center=zero_center)
    with ctx:
        scaled_x = sc.pp.scale(x.copy(), zero_center=zero_center)
    np.testing.assert_equal(asarray(scaled_x), asarray(adata.X))


# https://github.com/pandas-dev/pandas/issues/61928
@pytest.mark.filterwarnings("ignore:invalid value encountered in cast:RuntimeWarning")
def test_recipe_plotting() -> None:
    rng = np.random.default_rng()
    sc.settings.autoshow = False
    adata = AnnData(rng.integers(0, 1000, (1000, 1000)))

    # These shouldn't throw an error
    with pytest.warns(FutureWarning, match=r"recipe_seurat is deprecated"):
        sc.pp.recipe_seurat(adata.copy(), plot=True)
    with pytest.warns(FutureWarning, match=r"recipe_zheng17 is deprecated"):
        sc.pp.recipe_zheng17(adata.copy(), plot=True)


def test_regress_out_ordinal():
    rng = np.random.default_rng()
    adata = AnnData(
        sparse.random(1000, 100, density=0.6, format="csr", random_state=rng)
    )
    adata.obs["percent_mito"] = rng.random(adata.X.shape[0])
    adata.obs["n_counts"] = adata.X.sum(axis=1)

    # results using only one processor
    single = sc.pp.regress_out(adata, ["n_counts", "percent_mito"], n_jobs=1, out=True)
    # results using 8 processors
    multi = sc.pp.regress_out(adata, ["n_counts", "percent_mito"], n_jobs=8, out=True)

    assert adata.X.shape == single.shape
    np.testing.assert_array_equal(single, multi)


@pytest.mark.parametrize("dtype", [np.uint32, np.float64, np.uint64])
def test_regress_out_int(data_dir: Path, dtype: type[np.generic]):
    adata = pbmc3k()[:200, :200].copy()
    adata.X = adata.X.astype(np.float64 if dtype != np.uint32 else np.float32)
    dtype = adata.X.dtype
    adata.obs["labels"] = pd.Categorical(
        (["A"] * (adata.X.shape[0] - 100)) + (["B"] * 100)
    )
    adata_other = adata.copy()
    adata_other.X = adata_other.X.astype(dtype)
    # results using only one processor
    sc.pp.regress_out(adata, ["labels"], n_jobs=1)
    sc.pp.regress_out(adata_other, ["labels"], n_jobs=1)
    assert_equal(adata_other, adata)
    # This file was generated under scanpy 1.10.3
    ground_truth = np.load(data_dir / "cat_regressor_for_int_input.npy")
    np.testing.assert_allclose(ground_truth, adata_other.X, atol=1e-5, rtol=1e-5)


@needs.anndata_acc
@pytest.mark.parametrize("dtype", [np.int64, np.float64, np.int32])
def test_regress_out_layer(dtype):
    rng = np.random.default_rng()
    adata = AnnData(
        sparse.random(
            1000, 100, density=0.6, format="csr", dtype=np.uint16, random_state=rng
        ).astype(dtype)
    )
    adata.obs["percent_mito"] = rng.random(adata.X.shape[0])
    adata.obs["n_counts"] = adata.X.sum(axis=1)
    if dtype == np.float64:
        dtype_cast = dtype
    if dtype == np.int64:
        dtype_cast = np.float64
    if dtype == np.int32:
        dtype_cast = np.float32
    adata.layers["counts"] = adata.X.copy().astype(dtype_cast)

    single = sc.pp.regress_out(adata, ["n_counts", "percent_mito"], n_jobs=1, out=True)
    layer = sc.pp.regress_out(
        adata,
        use="layers.counts",
        covariates=["n_counts", "percent_mito"],
        n_jobs=1,
        out=True,
    )

    assert adata.X.shape == single.shape
    np.testing.assert_allclose(single, layer)


def test_regress_out_view():
    rng = np.random.default_rng()
    adata = AnnData(
        sparse.random(500, 1100, density=0.2, format="csr", random_state=rng)
    )
    adata.obs["percent_mito"] = rng.random(adata.X.shape[0])
    adata.obs["n_counts"] = adata.X.sum(axis=1)
    subset_adata = adata[:, :1050]
    subset_adata_copy = subset_adata.copy()

    with pytest.warns(UserWarning, match=r"Received a view"):
        sc.pp.regress_out(subset_adata, ["n_counts", "percent_mito"])
    sc.pp.regress_out(subset_adata_copy, ["n_counts", "percent_mito"])

    assert_equal(subset_adata, subset_adata_copy)
    assert not subset_adata.is_view


def test_regress_out_categorical():
    rng = np.random.default_rng()
    adata = AnnData(
        sparse.random(1000, 100, density=0.6, format="csr", random_state=rng)
    )
    # create a categorical column
    adata.obs["batch"] = pd.Categorical(rng.integers(1, 4, size=adata.X.shape[0]))

    multi = sc.pp.regress_out(adata, "batch", n_jobs=8, out=True)

    assert adata.X.shape == multi.shape


def test_regress_out_constants():
    rng = np.random.default_rng()
    adata = AnnData(np.hstack((np.full((10, 1), 0.0), np.full((10, 1), 1.0))))
    adata.obs["percent_mito"] = rng.random(adata.X.shape[0])
    adata.obs["n_counts"] = adata.X.sum(axis=1)
    adata_copy = adata.copy()

    sc.pp.regress_out(adata, ["n_counts", "percent_mito"])

    assert_equal(adata, adata_copy)


def test_regress_out_near_constant_covariate_is_stable():
    t = np.array([-3.0, -1.0, 1.0, 3.0])
    residual = np.array([1.0, -1.0, -1.0, 1.0])
    adata = AnnData(
        np.column_stack([10.0 + 2.0 * t + residual, 5.0 - t + 2.0 * residual]),
        obs={"covariate": 2.0 + 1e-7 * t},
    )

    sc.pp.regress_out(adata, covariates="covariate")

    np.testing.assert_allclose(
        adata.X, np.column_stack([residual, 2 * residual]), atol=1e-6
    )


@pytest.mark.parametrize(
    ("keys", "test_file", "atol"),
    [
        (["n_counts", "percent_mito"], "regress_test_small.npy", 0.0),
        (["bulk_labels"], "regress_test_small_cat.npy", 1e-6),
    ],
)
def test_regress_out_reproducible(
    data_dir: Path, keys: list[str], test_file: str, atol: float
) -> None:
    adata = sc.datasets.pbmc68k_reduced()
    adata = adata.raw.to_adata()[:200, :200].copy()
    sc.pp.regress_out(adata, keys)
    # This file was generated from the original implementation in version 1.10.3
    # Now we compare new implementation with the old one
    tester = np.load(data_dir / test_file)
    np.testing.assert_allclose(adata.X, tester, atol=atol)


def test_regress_out_constants_equivalent():
    # Tests that constant values don't change results
    # (since support for constant values is implemented by us)
    from sklearn.datasets import make_blobs

    x, cat = make_blobs(100, 20)
    a = sc.AnnData(np.hstack([x, np.zeros((100, 5))]), obs={"cat": pd.Categorical(cat)})
    b = sc.AnnData(x, obs={"cat": pd.Categorical(cat)})

    sc.pp.regress_out(a, "cat")
    sc.pp.regress_out(b, "cat")

    np.testing.assert_equal(a[:, b.var_names].X, b.X)


@pytest.mark.parametrize("categorical", [True, False], ids=["categorical", "singular"])
def test_regress_out_matches_per_gene_glm(*, categorical: bool) -> None:
    """The least-squares fallback gives the residuals a per-gene GLM did."""
    import statsmodels.api as sm

    rng = np.random.default_rng(0)
    x = rng.normal(size=(60, 5)).astype(np.float32)
    x[:, 2] = 3  # constant genes are left as they are
    if categorical:
        batch = pd.Categorical(rng.choice([*"abc"], 60), categories=[*"abc", "unused"])
        obs = {"batch": batch}
        means = pd.DataFrame(x).groupby(batch.codes).transform("mean").to_numpy()
        designs = [np.c_[np.ones(60), means[:, j]] for j in range(5)]
    else:  # `c2` duplicates `c1`, so the design is singular
        c1 = rng.normal(size=60)
        obs = {"c1": c1, "c2": 2 * c1}
        # `[1, c1]` spans the same space as `[1, c1, c2]`, so it has the same residuals
        designs = [np.c_[np.ones(60), c1]] * 5
    expected = np.column_stack([
        col
        if (col == col[0]).all()
        else sm.GLM(col, design, family=sm.families.Gaussian()).fit().resid_response
        for col, design in zip(x.T, designs, strict=True)
    ])

    adata = AnnData(x, obs=obs)
    sc.pp.regress_out(adata, covariates=[*obs])

    np.testing.assert_allclose(adata.X, expected, atol=1e-5)


def test_regress_out_all_threads() -> None:
    """`n_jobs=-1` means every thread, and the thread count doesn’t change the result."""
    rng = np.random.default_rng(0)
    adata = AnnData(rng.random((100, 20)))
    adata.obs["batch"] = pd.Categorical(np.repeat(["a", "b"], 50))

    one = sc.pp.regress_out(adata, "batch", n_jobs=1, out=True)
    every = sc.pp.regress_out(adata, "batch", n_jobs=-1, out=True)

    np.testing.assert_array_equal(one, every)


def test_regress_out_categorical_missing() -> None:
    adata = AnnData(np.arange(6, dtype=np.float32).reshape(3, 2))
    adata.obs["batch"] = pd.Categorical(["a", None, "b"])

    with pytest.raises(ValueError, match=r"'batch' has missing values in 1 cells"):
        sc.pp.regress_out(adata, "batch")


@pytest.mark.parametrize("replace", [True, False], ids=["replace", "no_replace"])
def test_downsample_counts_per_cell(
    *, count_matrix_format: _MatrixFormat, replace: bool, dtype: DTypeLike
) -> None:
    rng = np.random.default_rng()
    target = 1000
    x = rng.integers(0, 100, (1000, 100)) * rng.binomial(1, 0.3, (1000, 100))
    x = x.astype(dtype)
    adata = AnnData(X=count_matrix_format(x).astype(dtype))
    with pytest.raises(ValueError, match=r"Must specify exactly one"):
        sc.pp.downsample_counts(
            adata, counts_per_cell=target, total_counts=target, replace=replace
        )
    with pytest.raises(ValueError, match=r"Must specify exactly one"):
        sc.pp.downsample_counts(adata, replace=replace)
    initial_totals = np.ravel(adata.X.sum(axis=1))
    # with ~1500 counts per cell, the target keeps >50%, so this samples the discarded counts
    res = sc.pp.downsample_counts(
        adata, counts_per_cell=target, replace=replace, rng=rng, out=True
    )
    new_totals = np.ravel(res.sum(axis=1))
    if isinstance(res, CSBase):
        assert all(res.toarray()[x == 0] == 0)
    else:
        assert all(res[x == 0] == 0)
    assert all(new_totals <= target)
    assert all(initial_totals >= new_totals)
    assert all(
        initial_totals[initial_totals <= target] == new_totals[initial_totals <= target]
    )
    if not replace:
        assert np.all(x >= res)
    assert x.dtype == res.dtype


@pytest.mark.parametrize("replace", [True, False], ids=["replace", "no_replace"])
@pytest.mark.parametrize(
    "as_ref", [False, pytest.param(True, marks=needs.anndata_acc)], ids=["arr", "ref"]
)
def test_downsample_counts_per_cell_multiple_targets(
    *, count_matrix_format: _MatrixFormat, replace: bool, as_ref: bool, dtype: DTypeLike
) -> None:
    rng = np.random.default_rng()
    targets = rng.integers(500, 1500, (1000,))
    x = rng.integers(0, 100, (1000, 100)) * rng.binomial(1, 0.3, (1000, 100))
    x = x.astype(dtype)
    adata = AnnData(X=count_matrix_format(x).astype(dtype), obs=dict(target=targets))
    initial_totals = np.ravel(adata.X.sum(axis=1))
    with pytest.raises(ValueError, match=r"counts_per_cell.*length as number of obs"):
        sc.pp.downsample_counts(adata, counts_per_cell=[40, 10], replace=replace)
    res = sc.pp.downsample_counts(
        adata,
        counts_per_cell="obs.target" if as_ref else targets,
        replace=replace,
        out=True,
    )
    new_totals = np.ravel(res.sum(axis=1))
    if isinstance(res, CSBase):
        assert all(res.toarray()[x == 0] == 0)
    else:
        assert all(res[x == 0] == 0)
    assert all(new_totals <= targets)
    assert all(initial_totals >= new_totals)
    assert all(
        initial_totals[initial_totals <= targets]
        == new_totals[initial_totals <= targets]
    )
    if not replace:
        assert np.all(x >= res)
    assert x.dtype == res.dtype


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_downsample_total_counts_large_float32(dtype: type[np.floating]) -> None:
    """Running sums above 2**24 must stay exact for float32 input."""
    x = np.array([[2**24, 1, 1, 1, 1]], dtype=dtype)
    adata = AnnData(X=x.copy())
    sc.pp.downsample_counts(adata, total_counts=2**24 + 3, rng=0, replace=False)
    assert adata.X.sum(dtype=np.float64) == 2**24 + 3
    assert np.all(x >= adata.X)
    assert adata.X.dtype == dtype


@pytest.mark.parametrize("replace", [True, False], ids=["replace", "no_replace"])
# keeping more than half samples the discarded counts instead
@pytest.mark.parametrize("keep", [0.1, 0.9])
def test_downsample_total_counts(
    *, count_matrix_format: _MatrixFormat, replace: bool, keep: float, dtype: DTypeLike
) -> None:
    rng = np.random.default_rng()
    x = rng.integers(0, 100, (1000, 100)) * rng.binomial(1, 0.3, (1000, 100))
    x = x.astype(dtype)
    adata_orig = AnnData(X=count_matrix_format(x))
    total = x.sum()
    target = int(total * keep)
    res = sc.pp.downsample_counts(
        adata_orig, total_counts=target, replace=replace, rng=rng, out=True
    )
    if isinstance(res, CSBase):
        assert all(res.toarray()[x == 0] == 0)
    else:
        assert all(res[x == 0] == 0)
    assert res.sum() == target
    if not replace:
        assert np.all(x >= res)
        res = sc.pp.downsample_counts(
            adata_orig, total_counts=total + 10, replace=False, out=True
        )
        assert (x == res).all()
    assert x.dtype == res.dtype


@pytest.mark.parametrize("kind", ["legacy", "default"])
def test_downsample_total_counts_complement_not_used(kind: str) -> None:
    """Legacy and default random states keep sampling the retained counts."""
    counts = np.array([[0, 2, 7], [1, 0, 2]], dtype=np.int64)
    kwargs = {"random_state": 42} if kind == "legacy" else {}
    expected = _downsample_array(
        counts.ravel(), 11, rng=_LegacyRng(42 if kind == "legacy" else 0), replace=False
    ).reshape(counts.shape)
    adata = AnnData(sparse.csr_matrix(counts))  # noqa: TID251
    sc.pp.downsample_counts(adata, total_counts=11, **kwargs)
    np.testing.assert_array_equal(adata.X.toarray(), expected)


def test_downsample_total_counts_fortran_order() -> None:
    rng = np.random.default_rng(0)
    x = rng.poisson(5, (50, 30)).astype(np.float32)
    adata_c = AnnData(X=np.ascontiguousarray(x))
    adata_f = AnnData(X=np.asfortranarray(x))
    sc.pp.downsample_counts(adata_c, total_counts=1000, rng=0)
    sc.pp.downsample_counts(adata_f, total_counts=1000, rng=0)
    assert adata_f.X.sum() == 1000
    np.testing.assert_array_equal(adata_c.X, adata_f.X)
    assert adata_f.X.flags.f_contiguous


def test_recipe_weinreb():
    # Just tests for failure for now
    adata = pbmc68k_reduced().raw.to_adata()
    adata.X = adata.X.toarray()

    orig = adata.copy()
    with pytest.warns(FutureWarning, match=r"recipe_weinreb17 is deprecated"):
        sc.pp.recipe_weinreb17(adata, log=False, copy=True)
    assert_equal(orig, adata)


@pytest.mark.parametrize("chunked", [False, True], ids=["full", "chunked"])
def test_sqrt(count_matrix_format: _MatrixFormat, *, chunked: bool) -> None:
    x = np.arange(20, dtype=np.float64).reshape(5, 4)
    adata = AnnData(count_matrix_format(x.copy()))

    sc.pp.sqrt(adata, chunked=chunked, chunk_size=2)

    assert_allclose(asarray(adata.X), np.sqrt(x))


@pytest.mark.parametrize(
    ("filter_func", "attr", "arg", "col"),
    [
        pytest.param(sc.pp.filter_cells, "obs", "min_genes", "n_genes", id="cells"),
        pytest.param(sc.pp.filter_genes, "var", "min_cells", "n_cells", id="genes"),
    ],
)
def test_filter_out_true(filter_func: Callable, attr: str, arg: str, col: str) -> None:
    """`out=True` returns the mask and counts without touching `adata`."""
    adata = pbmc68k_reduced().raw.to_adata()
    orig = adata.copy()

    mask, number = filter_func(adata, **{arg: 3}, out=True)
    with pytest.warns(FutureWarning, match=r"argument inplace is deprecated"):
        mask_legacy, _ = filter_func(adata, **{arg: 3}, inplace=False)
    np.testing.assert_array_equal(mask, mask_legacy)

    assert_equal(adata, orig)
    filter_func(adata, **{arg: 3})
    assert mask.sum() == len(getattr(adata, attr))
    np.testing.assert_array_equal(number[mask], getattr(adata, attr)[col])


@needs.anndata_acc
@pytest.mark.parametrize(
    ("filter_func", "attr", "arg", "col"),
    [
        pytest.param(sc.pp.filter_cells, "obs", "min_genes", "n_genes", id="cells"),
        pytest.param(sc.pp.filter_genes, "var", "min_cells", "n_cells", id="genes"),
    ],
)
def test_filter_out_acc(filter_func: Callable, attr: str, arg: str, col: str) -> None:
    """An accessor `out` names the counts column, and subsetting still happens."""
    from anndata.acc import A

    adata = pbmc68k_reduced().raw.to_adata()
    if col in (annot := getattr(adata, attr)):
        del annot[col]
    expected = adata.copy()
    filter_func(expected, **{arg: 3})
    filter_func(adata, **{arg: 3}, out=getattr(A, attr)["custom"])
    assert col not in getattr(adata, attr)
    assert getattr(adata, attr).index.equals(getattr(expected, attr).index)
    np.testing.assert_array_equal(
        getattr(adata, attr)["custom"], getattr(expected, attr)[col]
    )
    with pytest.raises(TypeError, match=rf"must point to `\.{attr}`"):
        filter_func(adata, **{arg: 3}, out=A.obsm["x"])


@pytest.mark.parametrize("array_type", ARRAY_TYPES)
@pytest.mark.parametrize("arg", ["max_cells", "max_counts", "min_cells", "min_counts"])
def test_filter_genes(array_type, arg: str) -> None:
    kw = {arg: 100 if arg.startswith("max") else 20}
    adata = pbmc68k_reduced()
    adata.X = adata.raw.X
    adata_casted = adata.copy()
    adata_casted.X = array_type(adata_casted.raw.X)
    sc.pp.filter_genes(adata, **kw)
    sc.pp.filter_genes(adata_casted, **kw)
    adata_casted.X = conv.to_dense(adata_casted.X, to_cpu_memory=True)
    adata.X = conv.to_dense(adata.X)
    assert_allclose(adata_casted.X, adata.X, rtol=1e-5, atol=1e-5)


def _batched_filter_genes_adata(array_type: Callable = asarray) -> AnnData:
    x = np.array(
        [
            [5, 10, 2, 0, 1],
            [5, 0, 2, 0, 1],
            [5, 0, 0, 0, 1],
            [5, 0, 4, 10, 1],
            [5, 0, 0, 10, 1],
            [5, 0, 0, 10, 0],
        ],
        dtype=np.float32,
    )
    return AnnData(
        array_type(x),
        obs={"batch": ["a", "a", "a", "b", "b", "b"]},
        var=pd.DataFrame(index=[f"g{i}" for i in range(5)]),
    )


@needs.anndata_acc
@pytest.mark.parametrize("array_type", ARRAY_TYPES)
@pytest.mark.parametrize(
    ("kw", "col", "expected_genes", "expected_totals"),
    [
        pytest.param(
            {"min_counts": 4}, "n_counts", ["g0", "g2"], [30, 8], id="min_counts"
        ),
        pytest.param({"min_cells": 2}, "n_cells", ["g0", "g4"], [6, 5], id="min_cells"),
        pytest.param(
            {"max_counts": 10},
            "n_counts",
            ["g1", "g2", "g4"],
            [10, 8, 5],
            id="max_counts",
        ),
        pytest.param({"max_cells": 2}, "n_cells", ["g1", "g2"], [1, 3], id="max_cells"),
    ],
)
def test_filter_genes_batch(
    array_type: Callable,
    kw: dict[str, int],
    col: str,
    expected_genes: list[str],
    expected_totals: list[int],
) -> None:
    from anndata.acc import A

    adata = _batched_filter_genes_adata(array_type)
    expected_x = conv.to_dense(_batched_filter_genes_adata()[:, expected_genes].X)

    sc.pp.filter_genes(adata, batch=A.obs["batch"], **kw)

    assert adata.var_names.tolist() == expected_genes
    np.testing.assert_allclose(adata.var[col].to_numpy(), expected_totals)
    assert_allclose(conv.to_dense(adata.X, to_cpu_memory=True), expected_x)


@needs.anndata_acc
@pytest.mark.parametrize(
    "batch",
    [
        pytest.param("obs.single", id="str"),
        pytest.param("acc", id="acc"),
    ],
)
def test_filter_genes_batch_single_batch(batch: str) -> None:
    from anndata.acc import A

    adata = _batched_filter_genes_adata()
    adata.obs["single"] = "only"
    expected = adata.copy()
    sc.pp.filter_genes(expected, min_counts=10)
    sc.pp.filter_genes(
        adata,
        min_counts=10,
        batch=A.obs["single"] if batch == "acc" else batch,
    )
    assert_equal(adata, expected)


@needs.anndata_acc
def test_filter_genes_batch_unused_categories() -> None:
    adata_cat = _batched_filter_genes_adata()
    adata_cat.obs["batch"] = pd.Categorical(
        adata_cat.obs["batch"], categories=["a", "b", "unused"]
    )
    adata_str = _batched_filter_genes_adata()
    sc.pp.filter_genes(adata_cat, min_counts=4, batch="obs.batch")
    sc.pp.filter_genes(adata_str, min_counts=4, batch="obs.batch")
    assert adata_cat.var_names.tolist() == adata_str.var_names.tolist() == ["g0", "g2"]
    np.testing.assert_allclose(adata_cat.var["n_counts"], adata_str.var["n_counts"])


@needs.anndata_acc
def test_filter_genes_batch_copy_and_out() -> None:
    from anndata.acc import A

    adata = _batched_filter_genes_adata()
    orig = adata.copy()

    copied = sc.pp.filter_genes(adata, min_counts=4, batch=A.obs["batch"], copy=True)
    assert copied is not None
    assert copied is not adata
    assert_equal(adata, orig)
    assert copied.var_names.tolist() == ["g0", "g2"]

    mask, counts = sc.pp.filter_genes(adata, min_counts=4, batch="obs.batch", out=True)
    assert_equal(adata, orig)
    np.testing.assert_array_equal(mask, [True, False, True, False, False])
    np.testing.assert_allclose(counts, [30, 10, 8, 30, 5])

    with pytest.warns(FutureWarning, match=r"argument inplace is deprecated"):
        mask_legacy, counts_legacy = sc.pp.filter_genes(
            adata, min_counts=4, batch=A.obs["batch"], inplace=False
        )
    assert_equal(adata, orig)
    np.testing.assert_array_equal(mask_legacy, mask)
    np.testing.assert_allclose(counts_legacy, counts)

    res = sc.pp.filter_genes(adata, min_counts=4, batch="obs.batch", copy=False)
    assert res is None
    assert_equal(adata, copied)


@needs.anndata_acc
def test_filter_genes_batch_views_and_empty() -> None:
    adata = _batched_filter_genes_adata()
    view = adata[:6, :]
    filtered_view = sc.pp.filter_genes(view, min_counts=4, batch="obs.batch", copy=True)
    assert filtered_view is not None
    assert filtered_view.var_names.tolist() == ["g0", "g2"]
    mask, counts = sc.pp.filter_genes(view, min_counts=4, batch="obs.batch", out=True)
    np.testing.assert_array_equal(mask, [True, False, True, False, False])
    np.testing.assert_allclose(counts, [30, 10, 8, 30, 5])

    empty_obs = _batched_filter_genes_adata()[:0, :].copy()
    sc.pp.filter_genes(empty_obs, min_counts=1, batch="obs.batch")
    assert empty_obs.shape == (0, 0)

    empty_var = _batched_filter_genes_adata()[:, :0].copy()
    sc.pp.filter_genes(empty_var, min_counts=1, batch="obs.batch")
    assert empty_var.shape == (6, 0)


@needs.anndata_acc
def test_filter_genes_batch_errors() -> None:
    from anndata.acc import A

    adata = _batched_filter_genes_adata()
    adata.var["group"] = "v"

    for ref in (A.obs["missing_batch"], "obs.missing_batch"):
        with pytest.raises(KeyError, match="missing_batch"):
            sc.pp.filter_genes(adata, min_counts=1, batch=ref)

    for ref in (A.var["group"], "var.group"):
        with pytest.raises(ValueError, match=r"does not match `obs`"):
            sc.pp.filter_genes(adata, min_counts=1, batch=ref)

    adata.obs["batch_na"] = pd.Categorical(["a", None, "a", "b", "b", "b"])
    orig = adata.copy()
    for ref in (A.obs["batch_na"], "obs.batch_na"):
        with pytest.raises(ValueError, match=r"missing values"):
            sc.pp.filter_genes(adata, min_counts=1, batch=ref)
    assert_equal(adata, orig)

    with pytest.raises(TypeError, match=r"only valid if an AnnData object is passed"):
        sc.pp.filter_genes(adata.X, min_counts=1, batch="obs.batch")


@pytest.mark.parametrize("array_type", ARRAY_TYPES)
@pytest.mark.parametrize("arg", ["max_genes", "max_counts", "min_genes", "min_counts"])
def test_filter_cells(array_type, arg: str) -> None:
    kw = {arg: 100 if arg.startswith("max") else 20}
    adata = pbmc68k_reduced()
    adata.X = adata.raw.X
    adata_casted = adata.copy()
    adata_casted.X = array_type(adata_casted.raw.X)
    sc.pp.filter_cells(adata, **kw)
    sc.pp.filter_cells(adata_casted, **kw)
    adata_casted.X = conv.to_dense(adata_casted.X, to_cpu_memory=True)
    adata.X = conv.to_dense(adata.X)
    assert_allclose(adata_casted.X, adata.X, rtol=1e-5, atol=1e-5)


@needs.jax
@pytest.mark.skipif(
    as_dense_jax_array is None, reason="anndata version doesn’t support jax arrays"
)
@pytest.mark.parametrize(
    "func",
    [
        pytest.param(sc.pp.log1p, id="log1p"),
        pytest.param(lambda a: sc.pp.scale(a, zero_center=True), id="scale"),
        pytest.param(sc.pp.normalize_total, id="normalize_total"),
        pytest.param(sc.pp.normalize_shifted_clr, id="normalize_shifted_clr"),
        pytest.param(lambda a: sc.pp.filter_cells(a, min_genes=1), id="filter_cells"),
        pytest.param(lambda a: sc.pp.filter_genes(a, min_cells=1), id="filter_genes"),
    ],
)
def test_array_api_type_preserved(func: Callable[[AnnData], None]) -> None:
    """Functions returning a matrix keep it in the input’s array API namespace."""
    import jax

    x = np.random.default_rng(0).negative_binomial(2, 0.3, (50, 20)).astype("float32")
    adata = AnnData(as_dense_jax_array(x))
    func(adata)
    assert isinstance(adata.X, jax.Array), type(adata.X)


@needs.anndata_acc
def test_regress_out_keys_ref() -> None:
    """`keys` can also be references."""
    from anndata.acc import A

    adata = pbmc68k_reduced()
    expected = sc.pp.regress_out(adata, ["n_counts", "percent_mito"], out=True)
    res = sc.pp.regress_out(adata, [A.obs["n_counts"], A.obs["percent_mito"]], out=True)
    np.testing.assert_allclose(res, expected)
    expected = sc.pp.regress_out(adata, "bulk_labels", out=True)
    np.testing.assert_allclose(
        sc.pp.regress_out(adata, A.obs["bulk_labels"], out=True), expected
    )


def test_regress_out_keys_deprecated() -> None:
    adata = pbmc68k_reduced()
    expected = sc.pp.regress_out(adata, ["n_counts", "percent_mito"], out=True)
    with pytest.warns(FutureWarning, match=r"argument keys is deprecated"):
        res = sc.pp.regress_out(adata, keys=["n_counts", "percent_mito"], out=True)
    np.testing.assert_allclose(res, expected)
