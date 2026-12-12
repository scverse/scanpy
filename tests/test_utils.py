from __future__ import annotations

import itertools
import string
from contextlib import suppress
from operator import mul, truediv
from types import ModuleType
from typing import TYPE_CHECKING

import numba
import numpy as np
import pytest
from anndata.tests.helpers import asarray
from scipy import sparse

import scanpy._utils
from scanpy._compat import CSBase, DaskArray
from scanpy._utils import (
    _numba_thread_limit,
    axis_mul_or_truediv,
    axis_nnz,
    check_nonnegative_integers,
    descend_classes_and_funcs,
)
from scanpy._utils.random import (
    _LegacyRng,
    _rng_kwds,
    _RNGIgraph,
    ith_k_tuple,
    random_k_tuples,
    random_str,
)
from testing.scanpy._pytest.marks import needs
from testing.scanpy._pytest.params import (
    ARRAY_TYPES,
    ARRAY_TYPES_DASK,
    ARRAY_TYPES_SPARSE,
)

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any


def test_descend_classes_and_funcs():
    # create module hierarchy
    a = ModuleType("a")
    a.b = ModuleType("a.b")

    # populate with classes
    a.A = type("A", (), dict(__module__=a.__name__))
    a.b.B = type("B", (), dict(__module__=a.b.__name__))

    # create a loop to check if that gets caught
    a.b.a = a

    assert {a.A, a.b.B} == set(descend_classes_and_funcs(a, "a"))


def test_axis_mul_or_truediv_badop():
    dividend = np.array([[0, 1.0, 1.0], [1.0, 0, 1.0]])
    divisor = np.array([0.1, 0.2])
    with pytest.raises(ValueError, match=r"not one of truediv or mul"):
        axis_mul_or_truediv(dividend, divisor, op=np.add, axis=0)


def test_axis_mul_or_truediv_bad_out():
    dividend = sparse.csr_matrix(np.array([[0, 1.0, 1.0], [1.0, 0, 1.0]]))  # noqa: TID251
    divisor = np.array([0.1, 0.2])
    with pytest.raises(ValueError, match="`out` argument provided but not equal to X"):
        axis_mul_or_truediv(dividend, divisor, op=truediv, out=dividend.copy(), axis=0)


@pytest.mark.parametrize("array_type", ARRAY_TYPES)
@pytest.mark.parametrize("op", [truediv, mul])
def test_scale_row(array_type, op):
    dividend = array_type(asarray([[0, 1.0, 1.0], [1.0, 0, 1.0]]))
    divisor = np.array([0.1, 0.2])
    if op is mul:
        divisor = 1 / divisor
    expd = np.array([[0, 10.0, 10.0], [5.0, 0, 5.0]])
    out = dividend if isinstance(dividend, CSBase | np.ndarray) else None
    res = asarray(axis_mul_or_truediv(dividend, divisor, op=op, axis=0, out=out))
    np.testing.assert_array_equal(res, expd)


@pytest.mark.parametrize("array_type", ARRAY_TYPES)
@pytest.mark.parametrize("op", [truediv, mul])
def test_scale_column(array_type, op):
    dividend = array_type(asarray([[0, 1.0, 2.0], [3.0, 0, 4.0]]))
    divisor = np.array([0.1, 0.2, 0.5])
    if op is mul:
        divisor = 1 / divisor
    expd = np.array([[0, 5.0, 4.0], [30.0, 0, 8.0]])
    out = dividend if isinstance(dividend, CSBase | np.ndarray) else None
    res = asarray(axis_mul_or_truediv(dividend, divisor, op=op, axis=1, out=out))
    np.testing.assert_array_equal(res, expd)


@pytest.mark.filterwarnings("ignore:divide by zero encountered:RuntimeWarning")
@pytest.mark.parametrize("array_type", ARRAY_TYPES)
def test_divide_by_zero(array_type):
    dividend = array_type(asarray([[0, 1.0, 2.0], [3.0, 0, 4.0]]))
    divisor = np.array([0.1, 0.2, 0.0])
    expd = np.array([[0, 5.0, 2.0], [30.0, 0, 4.0]])
    res = asarray(
        axis_mul_or_truediv(
            dividend, divisor, op=truediv, axis=1, allow_divide_by_zero=False
        )
    )
    np.testing.assert_array_equal(res, expd)
    res = asarray(
        axis_mul_or_truediv(
            dividend, divisor, op=truediv, axis=1, allow_divide_by_zero=True
        )
    )
    expd = np.array([[0, 5.0, np.inf], [30.0, 0, np.inf]])
    np.testing.assert_array_equal(res, expd)


@pytest.mark.parametrize("array_type", ARRAY_TYPES_SPARSE)
def test_scale_out_with_dask_or_sparse_raises(array_type: Callable):
    dividend = array_type(asarray([[0, 1.0, 2.0], [3.0, 0, 4.0]]))
    divisor = np.array([0.1, 0.2, 0.5])
    if isinstance(dividend, DaskArray):
        with pytest.raises(
            TypeError if "dask" in array_type.__name__ else ValueError,
            match="`out`",
        ):
            axis_mul_or_truediv(dividend, divisor, op=truediv, axis=1, out=dividend)


@pytest.mark.parametrize("array_type", ARRAY_TYPES_DASK)
@pytest.mark.parametrize("axis", [0, 1])
@pytest.mark.parametrize("op", [truediv, mul])
def test_scale_rechunk(array_type, axis, op):
    import dask.array as da

    dividend = array_type(
        asarray([[0, 1.0, 2.0], [3.0, 0, 4.0], [3.0, 0, 4.0]])
    ).rechunk(((3,), (3,)))
    divisor = da.from_array(np.array([0.1, 0.2, 0.5]), chunks=(1,))
    if op is mul:
        divisor = 1 / divisor
    if axis == 1:
        expd = np.array([[0, 5.0, 4.0], [30.0, 0, 8.0], [30.0, 0, 8.0]])
    else:
        expd = np.array([[0, 10.0, 20.0], [15.0, 0, 20.0], [6.0, 0, 8.0]])
    out = dividend if isinstance(dividend, CSBase | np.ndarray) else None
    with pytest.warns(UserWarning, match="Rechunking scaling_array*"):
        res = asarray(axis_mul_or_truediv(dividend, divisor, op=op, axis=axis, out=out))
    np.testing.assert_array_equal(res, expd)


@pytest.mark.parametrize("array_type", ARRAY_TYPES)
@pytest.mark.parametrize(
    ("mk_array", "expected"),
    [
        pytest.param(
            lambda rng: rng.poisson(size=(100, 100)).astype(np.float64),
            True,
            id="poisson-float64",
        ),
        pytest.param(
            lambda rng: rng.poisson(size=(100, 100)).astype(np.uint32),
            True,
            id="poisson-uint32",
        ),
        pytest.param(lambda rng: rng.normal(size=(100, 100)), False, id="normal"),
        pytest.param(
            lambda _: np.array([[0, 0, 0], [0, -1, 0], [0, 0, 0]]), False, id="middle"
        ),
    ],
)
def test_check_nonnegative_integers(
    array_type, mk_array: Callable[[np.random.Generator], np.ndarray], expected
):
    rng = np.random.default_rng()
    x = array_type(mk_array(rng))

    received = check_nonnegative_integers(x)
    if isinstance(x, DaskArray):
        assert isinstance(received, DaskArray)
        # compute
        received = received.compute()
        assert not isinstance(received, DaskArray)
    if isinstance(received, np.bool):
        # convert to python bool
        received = received.item()
    assert received is expected


@needs.dask
@pytest.mark.parametrize(
    ("func", "kwargs"),
    [
        pytest.param(check_nonnegative_integers, {}, id="check_nonnegative_integers"),
        pytest.param(axis_nnz, dict(axis=0), id="axis_nnz-0"),
        pytest.param(axis_nnz, dict(axis=1), id="axis_nnz-1"),
    ],
)
@pytest.mark.parametrize(
    "block_type",
    [np.asarray, sparse.csr_matrix],  # noqa: TID251
    ids=["dense_dask", "csr_dask"],
)
def test_dask_reductions_blockwise(
    monkeypatch: pytest.MonkeyPatch, func: Callable, kwargs: dict, block_type
):
    """Reductions over dask arrays must see one block at a time, not all blocks concatenated."""
    import dask.array as da

    x_np = np.random.default_rng(0).poisson(size=(100, 20)).astype(np.float32)
    x = da.from_array(block_type(x_np), chunks=(10, 20), asarray=False)

    # the dask implementation calls the module-level function on each block
    seen_shapes = []

    def spy(block, **kw):
        seen_shapes.append(block.shape)
        return func(block, **kw)

    monkeypatch.setattr(scanpy._utils, func.__name__, spy)
    lazy = func(x, **kwargs)
    seen_shapes.clear()  # drop dask’s metadata probe, made while building the graph
    received = lazy.compute()

    assert seen_shapes == [(10, 20)] * 10
    np.testing.assert_array_equal(received, func(x_np, **kwargs))


@pytest.mark.parametrize("seed", [0, 1, 1256712675])
@pytest.mark.parametrize("pass_seed", [True, False], ids=["pass_seed", "set_seed"])
@pytest.mark.parametrize("func", ["choice"])
def test_legacy_numpy_gen(*, seed: int, pass_seed: bool, func: str):
    np.random.seed(seed)  # noqa: NPY002
    state_before = np.random.get_state(legacy=False)  # noqa: NPY002

    arrs: dict[bool, np.ndarray] = {}
    states_after: dict[bool, dict[str, Any]] = {}
    for direct in [True, False]:
        if not pass_seed:
            np.random.seed(seed)  # noqa: NPY002
        arrs[direct] = _mk_legacy_random(
            func, direct=direct, seed=seed if pass_seed else None
        )
        states_after[direct] = np.random.get_state(legacy=False)  # noqa: NPY002

    np.testing.assert_array_equal(arrs[True], arrs[False])
    np.testing.assert_equal(
        *states_after.values(), err_msg="both should affect global state the same"
    )
    # they should affect the global state
    with pytest.raises(AssertionError):
        np.testing.assert_equal(states_after[True], state_before)


def _mk_legacy_random(func: str, *, direct: bool, seed: int | None) -> np.ndarray:
    if direct and seed is not None:
        np.random.seed(seed)  # noqa: NPY002
    gen = np.random if direct else _LegacyRng.wrap_global(seed)
    match func:
        case "choice":
            arr = np.arange(1000)
            return gen.choice(arr, size=(100, 100))
        case _:
            pytest.fail(f"Unknown {func=}")


class _Win32RandomState(np.random.RandomState):
    """Simulate Windows LLP64 32-bit C-long defaults."""

    def tomaxint(self, size=None):
        return int(super().randint(0, 2**32, dtype=np.uint32)) >> 1

    def randint(self, low, high=None, size=None, dtype=int):
        return super().randint(
            low, high, size=size, dtype=np.int32 if dtype is int else dtype
        )


@pytest.mark.parametrize(
    ("mk_rng", "expected_bits", "expected_int"),
    [
        pytest.param(
            lambda: _LegacyRng(0), [1273124119, 3960530528], 2588848963, id="mt19937"
        ),
        pytest.param(
            lambda: _LegacyRng(_Win32RandomState(0)),
            [1273124119, 3960530528],
            2588848963,
            id="mt19937-win32",
        ),
        pytest.param(
            lambda: _LegacyRng(np.random.RandomState(np.random.PCG64(0))),
            [3974185263, 1097657232],
            1322117304,
            id="pcg64-legacy",
        ),
        pytest.param(
            lambda: np.random.default_rng(0),
            [3653403231, 2195314465],
            1322117304,
            id="pcg64-generator",
        ),
    ],
)
def test_rng_igraph(
    mk_rng: Callable[[], np.random.Generator],
    expected_bits: list[int],
    expected_int: int,
) -> None:
    ig_rng = _RNGIgraph(mk_rng())
    assert [ig_rng.getrandbits(32) for _ in range(2)] == expected_bits
    val = ig_rng.randint(0, 2**32 - 1)
    assert type(val) is int
    assert val == expected_int


@pytest.mark.parametrize(
    ("target", "expected"),
    [
        pytest.param(lambda *, rng=None: None, {"rng"}, id="rng"),
        pytest.param(lambda *, random_state=None: None, {"random_state"}, id="legacy"),
        pytest.param(lambda *, rng=None, random_state=None: None, {"rng"}, id="both"),
        pytest.param(lambda: None, set(), id="neither"),
    ],
)
def test_rng_kwds(target: Callable, expected: set[str]) -> None:
    """Only the RNG parameter(s) a target accepts are passed, preferring `rng`."""
    rng = np.random.default_rng()
    kwds = _rng_kwds(target, rng)
    assert kwds.keys() == expected
    target(**kwds)  # the target can actually be called with them
    if "rng" in expected:
        assert kwds["rng"] is rng
    if "random_state" in expected:
        assert isinstance(kwds["random_state"], np.random.RandomState)


def test_ith_k_tuple() -> None:
    """Test that the k-tuples appear in the expected order."""
    np.testing.assert_equal(
        ith_k_tuple(np.arange(2**3), n=2, k=3),
        list(itertools.product(range(2), repeat=3)),
    )


def test_random_k_tuples() -> None:
    """Test that random k-tuples are unique."""
    tups = random_k_tuples(n=26, k=6, size=10_000)
    assert tups.shape == (10_000, 6)
    assert tups.dtype == np.int64
    unique = np.unique(tups, axis=0)
    assert len(unique) == len(tups)


def test_random_str_0d() -> None:
    string = random_str(length=3, alphabet="01")
    assert string.shape == ()
    assert string.dtype == np.dtype("U3")
    assert str(string) in {"000", "001", "010", "011", "100", "101", "110", "111"}


def test_random_str() -> None:
    strings = random_str(size=26**2, length=2, alphabet=string.ascii_lowercase)
    assert strings.shape == (26**2,)
    assert strings.dtype == np.dtype("U2")
    unique = np.unique(strings, axis=0)
    assert len(unique) == len(strings)


NUMBA_MAX = numba.config.NUMBA_NUM_THREADS


@pytest.mark.parametrize(
    ("n_threads", "expected"),
    [(-1, NUMBA_MAX), (1, 1), (NUMBA_MAX + 5, NUMBA_MAX), (0, 1)],
)
def test_numba_thread_limit_resolves(n_threads: int, expected: int) -> None:
    with _numba_thread_limit(n_threads) as resolved:
        assert resolved == expected
        assert numba.get_num_threads() == expected


def test_numba_thread_limit_warns_below_minus_one() -> None:
    with (
        pytest.warns(UserWarning, match="n_threads < -1 is not supported"),
        _numba_thread_limit(-2) as resolved,
    ):
        assert resolved == NUMBA_MAX


@pytest.mark.parametrize("fail", [False, True], ids=["success", "exception"])
def test_numba_thread_limit_restores(*, fail: bool) -> None:
    outer = numba.get_num_threads()
    with suppress(RuntimeError), _numba_thread_limit(1):
        assert numba.get_num_threads() == 1
        if fail:
            raise RuntimeError
    assert numba.get_num_threads() == outer


def test_numba_thread_limit_none_is_noop() -> None:
    outer = numba.get_num_threads()
    with _numba_thread_limit(None) as resolved:
        assert resolved is None
        assert numba.get_num_threads() == outer
