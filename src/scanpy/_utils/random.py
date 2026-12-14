from __future__ import annotations

import random
from collections.abc import Sequence
from contextlib import contextmanager
from functools import WRAPPER_ASSIGNMENTS, wraps
from inspect import signature
from typing import TYPE_CHECKING

import numpy as np
from sklearn.utils.random import check_random_state

from . import ensure_igraph

if TYPE_CHECKING:
    from collections.abc import Callable, Generator
    from typing import Self

    from numpy.random import BitGenerator
    from numpy.typing import NDArray


__all__ = [
    "RNGLike",
    "SeedLike",
    "_LegacyRandom",
    "_LegacyRng",
    "_accepts_legacy_random_state",
    "_if_legacy_apply_global",
    "_legacy_random_state",
    "_rng_kwds",
    "_set_igraph_rng",
    "ith_k_tuple",
    "random_k_tuples",
    "random_str",
]

type SeedLike = int | np.integer | Sequence[int] | np.random.SeedSequence
type RNGLike = np.random.Generator | np.random.BitGenerator
type _LegacyRandom = int | np.random.RandomState | None


###################################
# Compatibility with igraph’s RNG #
###################################


class _RNGIgraph:
    """Random number generator for igraph so global random state is not changed.

    See :func:`igraph.set_random_number_generator` for the requirements.
    """

    def __init__(self, rng: SeedLike | RNGLike | None) -> None:
        self._rng = np.random.default_rng(rng)
        # igraph calls `getrandbits` a lot, so bind the fastest source once.
        # (`random_raw` is ~10× faster than `.integers(…)`)
        if isinstance(self._rng, _LegacyRng):
            # Match 64-bit LP64 `RandomState.tomaxint()` (63 bits) on all platforms.
            orig = self._rng.state
            st = orig.get_state(legacy=False)
            bg: BitGenerator = getattr(np.random, st["bit_generator"])()
            shared = np.random.RandomState(bg)
            shared.set_state(st)
            self._rng = _LegacyRng(self._rng.arg, shared)
            self._sync_state: (
                tuple[np.random.RandomState, np.random.RandomState] | None
            ) = (orig, shared)
            raw = bg.random_raw
            self._raw: Callable[[], int] = (
                (lambda: ((raw() << 32) | raw()) >> 1)
                if isinstance(bg, np.random.MT19937)
                else (lambda: raw() >> 1)
            )
        else:
            self._sync_state = None
            self._raw = self._rng.bit_generator.random_raw

    def getrandbits(self, k: int) -> int:
        return self._raw() & ((1 << k) - 1)

    def randint(self, a: int, b: int) -> np.int64:
        """Can’t use `endpoint` here as _LegacyRng doesn’t support it."""
        return self._rng.integers(a, b + 1)

    def __getattr__(self, attr: str):
        return getattr(self._rng, "normal" if attr == "gauss" else attr)


@contextmanager
def _set_igraph_rng(rng: SeedLike | RNGLike | None) -> Generator[None]:
    ensure_igraph()
    import igraph

    if rng is None:  # unseeded, so igraph’s native (and fastest) RNG is fine
        yield None
        return
    ig_rng = _RNGIgraph(rng)
    try:
        igraph.set_random_number_generator(ig_rng)
        yield None
    finally:
        igraph.set_random_number_generator(random)
        if ig_rng._sync_state is not None:
            orig, shared = ig_rng._sync_state
            orig.set_state(shared.get_state(legacy=False))


###################################
# Compatibility with legacy numpy #
###################################


class _LegacyRng(np.random.Generator):
    """A `Generator` that wraps a legacy `RandomState` instance.

    To behave like a `RandomState`, it’s not enough to just use a MT19937 `bit_generator`
    (as in `Generator(RandomState(seed).bit_generator)`),
    so instead this hack uses the exact same random numbers as `RandomState(seed)`.
    """

    arg: _LegacyRandom
    state: np.random.RandomState

    def __init__(
        self, arg: _LegacyRandom, state: np.random.RandomState | None = None
    ) -> None:
        self.arg = arg
        self.state = check_random_state(arg) if state is None else state

    def __str__(self) -> str:
        return f"LegacyRng({self.arg!r})"

    @property
    def bit_generator(self) -> BitGenerator:
        msg = "A _LegacyRng instance has no `bit_generator` attribute."
        raise AttributeError(msg)

    @classmethod
    def wrap_global(
        cls,
        arg: _LegacyRandom = None,
        state: np.random.RandomState | None = None,
    ) -> Self:
        """Create a generator that wraps the global `RandomState` backing the legacy `np.random` functions."""
        if arg is not None:
            if isinstance(arg, np.random.RandomState):
                np.random.set_state(arg.get_state(legacy=False))  # noqa: NPY002
                return _LegacyRng(arg, state)
            np.random.seed(arg)  # noqa: NPY002
        return _LegacyRng(arg, np.random.RandomState(np.random.get_bit_generator()))

    def spawn(self, n_children: int) -> list[Self]:
        """Return `self` `n_children` times.

        In a real generator, the spawned children are independent,
        but for backwards compatibility we return the same instance so that its internal state is advanced by each child.
        """
        return [self] * n_children

    @classmethod
    def _delegate(cls) -> None:
        names = dict(integers="randint")
        for name, meth in np.random.Generator.__dict__.items():
            if name.startswith("_") or not callable(meth) or name in cls.__dict__:
                continue

            def mk_wrapper(name: str, meth):
                # Old pytest versions try to run the doctests
                @wraps(meth, assigned=set(WRAPPER_ASSIGNMENTS) - {"__doc__"})
                def wrapper(self: _LegacyRng, *args, **kwargs):
                    return getattr(self.state, name)(*args, **kwargs)

                return wrapper

            setattr(cls, name, mk_wrapper(names.get(name, name), meth))


_LegacyRng._delegate()


def _if_legacy_apply_global(rng: np.random.Generator, /) -> np.random.Generator:
    """Wrap the global legacy RNG if `rng` is a `_LegacyRng`.

    This is used where our code used to  call `np.random.seed()`.
    It’s a no-op if `rng` is not a `_LegacyRng`.
    """
    if not isinstance(rng, _LegacyRng):
        return rng

    return _LegacyRng.wrap_global(rng.arg, rng.state)


def _legacy_random_state(
    rng: SeedLike | RNGLike | None, /, *, always_state: bool = False
) -> _LegacyRandom:
    """Convert a np.random.Generator into a legacy `random_state` argument.

    If `rng` is already a `_LegacyRng`, return its original `arg` attribute.
    """
    if isinstance(rng, _LegacyRng):
        return rng.state if always_state else rng.arg
    [bitgen] = np.random.default_rng(rng).bit_generator.spawn(1)
    return np.random.RandomState(bitgen)


def _rng_kwds(
    target: Callable | type, /, rng: np.random.Generator | None
) -> dict[str, np.random.Generator | _LegacyRandom]:
    """Pass `rng` to `target` as whichever of `rng`/`random_state` it accepts.

    Prefers `rng` if `target` accepts both,
    converts to a legacy `random_state` if that’s all it accepts,
    and returns `{}` if it accepts neither.
    """
    if rng is None:
        return {}
    params = signature(target).parameters
    if "rng" in params:
        return dict(rng=rng)
    if "random_state" in params:
        return dict(random_state=_legacy_random_state(rng))
    return {}


def _accepts_legacy_random_state[**P, R](
    random_state_default: _LegacyRandom, /
) -> Callable[[Callable[P, R]], Callable[P, R]]:
    """Make a function accept `random_state: _LegacyRandom` and pass it as `rng`.

    If the decorated function is called with a `random_state` argument,
    it’ll be wrapped in a `_LegacyRng`.
    Passing both `rng` and `random_state` at the same time is an error.
    If neither is given, `random_state_default` is used.
    """

    def decorator(func: Callable[P, R]) -> Callable[P, R]:
        @wraps(func)
        def wrapper(*args: P.args, **kwargs: P.kwargs) -> R:
            match "random_state" in kwargs, "rng" in kwargs:
                case True, True:
                    msg = "Specify at most one of `rng` and `random_state`."
                    raise TypeError(msg)
                case True, False:
                    kwargs["rng"] = _LegacyRng(kwargs.pop("random_state"))
                case False, False:
                    kwargs["rng"] = _LegacyRng(random_state_default)
            return func(*args, **kwargs)

        return wrapper

    return decorator


###################
# Random k-tuples #
###################


def ith_k_tuple(
    indices: NDArray[np.integer], /, *, n: int, k: int
) -> NDArray[np.int64]:
    """Calculate the k-tuple corresponding to the given :func:`itertools.product` index.

    Given the `n**k` possible k-tuples, this function returns the k-tuples that
    `[list(product(range(n), repeat=k))[i] for i in indices]` would evaluate to.

    Parameters
    ----------
    indices
        The tuple indices (must all be in `range(n**k)`).
    n
        The number of possible choices.
    k
        The length of each tuple.

    Returns
    -------
    A 2D array where each row is the k-tuple corresponding to the index.

    Raises
    ------
    ValueError
        If any of the indices are out of range.
    """
    if np.any((indices < 0) | (indices >= n**k)):  # pragma: no cover
        msg = f"Indices are out of range({n**k})."
        raise ValueError(msg)

    power_of_n = n ** np.arange(k - 1, -1, -1)  # [n^(k-1), n^(k-2), ..., n^0]
    return (indices[:, None] // power_of_n) % n


def random_k_tuples(
    size: int, *, n: int, k: int, rng: SeedLike | RNGLike | None = None
) -> NDArray[np.int64]:
    """Draw `size` distinct `k`-tuples of values in `range(n)` from the `n**k` possible tuples.

    Parameters
    ----------
    size
        The number of distinct k-tuples to draw.
    n
        The number of possible choices.
    k
        The length of the tuple.
    rng
        The random number generator to use.

    Returns
    -------
    A 2D array where each row is a distinct k-tuple.

    Raises
    ------
    ValueError
        If `size` is greater than the total number of possible k-tuples.
    """
    rng = np.random.default_rng(rng)

    total_possible = n**k
    if size > total_possible:  # pragma: no cover
        msg = f"Error: Cannot draw {size} unique k-tuples. Total possible is {total_possible}."
        raise ValueError(msg)

    indices = rng.choice(total_possible, size=size, replace=False)
    return ith_k_tuple(indices, n=n, k=k)


def random_str(
    size: int = 1, *, length: int, alphabet: str, rng: SeedLike | RNGLike | None = None
) -> NDArray[np.str_]:
    """Draw `size` distinct strings of length `k` from the given alphabet.

    Parameters
    ----------
    size
        The number of distinct strings to draw.
    length
        The length of each string.
    alphabet
        The alphabet to draw from.
    rng
        The random number generator to use.

    Returns
    -------
    A 0-1D array where each element is a distinct string of length `length`.
    """
    letters = np.array(list(alphabet), dtype="U1")
    indices = random_k_tuples(size, n=len(letters), k=length, rng=rng)
    return letters[indices].view(f"U{length}").squeeze()
