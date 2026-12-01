"""A private pytest plugin."""

from __future__ import annotations

import os
import sys
from importlib.util import find_spec
from typing import TYPE_CHECKING

from packaging.version import Version

if sys.version_info < (3, 15):
    from types import MappingProxyType as frozendict  # noqa: N813

import pooch
import pytest

from .fixtures import *  # noqa: F403
from .marks import needs

if TYPE_CHECKING:
    from collections.abc import Generator, Mapping
    from pathlib import Path

if find_spec("jax"):
    import jax

    # JAX defaults to 32-bit dtypes; enable 64-bit so results match the numpy
    # reference values in the tests.
    jax.config.update("jax_enable_x64", True)  # noqa: FBT003

MARK_RETRY_DOWNLOAD = pytest.mark.flaky(
    reruns=5,
    reruns_delay=2,
    # The list of matches here probably needs to be expanded
    only_rerun=[r"ConnectionError", r"HTTPError"],
)


_original_settings: Mapping[str, object] | None = None


# Defining it here because it’s autouse.
@pytest.fixture(autouse=True)
def original_settings(
    request: pytest.FixtureRequest,
    cache: pytest.Cache,
    tmp_path_factory: pytest.TempPathFactory,
    monkeypatch: pytest.MonkeyPatch,
) -> Generator[Mapping[str, object]]:
    """Switch to agg backend, reset settings, and close all figures at teardown."""
    # make sure seaborn is imported and did its thing
    import anndata as ad
    import seaborn as sns  # noqa: F401
    from matplotlib import pyplot as plt
    from matplotlib.testing import setup

    import scanpy as sc
    from scanpy._compat import pkg_version

    global _original_settings  # noqa: PLW0603
    if _original_settings is None:
        # can’t use `model_dump` here because of https://github.com/pydantic/pydantic/issues/8907
        _original_settings = frozendict({
            s: getattr(sc.settings, s)
            for s in (
                type(sc.settings).model_fields | type(sc.settings).model_computed_fields
            )
        })

    setup()
    sc.settings.preset = sc.Preset.ScanpyV1
    if pkg_version("anndata") < Version("0.13"):
        ad.settings.zarr_write_format = 3
    ad.settings.auto_shard_zarr_v3 = True
    sc.settings.logfile = sys.stderr
    sc.settings.verbosity = sc.Verbosity.hint
    sc.settings.autoshow = True
    # create directory for debug data
    cache.mkdir("debug")
    # reuse data files between test runs (unless overwritten in the test)
    sc.settings.datasetdir = cache.mkdir("scanpy-data")
    pooch.os_cache = pooch.utils.os_cache = pooch.core.os_cache = lambda p: (
        sc.settings.datasetdir / p
    )
    # create new writedir for each test run
    sc.settings.writedir = tmp_path_factory.mktemp("scanpy_write")

    if isinstance(request.node, pytest.DoctestItem):
        _modify_doctests(request)

    yield _original_settings

    plt.close("all")
    # also reset at teardown: module/session fixtures are set up before this fixture
    sc.settings.preset = sc.Preset.ScanpyV1


@pytest.fixture(autouse=True, scope="session")
def max_threads() -> Generator[int]:
    """Limit number of threads used per worker when using pytest-xdist.

    Prevents oversubscription of the CPU when multiple tests with parallel code are
    running at once.
    """
    if (n_workers := os.environ.get("PYTEST_XDIST_WORKER_COUNT")) is not None:
        import threadpoolctl

        n_cpus = os.cpu_count() or 1
        n_workers = int(n_workers)
        max_threads = max(n_cpus // n_workers, 1)

        with threadpoolctl.threadpool_limits(limits=max_threads):
            yield max_threads
    else:
        yield 0


def pytest_ignore_collect(collection_path: Path, config: pytest.Config) -> bool:
    return "_v2" in collection_path.parts and not bool(find_spec("holoviews"))


@pytest.hookimpl(tryfirst=True)  # before `-m` deselection
def pytest_collection_modifyitems(
    config: pytest.Config, items: list[pytest.Item]
) -> None:
    from scanpy._utils import import_name

    # set by the `hatch-test.*-internet` envs
    mode = os.environ.get("SCANPY_INTERNET_TESTS", "skip")
    if mode not in {"skip", "only", "include"}:
        msg = f"SCANPY_INTERNET_TESTS must be skip, only, or include, not {mode!r}"
        raise pytest.UsageError(msg)

    skip_internet = pytest.mark.skip(
        reason="set SCANPY_INTERNET_TESTS=include or only to run"
    )
    selected: list[pytest.Item] = []
    deselected: list[pytest.Item] = []
    for item in items:
        # mark at collection time so `-m internet` selects these doctests too
        if isinstance(item, pytest.DoctestItem) and getattr(
            import_name(item.name), "_doctest_internet", False
        ):
            item.add_marker(pytest.mark.internet)
        if is_internet := "internet" in item.keywords:
            item.add_marker(MARK_RETRY_DOWNLOAD)
            if mode == "skip":
                item.add_marker(skip_internet)
        (deselected if mode == "only" and not is_internet else selected).append(item)
    if deselected:
        config.hook.pytest_deselected(items=deselected)
        items[:] = selected


def _modify_doctests(request: pytest.FixtureRequest) -> None:
    from scanpy._utils import import_name

    assert isinstance(request.node, pytest.DoctestItem)

    request.getfixturevalue("_doctest_env")

    func = import_name(request.node.name)
    needs_mod: str | None
    skip_reason: str | None
    if (
        (needs_mod := getattr(func, "_doctest_needs", None))
        and (skip_reason := needs[needs_mod].skip_reason)
    ) or (skip_reason := getattr(func, "_doctest_skip_reason", None)):
        pytest.skip(reason=skip_reason)


assert "scanpy" not in sys.modules, (
    "scanpy is already imported, this will mess up test coverage"
)
