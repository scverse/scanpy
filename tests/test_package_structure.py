from __future__ import annotations

import importlib
import sys
from collections import defaultdict
from inspect import Parameter, signature
from pathlib import Path
from typing import TYPE_CHECKING, TypedDict

import pytest
from anndata import AnnData
from scverse_misc.constants import ATTR_DEPRECATED_ARG

# CLI is locally not imported by default but on travis it is?
import scanpy.cli
from scanpy._utils import _docs, descend_classes_and_funcs, import_name

if TYPE_CHECKING:
    from typing import Any

mod_dir = Path(scanpy.__file__).parent
proj_dir = mod_dir.parent


api_module_names = [
    "sc",
    "sc.pp",
    "sc.tl",
    "sc.pl",
    "sc.experimental.pp",
    "sc.external.pp",
    "sc.external.tl",
    "sc.external.pl",
    "sc.io",
    "sc.get",
    "sc.logging",
    # "sc.neighbors",  # Not documented
    "sc.datasets",
    "sc.queries",
    "sc.metrics",
]
api_modules = {
    mod_name: import_name(f"scanpy{mod_name.removeprefix('sc')}")
    for mod_name in api_module_names
}


# get all exported functions that aren’t re-exports from anndata
api_functions = [
    pytest.param(func, f"{mod_name}.{name}", id=f"{mod_name}.{name}")
    for mod_name, mod in api_modules.items()
    for name in sorted(mod.__all__)
    if callable(func := getattr(mod, name))
    and func.__module__.startswith(("scanpy.", "scanpy_v1_plotting"))
    if not (
        isinstance(func, type) and issubclass(func, dict | tuple)
    )  # TypedDict, NamedTuple
]


# `out=True` returns a `…Result` NamedTuple, a mapping `out` is typed as the `…Out` TypedDict
api_results = [
    pytest.param(
        getattr(mod, name),
        getattr(mod, f"{name.removesuffix('Result')}Out", None),
        id=f"{mod_name}.{name}",
    )
    for mod_name, mod in api_modules.items()
    for name in sorted(mod.__all__)
    if name.endswith("Result") and issubclass(getattr(mod, name), tuple)
]


@pytest.mark.skipif(sys.version_info < (3, 14), reason="needs `annotationlib`")
@pytest.mark.parametrize(("result", "out"), api_results)
def test_result_out_fields_match(result: type, out: type | None) -> None:
    from annotationlib import Format, get_annotations

    assert out is not None, f"{result.__name__} has no matching …Out TypedDict"
    assert tuple(out.__annotations__) == tuple(result.__annotations__)

    # functions taking the `…Out` mapping take a single accessor for the primary (first) output, if any
    fields = get_annotations(out, format=Format.STRING)
    primary = _union(next(iter(fields.values())))
    funcs = {
        qualname: _union(param.annotation) - {out.__name__, "bool", "Default"}
        for f, qualname in (p.values for p in api_functions)
        if (param := signature(f).parameters.get("out"))
        and out.__name__ in _union(param.annotation)
    }
    assert funcs, f"no function takes `out: {out.__name__}`"
    for qualname, single in funcs.items():
        assert single in ({*()}, primary), qualname


@pytest.mark.xfail(reason="TODO: unclear if we want this to totally match, let’s see")
def test_descend_classes_and_funcs():
    funcs = set(descend_classes_and_funcs(scanpy, "scanpy"))
    assert {p.values[0] for p in api_functions} == funcs


@pytest.mark.parametrize(
    ("f", "qualname"),
    [p for p in api_functions if p.id.startswith("sc.external.")],
)
def test_external_funcs_are_deprecated(f, qualname) -> None:
    assert getattr(f, "__deprecated__", None), f"{qualname} is not deprecated"


@pytest.mark.filterwarnings("error::FutureWarning:.*Import anndata.*")
def test_import_future_anndata_import_warning():
    import scanpy

    importlib.reload(scanpy)


@pytest.mark.parametrize(
    "module_name",
    ["scanpy.preprocessing._simple", "scanpy.preprocessing._qc"],
)
def test_no_private_numpy_typing_import(
    monkeypatch: pytest.MonkeyPatch, module_name: str
) -> None:
    """Ensure preprocessing modules import without accessing removed private numpy._typing modules (#4657)."""
    monkeypatch.setitem(sys.modules, "numpy._typing._array_like", None)
    mod = importlib.import_module(module_name)
    importlib.reload(mod)


def param_is_pos(p: Parameter) -> bool:
    return p.kind in {
        Parameter.POSITIONAL_ONLY,
        Parameter.POSITIONAL_OR_KEYWORD,
    }


class ExpectedSig(TypedDict):
    first_name: str
    copy_default: Any
    return_ann: str | None


copy_sigs: defaultdict[str, ExpectedSig | None] = defaultdict(
    lambda: ExpectedSig(first_name="adata", copy_default=False, return_ann=None)
)
# full exceptions
copy_sigs["sc.external.tl.phenograph"] = None  # external
copy_sigs["sc.pp.filter_cells"] = None  # unclear `inplace` situation
copy_sigs["sc.pp.filter_genes"] = None  # unclear `inplace` situation
copy_sigs["sc.pp.subsample"] = None  # returns indices along matrix
copy_sigs["sc.pp.sample"] = None  # returns indices along matrix
# partial exceptions: “data” instead of “adata”
copy_sigs["sc.pp.log1p"]["first_name"] = "data"
copy_sigs["sc.pp.pca"]["first_name"] = "data"
copy_sigs["sc.pp.scale"]["first_name"] = "data"
copy_sigs["sc.pp.sqrt"]["first_name"] = "data"
# other partial exceptions
copy_sigs["sc.external.pp.magic"]["copy_default"] = None


def _union(ann: str) -> set[str]:
    return set(ann.split(" | "))


@pytest.mark.parametrize(("f", "qualname"), api_functions)
def test_sig_conventions(f, qualname):
    sig = signature(f)

    # TODO: replace the following check with lint rule for all funtions eventually
    n_pos = sum(1 for p in sig.parameters.values() if param_is_pos(p))
    assert n_pos <= 3, "Public functions should have <= 3 positional parameters"

    first_param = next(iter(sig.parameters.values()), None)
    if first_param is None:
        return

    if first_param.name == "adata":
        assert first_param.annotation in {"AnnData", AnnData}
    elif first_param.name == "data":
        assert first_param.annotation.startswith("AnnData |")
    elif first_param.name in {"filename", "path"}:
        assert first_param.annotation == "PathLike[str] | str"

    # Test if functions with `copy` follow conventions
    if (copy_param := sig.parameters.get("copy")) is not None and (
        expected_sig := copy_sigs[qualname]
    ) is not None:
        s = ExpectedSig(
            first_name=first_param.name,
            copy_default=copy_param.default,
            return_ann=sig.return_annotation,
        )
        expected_sig = expected_sig.copy()
        if expected_sig["return_ann"] is None:
            expected_sig["return_ann"] = f"{first_param.annotation} | None"
        if "copy" in {d.arg for d in getattr(f, ATTR_DEPRECATED_ARG, [])}:
            # `@deprecated_copy`: `copy=True` returns the data, writing returns `None`,
            # and `out=True` returns whatever the function computes.
            assert _union(s.pop("return_ann")) >= _union(expected_sig.pop("return_ann"))
        assert s == expected_sig
        assert not param_is_pos(copy_param)


def getsourcefile(obj):
    """inspect.getsourcefile, but supports singledispatch."""
    from inspect import getsourcefile

    if wrapped := getattr(obj, "__wrapped__", None):
        return getsourcefile(wrapped)

    return getsourcefile(obj)


def getsourcelines(obj):
    """inspect.getsourcelines, but supports singledispatch."""
    from inspect import getsourcelines

    if wrapped := getattr(obj, "__wrapped__", None):
        return getsourcelines(wrapped)

    return getsourcelines(obj)


ALL_SPS = [_docs.ScipySparse(fmt) for fmt in ("csr", "csc")]


@pytest.mark.parametrize(
    ("include", "exclude", "expected"),
    [
        pytest.param("np", "", [_docs.Numpy()], id="np"),
        pytest.param("np", "np", [], id="remove_identical"),
        pytest.param(
            "np da",
            "",
            [_docs.Numpy(), _docs.DaskArray(_docs.Numpy())],
            id="dask_inherits",
        ),
        pytest.param(
            "np xp da",
            "",
            [_docs.Numpy(), _docs.ArrayApi(), _docs.DaskArray(_docs.Numpy())],
            id="dask_skips_xp",
        ),
        pytest.param(
            "sp da[sp[csr]]",
            [],
            [*ALL_SPS, _docs.DaskArray(_docs.ScipySparse("csr"))],
            id="include_fewer_nested",
        ),
        pytest.param(
            "da[sp[csc]]",
            [],
            [_docs.DaskArray(_docs.ScipySparse("csc"))],
            id="include_only_nested",
        ),
        pytest.param("da[sp[csc]]", "sp da", [], id="remove_more"),
        pytest.param(
            "sp da",
            "sp da[sp[csr]]",
            [_docs.DaskArray(_docs.ScipySparse("csc"))],
            id="only_dask_subset",
        ),
    ],
)
def test_array_type_selector(
    include: str, exclude: str, expected: list[_docs.ArrayType]
) -> None:
    inc, exc = (i.split(" ") if i else [] for i in (include, exclude))
    received = list(_docs.parse(inc, exc))
    assert received == expected
