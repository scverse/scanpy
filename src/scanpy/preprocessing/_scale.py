from __future__ import annotations

from functools import singledispatch
from operator import truediv
from typing import TYPE_CHECKING, NamedTuple, TypedDict

import numba
import numpy as np
from anndata import AnnData
from array_api_compat import array_namespace
from fast_array_utils.numba import njit
from fast_array_utils.stats import mean_var
from fast_array_utils.types import HasArrayNamespace
from numpy.typing import NDArray  # runtime: `ScaleResult`’s default
from scverse_misc import Deprecation, deprecated_arg

from .. import logging as logg
from .._compat import CSBase, CSCBase, CSRBase, DaskArray, warn
from .._docs import doc_mask, doc_out_multi, doc_use
from .._settings import Default, settings
from .._utils import (
    _doc_params,
    axis_mul_or_truediv,
    check_array_function_arguments,
    dematrix,
    expose_dispatch,
    raise_not_implemented_error_if_backed_type,
    view_to_actual,
)
from ..get._out import _out_dests, _use_dest, _write_dests, deprecated_copy
from ..get._types import AdRef
from ..get._use import _check_mask, _get_arr, _mask_arg, _resolve_obs

if TYPE_CHECKING:
    from typing import TypeAlias

    from numpy.typing import ArrayLike

    from ..get._out import OutKind
    from ..get._types import Mask, RepAcc, VecRef

# not `type`: Sphinx would render the private name in signatures
_Array: TypeAlias = CSBase | np.ndarray | DaskArray  # noqa: UP040
type _Stat = NDArray[np.float64] | DaskArray


class ScaleResult[
    M = np.ndarray | CSBase | DaskArray,
    V = NDArray[np.float64] | DaskArray,
](NamedTuple):
    """Outputs of :func:`~scanpy.pp.scale`."""

    scaled: M
    """The scaled matrix."""
    mean: V
    """Means per variable before scaling."""
    std: V
    """Standard deviations per variable before scaling."""


class ScaleOut(TypedDict, total=False):
    """Where a mapping `out` of :func:`~scanpy.pp.scale` writes each output, see :class:`~scanpy.pp.ScaleResult`."""

    scaled: RepAcc | str
    mean: VecRef
    std: VecRef


SCALE_KINDS: ScaleResult[set[OutKind], set[OutKind]] = ScaleResult(
    {"layer", "obsm"}, {"var"}, {"var"}
)
"""Where `out` can write the outputs of `pp.scale`."""

doc_out_scale = doc_out_multi(
    dict(
        scaled=("The scaled matrix. By default written to the place `use` reads from."),
        mean=(
            "Means per variable before scaling. By default written to `A.var['mean']` "
            "(`A.var['mean of {mask}']` or `A.var['mean with mask']` if `mask` is given)."
        ),
        std=(
            "Standard deviations per variable before scaling. By default written to `A.var['std']` "
            "(`A.var['std of {mask}']` or `A.var['std with mask']` if `mask` is given)."
        ),
    ),
    example="{'scaled': A.layers['scaled']}",
    returns=":class:`~scanpy.pp.ScaleResult`",
)


@singledispatch
def clip[A: _Array](
    x: ArrayLike | A, *, max_value: float, zero_center: bool = True
) -> A:
    raise NotImplementedError


@clip.register(np.ndarray)
def _(x: np.ndarray, *, max_value: float, zero_center: bool = True) -> np.ndarray:
    return clip_array(x, max_value=max_value, zero_center=zero_center)


@clip.register(CSBase)
def _(x: CSBase, *, max_value: float, zero_center: bool = True) -> CSBase:
    x.data = clip(x.data, max_value=max_value, zero_center=zero_center)
    return x


@clip.register(DaskArray)
def _(x: DaskArray, *, max_value: float, zero_center: bool = True) -> DaskArray:
    return x.map_blocks(
        clip, max_value=max_value, zero_center=zero_center, dtype=x.dtype, meta=x._meta
    )


@clip.register(HasArrayNamespace)
def _(x, *, max_value: float, zero_center: bool = True):
    xp = array_namespace(x)
    return xp.clip(x, min=-max_value if zero_center else None, max=max_value)


@njit
def clip_array(
    x: NDArray[np.floating], /, *, max_value: float, zero_center: bool
) -> NDArray[np.floating]:
    a_min, a_max = -max_value, max_value
    if x.ndim > 1:
        for r, c in numba.pndindex(x.shape):
            if x[r, c] > a_max:
                x[r, c] = a_max
            elif x[r, c] < a_min and zero_center:
                x[r, c] = a_min
    else:
        for i in numba.prange(x.size):
            if x[i] > a_max:
                x[i] = a_max
            elif x[i] < a_min and zero_center:
                x[i] = a_min
    return x


def _cast_to_float[A: _Array](x: A) -> A:
    """Cast integer input to float, as scaling leads to float results."""
    msg = (
        "... as scaling leads to float results, integer "
        "input is cast to float, returning copy."
    )
    if isinstance(x, np.ndarray | CSBase | DaskArray):
        if not np.issubdtype(x.dtype, np.integer):
            return x
        logg.info(msg)
        return x.astype(np.float64)
    xp = array_namespace(x)
    if not xp.isdtype(x.dtype, "integral"):
        return x
    logg.info(msg)
    return xp.astype(x, xp.float64)


def _center_and_std[A: _Array](x: A, *, zero_center: bool) -> tuple[A, _Stat, _Stat]:
    """Subtract the mean (if `zero_center`) and return the standard deviation."""
    mean, var = mean_var(x, axis=0, correction=1)

    if isinstance(x, np.ndarray | CSBase | DaskArray):
        std = np.sqrt(var)
        std[std == 0] = 1
        if zero_center:
            if isinstance(x, CSBase) or (
                isinstance(x, DaskArray) and isinstance(x._meta, CSBase)
            ):
                msg = "zero-centering a sparse array/matrix densifies it."
                warn(msg, UserWarning)
            x -= mean
            x = dematrix(x)
    else:
        xp = array_namespace(x)
        std = xp.sqrt(var)
        std = xp.where(std == 0, xp.ones_like(std), std)
        if zero_center:
            x = x - mean

    return x, mean, std


@singledispatch
def _scale(data, **kwargs):
    """Dispatch on array kind. `AnnData` goes to `scale_anndata`, see `scale`."""
    return scale_array(data, **kwargs)


@_doc_params(
    mask=doc_mask(
        "Restrict both the derivation of scaling parameters and the scaling itself\n"
        "    to a certain set of observations.",
        dim="obs",
        extra="This will transform data from csc to csr format if `issparse(data)`.",
    ),
    use=doc_use("Which matrix to scale."),
    out=doc_out_scale,
)
@expose_dispatch(_scale)
@deprecated_arg("mask_obs", Deprecation("1.13.0", "Use `mask` instead."))
@deprecated_arg("layer", Deprecation("1.13.0", "Use `use`/`out` instead."))
@deprecated_arg("obsm", Deprecation("1.13.0", "Use `use`/`out` instead."))
@deprecated_copy
def scale[A: _Array](
    data: AnnData | A,
    *,
    zero_center: bool | Default = Default(preset=("scale", "zero_center")),
    max_value: float | None = None,
    use: RepAcc | str | None = None,
    out: RepAcc | str | ScaleOut | bool = False,
    mask: Mask | None = None,
    # deprecated
    copy: bool = False,
    layer: str | None = None,
    obsm: str | None = None,
    mask_obs: Mask | None = None,
) -> AnnData | A | ScaleResult | None:
    """Scale data to unit variance and zero mean.

    .. note::
        Variance and standard deviation are computed with Bessel's correction,
        i.e. dividing by ``n_obs - 1`` (``ddof=1``), matching :func:`numpy.std`
        with ``ddof=1`` rather than the numpy default of ``ddof=0`` (population
        variance). The difference is negligible for large `n_obs` but can matter for
        small datasets, where it also slightly shifts where `max_value`
        clipping takes effect.

    .. note::
        Variables (genes) that do not display any variation (are constant across
        all observations) are retained and (for zero_center==True) set to 0
        during this operation. In the future, they might be set to NaNs.

    .. array-support:: pp.scale

    Parameters
    ----------
    data
        The (annotated) data matrix of shape `n_obs` × `n_vars`.
        Rows correspond to cells and columns to genes.
    zero_center
        If `False`, omit zero-centering variables, which allows to handle sparse
        input efficiently.
        The default will be removed in scanpy 2.0.
    max_value
        Clip (truncate) to this value after scaling. If `None`, do not clip.
    {use}
    {out}
    copy
        Whether to leave the input unmodified:
        For :class:`~anndata.AnnData` input, return a scaled copy of it.
    {mask}

    Returns
    -------
    For array input, returns the scaled matrix.
    Otherwise, returns the outputs as a :class:`~scanpy.pp.ScaleResult` if `out=True`,
    a copy of `adata` if `copy=True`, else `None`.
    By default sets the following fields (see `out` for others):

    `adata.X` | `adata.layers[...]` : :class:`numpy.ndarray` | :class:`scipy.sparse.csr_matrix` (dtype `float`)
        Scaled count data matrix, written where `use` reads from.
    `adata.var['mean']` : :class:`pandas.Series` (dtype `float`)
        Means per gene before scaling.
    `adata.var['std']` : :class:`pandas.Series` (dtype `float`)
        Standard deviations per gene before scaling.

    """
    # validated here, before dispatch, so array input gets these messages too
    if not isinstance(data, AnnData):
        check_array_function_arguments(layer=layer, obsm=obsm, use=use)
        if out is not False:
            msg = "Argument `out` is only valid if an AnnData object is passed."
            raise TypeError(msg)
        return _scale(
            data,
            zero_center=zero_center,
            max_value=max_value,
            copy=copy,
            mask=mask,
            mask_obs=mask_obs,
        )
    return scale_anndata(
        data,
        zero_center=zero_center,
        max_value=max_value,
        use=use,
        out=out,
        mask=mask,
        layer=layer,
        obsm=obsm,
        mask_obs=mask_obs,
    )


@_scale.register(np.ndarray)
@_scale.register(DaskArray)
@_scale.register(CSBase)
@_scale.register(HasArrayNamespace)
def scale_array[A: _Array](
    x: A,
    *,
    zero_center: bool | Default = Default(preset=("scale", "zero_center")),
    max_value: float | None = None,
    copy: bool = False,
    return_mean_std: bool = False,
    mask: NDArray[np.bool] | None = None,
    mask_obs: NDArray[np.bool] | None = None,
) -> A | tuple[A, _Stat, _Stat]:
    if copy:
        x = x.copy()

    if isinstance(zero_center, Default):
        if settings.preset.scale.zero_center is None:
            msg = "scale() missing 1 required keyword argument: 'zero_center'"
            raise TypeError(msg)
        zero_center = settings.preset.scale.zero_center
    if not zero_center and max_value is not None:
        logg.info(  # Be careful of what? This should be more specific
            "... be careful when using `max_value` without `zero_center`."
        )
    x = _cast_to_float(x)

    mask = _mask_arg(mask, mask_obs, dim="obs")
    mask = (
        # For CSR matrices, default to a set mask to take the `scale_array_masked` path.
        # This is faster than the maskless `axis_mul_or_truediv` path.
        np.ones(x.shape[0], dtype=np.bool)
        if isinstance(x, CSRBase) and mask is None and not zero_center
        else _check_mask(x, mask, "obs")
    )
    if mask is not None:
        return scale_array_masked(
            x,
            mask,
            zero_center=zero_center,
            max_value=max_value,
            return_mean_std=return_mean_std,
        )

    if (
        zero_center
        and isinstance(x, CSBase)
        and x.dtype in (np.float32, np.float64)
        and x.has_canonical_format
    ):
        x, mean, std = _scale_sparse_to_dense(x, max_value=max_value)
        return (x, mean, std) if return_mean_std else x

    x, mean, std = _center_and_std(x, zero_center=zero_center)

    x = axis_mul_or_truediv(
        x,
        std,
        op=truediv,
        out=x if isinstance(x, np.ndarray | CSBase) else None,
        axis=1,
    )

    # do the clipping
    if max_value is not None:
        x = clip(x, max_value=max_value, zero_center=zero_center)
    if return_mean_std:
        return x, mean, std
    else:
        return x


def scale_array_masked[A: _Array](
    x: A,
    mask_obs: NDArray[np.bool],
    *,
    zero_center: bool = True,
    max_value: float | None = None,
    return_mean_std: bool = False,
) -> A | tuple[A, _Stat, _Stat]:
    if isinstance(x, CSBase) and not zero_center:
        if isinstance(x, CSCBase):
            x = x.tocsr()
        all_rows = mask_obs.ndim == 1 and mask_obs.all()
        mean, var = mean_var(x if all_rows else x[mask_obs, :], axis=0, correction=1)
        std = np.sqrt(var)
        std[std == 0] = 1

        scale_and_clip_csr(
            x.indptr,
            x.indices,
            x.data,
            std=std,
            mask_obs=mask_obs,
            max_value=max_value,
        )
    else:
        x[mask_obs, :], mean, std = scale_array(
            x[mask_obs, :],
            zero_center=zero_center,
            max_value=max_value,
            return_mean_std=True,
        )

    if return_mean_std:
        return x, mean, std
    else:
        return x


def _scale_sparse_to_dense(
    x: CSBase, *, max_value: float | None
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Center, scale, and clip `x` into a new dense array in a single pass."""
    warn("zero-centering a sparse array/matrix densifies it.", UserWarning)
    mean, var = mean_var(x, axis=0, correction=1)
    std = np.sqrt(var)
    std[std == 0] = 1
    # value of the implicit zeros, which make up most of the output
    background = (0 - mean) / std
    if max_value is not None:
        background = clip_array(background, max_value=max_value, zero_center=True)
    if isinstance(x, CSRBase):
        out = np.empty(x.shape, dtype=np.float64, order="C")
        _scale_csr_to_dense_kernel(
            x, mean=mean, std=std, background=background, max_value=max_value, out=out
        )
    else:
        out = np.empty(x.shape, dtype=np.float64, order="F")
        _scale_csc_to_dense_kernel(
            x, mean=mean, std=std, background=background, max_value=max_value, out=out
        )
    return out, mean, std


@njit
def _scale_csr_to_dense_kernel(
    x: CSRBase,
    *,
    mean: NDArray[np.float64],
    std: NDArray[np.float64],
    background: NDArray[np.float64],
    max_value: float | None,
    out: NDArray[np.float64],
) -> None:
    for i in numba.prange(out.shape[0]):
        out[i, :] = background
        for j in range(x.indptr[i], x.indptr[i + 1]):
            col = x.indices[j]
            val = (x.data[j] - mean[col]) / std[col]
            if max_value is not None:
                if val > max_value:
                    val = max_value
                elif val < -max_value:
                    val = -max_value
            out[i, col] = val


@njit
def _scale_csc_to_dense_kernel(
    x: CSCBase,
    *,
    mean: NDArray[np.float64],
    std: NDArray[np.float64],
    background: NDArray[np.float64],
    max_value: float | None,
    out: NDArray[np.float64],
) -> None:
    for col in numba.prange(out.shape[1]):
        out[:, col] = background[col]
        m = mean[col]
        s = std[col]
        for j in range(x.indptr[col], x.indptr[col + 1]):
            val = (x.data[j] - m) / s
            if max_value is not None:
                if val > max_value:
                    val = max_value
                elif val < -max_value:
                    val = -max_value
            out[x.indices[j], col] = val


@njit
def scale_and_clip_csr(
    indptr: NDArray[np.integer],
    indices: NDArray[np.integer],
    data: NDArray[np.floating],
    *,
    std: NDArray[np.floating],
    mask_obs: NDArray[np.bool],
    max_value: float | None,
) -> None:
    for i in numba.prange(len(indptr) - 1):
        if mask_obs[i]:
            for j in range(indptr[i], indptr[i + 1]):
                if max_value is not None:
                    data[j] = min(max_value, data[j] / std[indices[j]])
                else:
                    data[j] /= std[indices[j]]


@_scale.register(AnnData)
def scale_anndata(
    adata: AnnData,
    *,
    zero_center: bool | Default = Default(preset=("scale", "zero_center")),
    max_value: float | None = None,
    use: RepAcc | str | None = None,
    out: RepAcc | str | ScaleOut | bool = False,
    mask: Mask | None = None,
    layer: str | None = None,
    obsm: str | None = None,
    mask_obs: Mask | None = None,
) -> ScaleResult | None:
    use = _resolve_obs(use)
    mask = _mask_arg(mask, mask_obs, dim="obs")
    str_mean_std = ("mean", "std")
    if mask is not None:
        if isinstance(mask, str | AdRef):
            str_mean_std = (f"mean of {mask}", f"std of {mask}")
        else:
            str_mean_std = ("mean with mask", "std with mask")
        mask = _check_mask(adata, mask, "obs")
    # the scaled matrix goes back to where it was read from by default
    src = _use_dest(use, layer=layer, obsm=obsm)
    dests = _out_dests(
        out,
        None,
        dests=lambda _: ScaleResult(
            src, dict(var=str_mean_std[0]), dict(var=str_mean_std[1])
        ),
        kinds=SCALE_KINDS,
    )
    view_to_actual(adata)
    x = _get_arr(adata, use, layer=layer, obsm=obsm)
    raise_not_implemented_error_if_backed_type(x, "scale")
    vals = ScaleResult(
        *_scale(
            x,
            zero_center=zero_center,
            max_value=max_value,
            # scaling is in-place, so leave the source alone unless we write back over it
            copy=dests is True or src != dests[1].scaled,
            return_mean_std=True,
            mask=mask,
        )
    )
    if dests is True:
        return vals
    _write_dests(adata, vals, dests[1])
    return None
