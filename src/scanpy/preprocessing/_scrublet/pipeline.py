from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from fast_array_utils.stats import mean_var

from ..._utils.random import _legacy_random_state
from .sparse_utils import sparse_multiply

if TYPE_CHECKING:
    from .core import Scrublet


def normalize_variance(self: Scrublet) -> None:
    _, gene_vars = mean_var(self._counts_obs_norm, axis=0, correction=1)
    gene_stdevs = np.sqrt(gene_vars)
    self._counts_obs_norm = sparse_multiply(self._counts_obs_norm.T, 1 / gene_stdevs).T
    if self._counts_sim_norm is not None:
        self._counts_sim_norm = sparse_multiply(
            self._counts_sim_norm.T, 1 / gene_stdevs
        ).T


def truncated_svd(
    self: Scrublet,
    n_prin_comps: int,
    *,
    rng: np.random.Generator,
) -> None:
    if self._counts_sim_norm is None:
        msg = "_counts_sim_norm is not set"
        raise RuntimeError(msg)
    from sklearn.decomposition import TruncatedSVD

    svd = TruncatedSVD(
        n_components=n_prin_comps,
        random_state=_legacy_random_state(rng),
        algorithm="arpack",
    ).fit(self._counts_obs_norm)
    self.set_manifold(
        svd.transform(self._counts_obs_norm), svd.transform(self._counts_sim_norm)
    )


def pca(
    self: Scrublet,
    n_prin_comps: int,
    *,
    rng: np.random.Generator,
) -> None:
    if self._counts_sim_norm is None:
        msg = "_counts_sim_norm is not set"
        raise RuntimeError(msg)
    from sklearn.decomposition import PCA

    # ARPACK centers sparse input implicitly (using the observed gene means, also
    # for simulated cells), so neither matrix needs a dense cells-by-genes copy.
    pca = PCA(
        n_components=n_prin_comps,
        random_state=_legacy_random_state(rng),
        svd_solver="arpack",
    ).fit(self._counts_obs_norm)
    self.set_manifold(
        pca.transform(self._counts_obs_norm), pca.transform(self._counts_sim_norm)
    )
