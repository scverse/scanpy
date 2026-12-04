"""Scrublet embedding without neighbor-search or preprocessing overhead."""

from __future__ import annotations

import numpy as np
from scipy import sparse

from scanpy.preprocessing._scrublet import Scrublet, pipeline


class ScrubletPca:
    """PCA fit and observed/simulated projection from sparse counts."""

    params = (1_000, 10_000)
    param_names = ("n_cells",)

    def setup(self, n_cells):
        rng = np.random.default_rng(0)
        obs = sparse.random(n_cells, 2_000, density=0.03, format="csr", rng=rng)
        sim = obs[rng.integers(n_cells, size=2 * n_cells)].tocsc()
        self.scrub = Scrublet(obs)
        self.scrub._counts_obs_norm = obs.tocsc()
        self.scrub._counts_sim_norm = sim

    def time_pca(self, _):
        pipeline.pca(self.scrub, 30, svd_solver="arpack", rng=np.random.default_rng(0))

    def peakmem_pca(self, _):
        self.time_pca(_)
