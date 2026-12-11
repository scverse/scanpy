# *First compiled on May 5, 2017. Updated August 14, 2018.*
# # Clustering 3k PBMCs following a Seurat Tutorial
#
# This started out with a demonstration that Scanpy would allow to reproduce most of Seurat's
# ([Satija *et al.*, 2015](https://doi.org/10.1038/nbt.3192)) clustering tutorial as described on
# https://satijalab.org/seurat/articles/pbmc3k_tutorial.html (July 26, 2017), which we gratefully acknowledge.
# In the meanwhile, we have added and removed several pieces.
#
# The data consists in *3k PBMCs from a Healthy Donor* and is freely available from 10x Genomics
# ([here](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz)
# from this [webpage](https://support.10xgenomics.com/single-cell-gene-expression/datasets/1.1.0/pbmc3k)).
from __future__ import annotations

from functools import partial
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pytest
import threadpoolctl

import scanpy as sc
from testing.scanpy._pytest.marks import needs

if TYPE_CHECKING:
    from collections.abc import Callable

    from anndata import AnnData

HERE = Path(__file__).parent


@pytest.fixture(scope="session")
def image_dir() -> Path:
    return HERE / "_images" / "pbmc3k"


@needs.leidenalg
# https://github.com/pandas-dev/pandas/issues/61928
@pytest.mark.filterwarnings("ignore:invalid value encountered in cast:RuntimeWarning")
def test_pbmc3k(subtests: pytest.Subtests, plot_cmp) -> None:
    # ensure violin plots and other non-determinstic plots have deterministic behavior
    # TODO: rework this test for scanpy 2.0 so this is no longer necessary
    np.random.seed(0)  # noqa: NPY002
    plot_cmp = partial(plot_cmp, tol=20)
    adata = sc.datasets.pbmc3k()

    adata = _preprocess(adata, subtests, plot_cmp)
    _pca(adata, subtests, plot_cmp)
    _cluster(adata, subtests, plot_cmp)
    _find_marker_genes(adata, subtests, plot_cmp)
    _annotate_clusters(adata, subtests, plot_cmp)


def _preprocess(
    adata: AnnData, subtests: pytest.Subtests, plot_cmp: Callable[[str], None]
) -> AnnData:
    """Filter cells and genes, normalize, and select highly variable genes."""
    sc.pl.highest_expr_genes(adata, n_top=20, show=False)
    plot_cmp("highest_expr_genes")

    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)

    mito_genes = [name for name in adata.var_names if name.startswith("MT-")]
    # for each cell compute fraction of counts in mito genes vs. all genes
    # the `.A1` is only necessary as X is sparse to transform to a dense array after summing
    adata.obs["percent_mito"] = (
        np.sum(adata[:, mito_genes].X, axis=1).A1 / np.sum(adata.X, axis=1).A1
    )
    # add the total counts per cell as observations-annotation to adata
    adata.obs["n_counts"] = adata.X.sum(axis=1).A1

    with subtests.test("violin"):
        sc.pl.violin(
            adata,
            ["n_genes", "n_counts", "percent_mito"],
            jitter=False,
            multi_panel=True,
            show=False,
        )
        plot_cmp("violin")

    with subtests.test("scatter_1"):
        sc.pl.scatter(adata, x="n_counts", y="percent_mito", show=False)
        plot_cmp("scatter_1")
    with subtests.test("scatter_2"):
        sc.pl.scatter(adata, x="n_counts", y="n_genes", show=False)
        plot_cmp("scatter_2")

    adata = adata[adata.obs["n_genes"] < 2500, :]
    adata = adata[adata.obs["percent_mito"] < 0.05, :]

    logged = adata.copy()
    sc.pp.log1p(logged)
    adata.raw = logged

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    filter_result = sc.pp.highly_variable_genes(
        adata, min_mean=0.0125, max_mean=3, min_disp=0.5, out=True
    )
    assert filter_result is not None

    with subtests.test("highly_variable_genes"):
        sc.pl.highly_variable_genes(filter_result, show=False)
        plot_cmp("highly_variable_genes")

    adata = adata[:, filter_result["highly_variable"]].copy()
    sc.pp.regress_out(adata, ["n_counts", "percent_mito"])
    sc.pp.scale(adata, max_value=10)
    return adata


def _pca(
    adata: AnnData, subtests: pytest.Subtests, plot_cmp: Callable[[str], None]
) -> None:
    """Run PCA and plot its results."""
    # ARPACK's SVD solver is sensitive to BLAS thread count
    with threadpoolctl.threadpool_limits(limits=1):
        sc.pp.pca(adata, svd_solver="arpack")
    with subtests.test("pca"):
        sc.pl.pca(adata, color="CST3", show=False)
        plot_cmp("pca")

    with subtests.test("pca_variance_ratio"):
        sc.pl.pca_variance_ratio(adata, log=True, show=False)
        plot_cmp("pca_variance_ratio")


def _cluster(
    adata: AnnData, subtests: pytest.Subtests, plot_cmp: Callable[[str], None]
) -> None:
    """Compute neighbors and cluster them with Leiden."""
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)

    sc.tl.leiden(
        adata,
        resolution=0.9,
        random_state=1,
        directed=False,
        n_iterations=2,
        flavor="igraph",
    )

    with subtests.test("scatter_3"):
        sc.pl.scatter(adata, "CST3", "NKG7", color="leiden", show=False)
        plot_cmp("scatter_3")


def _relabel_leiden(adata: AnnData, subtests: pytest.Subtests) -> None:
    """Relabel leiden clusters consistently by their marker genes."""
    # Due to incosistency with our test runner vs local, these clusters need to
    # be pre-annotated as the numbers for each cluster are not consistent.
    marker_genes = [
        *["RP11-18H21.1", "GZMK", "CD79A", "FCGR3A"],
        *["GNLY", "S100A8", "FCER1A", "PPBP"],
    ]
    data_df = adata[:, marker_genes].to_df()
    data_df["leiden"] = adata.obs["leiden"]
    max_idxs = data_df.groupby("leiden", observed=True).mean().idxmax()
    with subtests.test("marker_genes_unique"):
        assert not max_idxs[marker_genes][
            max_idxs[marker_genes].duplicated(keep=False)
        ].tolist(), "Not all marker genes are unique per cluster"
    leiden_relabel = {
        max_idxs[marker_gene]: str(i) for i, marker_gene in enumerate(marker_genes)
    }
    adata.obs["leiden_old"] = adata.obs["leiden"].copy()
    adata.obs["leiden"] = adata.obs["leiden"].cat.rename_categories([
        leiden_relabel[key] for key in sorted(leiden_relabel.keys())
    ])
    # ensure that the column can be sorted for consistent plotting since it is by default unordered
    adata.obs["leiden"] = adata.obs["leiden"].cat.reorder_categories(
        list(map(str, range(len(adata.obs["leiden"].cat.categories)))), ordered=True
    )


def _find_marker_genes(
    adata: AnnData, subtests: pytest.Subtests, plot_cmp: Callable[[str], None]
) -> None:
    """Find and plot marker genes for the (relabeled) Leiden clusters."""
    _relabel_leiden(adata, subtests)

    sc.tl.rank_genes_groups(adata, "leiden")
    with subtests.test("rank_genes_groups_1"):
        sc.pl.rank_genes_groups(adata, n_genes=20, sharey=False, show=False)
        plot_cmp("rank_genes_groups_1")

    sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon")
    with subtests.test("rank_genes_groups_2"):
        sc.pl.rank_genes_groups(adata, n_genes=20, sharey=False, show=False)
        plot_cmp("rank_genes_groups_2")

    sc.tl.rank_genes_groups(adata, "leiden", groups=["0"], reference="1")
    with subtests.test("rank_genes_groups_3"):
        # 0 and 1 are separated too little and flip based on platform differences,
        # so we don’t do image comparison, only labels
        axs = sc.pl.rank_genes_groups(adata, groups="0", n_genes=20, show=False)
        assert axs is not None
        assert len(axs) == 1
        assert axs[0].get_title() == "0 vs. 1"
        assert [t.get_text() for t in axs[0].texts] == list(
            adata.uns["rank_genes_groups"]["names"]["0"][:20]
        )

    with subtests.test("rank_genes_groups_4"):
        # Same as above, plus the strip plot’s jitter is random.
        axs = sc.pl.rank_genes_groups_violin(adata, groups="0", n_genes=8, show=False)
        assert axs is not None
        assert len(axs) == 1
        assert axs[0].get_title() == "0 vs. 1"
        assert [t.get_text() for t in axs[0].get_xticklabels()] == list(
            adata.uns["rank_genes_groups"]["names"]["0"][:8]
        )


def _annotate_clusters(
    adata: AnnData, subtests: pytest.Subtests, plot_cmp: Callable[[str], None]
) -> None:
    """Name the clusters by cell type and plot markers."""
    new_cluster_names = [
        *["CD4 T cells", "CD8 T cells", "B cells", "NK cells"],
        *["FCGR3A+ Monocytes", "CD14+ Monocytes", "Dendritic cells", "Megakaryocytes"],
    ]
    adata.obs["leiden"] = adata.obs["leiden"].cat.rename_categories(new_cluster_names)

    with subtests.test("violin_2"):
        sc.pl.violin(
            adata, ["CST3", "NKG7", "PPBP"], groupby="leiden", rotation=90, show=False
        )
        plot_cmp("violin_2")
