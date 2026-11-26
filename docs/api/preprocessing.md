# Preprocessing: `pp`

```{eval-rst}
.. module:: scanpy.pp
```

```{eval-rst}
.. currentmodule:: scanpy
```

Filtering of highly-variable genes, batch-effect correction, per-cell normalization, preprocessing recipes.

Any transformation of the data matrix that is not a *tool*. Other than *tools*, preprocessing steps usually don’t return an easily interpretable annotation, but perform a basic transformation on the data matrix.

## Basic Preprocessing

For visual quality control, see {func}`~scanpy.pl.highest_expr_genes` and
{func}`~scanpy.pl.highly_variable_genes` in {mod}`scanpy.pl`.

```{eval-rst}
.. autosummary::
   :nosignatures:
   :toctree: generated/

   pp.calculate_qc_metrics
   pp.filter_cells
   pp.filter_genes
   pp.highly_variable_genes
   pp.log1p
   pp.pca
   pp.normalize_total
   pp.normalize_shifted_clr
   pp.regress_out
   pp.scale
   pp.sample
   pp.downsample_counts
```

## Recipes

```{eval-rst}
.. autosummary::
   :nosignatures:
   :toctree: generated/

   pp.recipe_zheng17
   pp.recipe_seurat
```

(pp-data-integration)=

## Data integration

Batch effect correction and other data integration.
Note that a simple batch correction method is available via {func}`pp.regress_out`.

```{eval-rst}
.. autosummary::
   :nosignatures:
   :toctree: generated/

   pp.combat
   pp.harmony_integrate
```

Batches can also be integrated at the level of the neighbor graph using {func}`pp.bbknn`.
Also see {ref}`data integration tools <data-integration>` and external {ref}`external data integration <external-data-integration>`.

## Doublet detection

```{eval-rst}
.. autosummary::
   :nosignatures:
   :toctree: generated/

   pp.scrublet
   pp.scrublet_simulate_doublets
```

## Sample demultiplexing

```{eval-rst}
.. autosummary::
   :nosignatures:
   :toctree: generated/

   pp.hashsolo
```

## Neighbors

```{eval-rst}
.. autosummary::
   :nosignatures:
   :toctree: generated/
   :template: function-dual

   pp.bbknn
   pp.neighbors
```

```{eval-rst}
.. module:: scanpy.neighbors.search
.. module:: scanpy.neighbors.refine
.. currentmodule:: scanpy
```

With {attr}`~scanpy.Preset.ScanpyV2Preview`, both take a `search` that finds each observation’s neighbors
and a `refine` that derives connectivities from their distances:

```{eval-rst}
.. autosummary::
   :nosignatures:
   :toctree: generated/

   neighbors.search.sklearn
   neighbors.refine.binary
   neighbors.refine.umap
   neighbors.refine.gauss
   neighbors.refine.phenograph
   neighbors.refine.seurat
```

## Output types

Functions with several outputs return a `…Result` if passed `out=True`,
and take a `…Out` mapping as `out` to write each output to a place of choice.

```{eval-rst}
.. autosummary::
   :nosignatures:
   :toctree: generated/

   pp.HashsoloResult
   pp.HashsoloOut
   pp.NeighborsResult
   pp.NeighborsOut
   pp.NormalizeTotalResult
   pp.NormalizeTotalOut
   pp.PcaResult
   pp.PcaOut
   pp.QcMetricsResult
   pp.QcMetricsOut
   pp.ScaleResult
   pp.ScaleOut
   pp.ScrubletResult
   pp.ScrubletOut
```
