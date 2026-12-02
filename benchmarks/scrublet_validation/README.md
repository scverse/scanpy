# Scrublet sparse PCA: design and controlled validation

Scrublet currently explicitly centers its sparse observed/simulated count matrices before converting both to dense arrays for PCA. This materializes cells-by-genes matrices and intermediate copies even though sklearn's ARPACK PCA supports sparse input and implicit centering.

This patch keeps variance-scaled counts sparse and delegates centering to PCA. On three experimentally annotated datasets, the modified embedding stage was 2.58–6.69× faster and full-workflow peak RSS fell 21–37%. End-to-end gains were smaller (1.12–1.54×), because neighbor search is unchanged.

- [x] Tests included: existing Scrublet tests plus dense-reference and no-densification regression tests.
- [ ] Release notes not necessary: a performance release fragment is included.
- [x] LLM or coding agent used: OpenAI Codex (GPT-6), for implementation, tests and benchmark analysis.
- [ ] If one was used, I, a human, have reviewed, understood and tested every changed line.

## Background: the standardized matrix Z

Let $X_o \in \mathbb{R}^{n \times p}$ and $X_s \in \mathbb{R}^{m \times p}$ be the observed and simulated matrices after Scanpy's existing filtering, HVG selection and count normalization. Rows are cells and columns are the same selected genes.

For each retained gene $j$ with positive variance, calculate the mean and sample standard deviation **from observed cells only**, including zero entries:

$$
\mu_j=\frac{1}{n}\sum_{i=1}^{n}(X_o)_{ij},
\qquad
\sigma_j=\sqrt{\frac{1}{n-1}\sum_{i=1}^{n}\big((X_o)_{ij}-\mu_j\big)^2}.
$$

The denominator $n-1$ matches the existing `mean_var(..., correction=1)` call. The original centered/unit-variance path explicitly constructs

$$
(Z_o)_{ij}=\frac{(X_o)_{ij}-\mu_j}{\sigma_j},
\qquad
(Z_s)_{ij}=\frac{(X_s)_{ij}-\mu_j}{\sigma_j}.
$$

The columns of $Z_o$ have zero mean and unit sample variance. Centering makes PCA describe variation around the observed mean; variance scaling puts genes on a common scale. This transformation does not imply a normal distribution or provide a doublet probability. Simulated cells use the **same observed** $\mu,\sigma$, so they are embedded relative to the same reference population.

Explicit centering destroys count sparsity: an entry $X_{ij}=0$ becomes $-\mu_j/\sigma_j$, generally nonzero.

## Design

1. In the centered pipeline, apply the existing sparse sample-variance scaling without materializing the mean-subtracted matrix.
2. Pass sparse observed and simulated matrices directly to `PCA(svd_solver="arpack")`.
3. Fit only on observed cells and transform both groups with that fit, preserving the observed mean and scale. sklearn projects sparse simulated counts directly into the low-dimensional space.
4. Retain the dense fallback for the other private PCA solver options. The uncentered TruncatedSVD path remains unchanged.

### Why the `svd_solver == "arpack"` branch enables the optimization

The new branch in `pipeline.pca` is an **input-path dispatch**, not a change of solver. When `svd_solver == "arpack"`, it passes the CSC matrices directly to sklearn PCA instead of calling `.toarray()`. sklearn's ARPACK PCA path supports sparse input and implicit centering; other solver options retain the previous dense conversion. The public Scrublet centered path already explicitly selects `svd_solver="arpack"`, so it reaches this sparse path without a new API argument.

Centering is a property of the **PCA estimator**, not ARPACK itself: `TruncatedSVD(algorithm="arpack")` does not center its input.

### Why the preprocessing branches in `__init__.py` are simplified

The original `if mean_center and normalize_variance` branch calls `zscore` (subtract the mean and divide by the standard deviation); the following `elif mean_center` branch explicitly subtracts the mean. Both materialize mean-subtracted expression matrices **before** PCA. Keeping them would destroy sparsity before the new ARPACK input path can use it.

The patch moves the responsibility for centering into the subsequent PCA fit/transform. The preprocessing block therefore only needs `if normalize_variance: pipeline.normalize_variance(scrub)`. The later `if mean_center` selection between PCA and TruncatedSVD remains in place:

**The reduction branch is pre-existing, not newly added by this patch.** It already follows the preprocessing block in the baseline, so a normal diff does not show it as added code. PCA already centers its input; the patch removes the earlier explicit-centering calls and lets that existing PCA operation supply centering:

```python
# Changed preprocessing block:
if normalize_variance:
    pipeline.normalize_variance(scrub)

# Existing reduction branch, unchanged (logging omitted):
if mean_center:
    pipeline.pca(scrub, n_prin_comps=n_prin_comps, svd_solver="arpack", rng=rng)
else:
    pipeline.truncated_svd(
        scrub, n_prin_comps=n_prin_comps, algorithm="arpack", rng=rng
    )
```

The [complete source](../../src/scanpy/preprocessing/_scrublet/__init__.py#L523-L541) shows both blocks together. No additional `if mean_center` branch or PCA call is introduced.

| `mean_center` | `normalize_variance` | Old preprocessing | New preprocessing | Following reduction / effective behavior |
| --- | --- | --- | --- | --- |
| True | True | Explicit `(X - mu) / sigma` | Sparse `X / sigma` | PCA implicitly subtracts `mu / sigma`; same standardized target |
| True | False | Explicit `X - mu` | Keep `X` | PCA implicitly subtracts `mu`; same centered target |
| False | True | Sparse `X / sigma` | Same sparse `X / sigma` | Uncentered TruncatedSVD; unchanged |
| False | False | Keep `X` | Keep `X` | Uncentered TruncatedSVD; unchanged |

Thus the two removed preprocessing cases do not remove the user's centering option. They avoid explicitly materializing a transformation that PCA already applies. The changes in the two files work together: one preserves sparse input up to PCA, and the other actually uses the sparse-compatible ARPACK path.

Define $D=\operatorname{diag}(1/\sigma_j)$, the sparse scaled matrices $Y_o=X_oD,\;Y_s=X_sD$, and the column vector $a_j=\mu_j/\sigma_j$. Then

$$
Z_o=Y_o-\mathbf{1}_n a^\top,\qquad
Z_s=Y_s-\mathbf{1}_m a^\top.
$$

Division preserves zero entries in $Y$. The mean of $Y_o$ is $a^\top$, so sklearn's existing sparse-input PCA centers it implicitly. Its ARPACK path can operate on matrix products without storing $Z_o$:

$$
Z_o v=Y_o v-\mathbf{1}_n(a^\top v),\qquad
Z_o^\top u=Y_o^\top u-a(\mathbf{1}_n^\top u).
$$

If $V_k\in\mathbb{R}^{p\times k}$ contains the fitted principal directions, simulation projection is

$$
T_s=Z_sV_k=Y_sV_k-\mathbf{1}_m(a^\top V_k).
$$

This projects the sparse input into the small $m\times k$ output before subtracting the projected observed mean. The observed projection uses the same identity. The principal directions and embeddings remain dense; sparsity is preserved in the cells-by-genes inputs. The mathematical target is unchanged, with possible differences in floating-point reduction order.

These are capabilities already provided by [sklearn PCA](https://scikit-learn.org/stable/modules/generated/sklearn.decomposition.PCA.html) and SciPy's [sparse/LinearOperator ARPACK SVD](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.svds.html); this patch changes the input path used to reach them. The original implementation also used ARPACK.

Here $Z_o,Z_s$ denote standardized expression matrices. They are separate from Scrublet's existing `z_scores_ = (doublet_score - threshold) / doublet_error`, which is computed after neighbor scoring and is unchanged.

No new public parameter, compiled extension, private sklearn helper, custom eigensolver or package dependency is introduced. This uses Scanpy's existing sklearn dependency (minimum 1.6).

## Controlled performance comparison

Baseline: [b9628ff](https://github.com/scverse/scanpy/commit/b9628ffdfc3b0cfb0eb80933dc00b4fcfce73ff6). The baseline and candidate differ in exactly two runtime files; the runner verifies all 126 Scanpy Python source files. Filtering, HVGs, simulation, total normalization, RNG, neighbors, scoring and thresholding use Scanpy's implementation in both cases. Standalone Scrublet, its C kernels and Annoy are **not used**.

Each dataset uses seeds 0/1/2, two fresh-process repeats per seed and variant, with alternating AB/BA order: 36 runs / 18 matched pairs. Both variants use the same Python 3.13.16 environment on a Ryzen 7 8845H, with BLAS/OpenMP/Numba and Scanpy neighbor jobs fixed to one. Count-dtype-matched warmups exercise both neighbor backends. Imports, loading, warmup and validation are outside the measured call.

Settings: simulation ratio 2, expected doublet rate 0.1, 30 PCs, centered/unit-variance PCA, `use_approx_neighbors=None`, otherwise matching Scanpy defaults. The small dataset selects sklearn; both PBMC datasets select PyNNDescent. Every pair has identical genes, cell ordering, normalized observed/simulated input hashes, simulated parents, actual backend and PCA/neighbor RNG state transitions.

Times are seconds; RSS is process MiB sampled every 5 ms. Each cell below is the median of six runs per variant. "Embedding" includes scaling/centering, PCA fit and both projections.

| Dataset (observed cells) | Embedding: baseline → patch | Full workflow: baseline → patch | Peak RSS MiB: baseline → patch |
| --- | ---: | ---: | ---: |
| J293t-dm | 0.211 → 0.082 (2.58×) | 0.370 → 0.240 (1.54×) | 705.5 → 555.1 |
| pbmc-1A-dm | 0.844 → 0.139 (6.08×) | 2.158 → 1.489 (1.45×) | 983.8 → 621.7 |
| pbmc-ch | 1.492 → 0.223 (6.69×) | 14.099 → 12.625 (1.12×) | 1408.3 → 1078.7 |

Cell counts are 500, 3,298 and 15,272 respectively. The unchanged neighbor/scoring stage still takes approximately 12 seconds on the largest input. The embedding speedup must not be presented as an end-to-end speedup.

## Numerical and experimental-label checks

All 18 matched pairs have identical assessable automatic classifications and thresholds. Both PBMC datasets also have bitwise-identical observed/simulated scores and neighbor indices across every tested seed and repeat.

For J293t-dm, seed 0 changes 2/500 observed scores, seed 1 changes 1/500, seed 2 changes none; maximum absolute score change is 0.0090144. Neighbor-set overlap is at least 99.99375%. Changed neighbor choices have at most 1.46e-13 distance difference on the baseline manifold, consistent with floating-point changes in distance ties. Classification is unchanged. The largest AUROC/AP changes are +0.000129965/+0.000002147; no ranking decrease was observed.

Accuracy relative to the published labels is unchanged: mean 92.07%, 96.44%, 86.19%. Recall is likewise unchanged: 11.11%, 2.50%, 35.51%. These figures also expose the original thresholding limitations; they do not establish universal biological validity or improved detection accuracy. Seeds/repeats are not independent biological replicates.

Public inputs are genotype-demultiplexing / Cell Hashing cohorts from [Zenodo 4062232](https://zenodo.org/records/4062232). The manifest pins ZIP member checksums and label alignment. Labels are only used after fitting/scoring; expected rate and parameters were not tuned to labels.

## Validation and reproduction

- `tests/test_scrublet.py`: **34 passed**.
- New dense-reference/no-`.toarray()` tests cover float32/float64, variance scaling on/off and modern/legacy RNG interfaces.
- ASV embedding benchmark setup, execution and output-shape smoke check passed.
- Ruff and `git diff --check` passed. Full repository / cross-platform CI remains for upstream CI.

[Detailed report and reproduction commands](https://github.com/sleepinlava/scanpy/blob/perf/scrublet-sparse-pca/benchmarks/scrublet_validation/report_zh.md), [per-run records, controls and differences](https://github.com/sleepinlava/scanpy/blob/perf/scrublet-sparse-pca/benchmarks/scrublet_validation/results.json), [benchmark runner](https://github.com/sleepinlava/scanpy/blob/perf/scrublet-sparse-pca/benchmarks/scrublet_validation/compare.py), and [pinned environment](https://github.com/sleepinlava/scanpy/blob/perf/scrublet-sparse-pca/benchmarks/scrublet_validation/requirements.txt).

The supplied ASV benchmark isolates PCA fit/projection; existing full-workflow Scrublet benchmarks continue to cover the public operation.

## Reproduce from this Scanpy branch

All source, tests, validation scripts, dataset metadata and reports are in this Scanpy branch. No checkout or installation of the standalone Scrublet repository is needed. The public data are from Xi and Li's [doublet-detection benchmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC7897250/), [Zenodo 4062232](https://zenodo.org/records/4062232), under CC-BY-4.0; the dataset registry pins the source checksums.

Run from the root of this Scanpy checkout. Python 3.13 is required by the pinned Scanpy revision; converting the hash-verified RDS files additionally requires Rscript with the Matrix package. Large inputs and result arrays are stored under the already-ignored `benchmarks/data/` directory.

```bash
git clone --depth 1 https://github.com/scverse/scanpy.git /tmp/scanpy-baseline
git -C /tmp/scanpy-baseline fetch --depth 1 origin b9628ffdfc3b0cfb0eb80933dc00b4fcfce73ff6
git -C /tmp/scanpy-baseline checkout --detach FETCH_HEAD

python3.13 -m venv /tmp/scanpy-env
SETUPTOOLS_SCM_PRETEND_VERSION=1.14.0.dev0 /tmp/scanpy-env/bin/python -m pip install \
  -r benchmarks/scrublet_validation/requirements.txt -e '.[scrublet]'
/tmp/scanpy-env/bin/python benchmarks/scrublet_validation/prepare_data.py \
  --cache-dir benchmarks/data/scrublet
/tmp/scanpy-env/bin/python benchmarks/scrublet_validation/compare.py \
  --baseline /tmp/scanpy-baseline --candidate "$PWD" \
  --data-dir benchmarks/data/scrublet \
  --output benchmarks/data/scrublet_reproduction --seeds 0 1 2 --repeats 2
```

The historical 36-run measurements in `results.json` are preserved. Their original runner hash records the program used at measurement time. The runner was relocated here and split into instrumentation/measurement helpers to meet Scanpy's style and complexity checks; this migration is recorded separately rather than changing the historical timings or provenance. The two runtime implementation files still match the hashes from the controlled experiment.
