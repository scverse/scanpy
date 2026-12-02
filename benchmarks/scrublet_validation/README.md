# Scrublet PCA: keep standardization implicit

Upstream pull request: [scverse/scanpy#4581](https://github.com/scverse/scanpy/pull/4581).

Scrublet already uses ARPACK for centered PCA, but first builds the mean-subtracted expression matrices and then converts them to dense arrays. This patch keeps the same PCA calculation while avoiding those intermediates.

**The practical change is to keep sparse `X / sigma` when scaling is enabled, or keep `X` otherwise, and account for the mean during PCA products and projection.** We no longer need to store the full `(X - mu) / sigma` matrix. That reduces memory use and avoids doing dense work on the many zero entries in these inputs.

## Performance at a glance

On three experimentally annotated datasets, the modified embedding stage was **2.58–6.69× faster**, with **21–37% lower peak process RSS**. The full workflow was **1.12–1.54× faster**; the largest dataset still spends most of its time in the unchanged neighbor search.

Values below are baseline → patch. Times are seconds, RSS is MiB, and each value is the median of six fresh-process measurements per variant.

  | Dataset (observed cells) | Scaling + PCA | Full workflow   | Peak RSS        |
  | ------------------------ | ------------: | --------------: | --------------: |
  | J293t-dm (500)           | 0.211 → 0.082 |   0.370 → 0.240 |   705.5 → 555.1 |
  | pbmc-1A-dm (3,298)       | 0.844 → 0.139 |   2.158 → 1.489 |   983.8 → 621.7 |
  | pbmc-ch (15,272)         | 1.492 → 0.223 | 14.099 → 12.625 | 1408.3 → 1078.7 |

These are warm-workflow measurements on one machine, excluding imports, loading and warmup. The embedding speedup is not an end-to-end speedup.

## What changes in the implementation

- **`__init__.py`: preserve sparse input before PCA.** Replace the explicit `zscore` / `mean_center` preprocessing branches with optional sparse variance scaling. The later `if mean_center` branch selecting PCA or TruncatedSVD **already exists and stays unchanged**.
- **`pipeline.py`: use the existing sparse-compatible solver path.** For `svd_solver == "arpack"`, pass the sparse matrices directly to sklearn PCA. Other private solver options retain the previous dense conversion.

This is an input-path change, not a new solver or an ARPACK reimplementation. Centering is supplied by the PCA estimator; `TruncatedSVD(algorithm="arpack")` remains uncentered. Keeping the old explicit-centering calls would destroy sparsity before PCA could use it.

<details>
<summary>Behavior of all four parameter combinations</summary>

  | `mean_center` | `normalize_variance` | Input passed to reduction | Effective behavior                    |
  | ------------- | -------------------- | ------------------------- | ------------------------------------- |
  | True          | True                 | Sparse `X / sigma`        | PCA implicitly subtracts `mu / sigma` |
  | True          | False                | Sparse `X`                | PCA implicitly subtracts `mu`         |
  | False         | True                 | Sparse `X / sigma`        | Uncentered TruncatedSVD, unchanged    |
  | False         | False                | Sparse `X`                | Uncentered TruncatedSVD, unchanged    |

The [complete source](../../src/scanpy/preprocessing/_scrublet/__init__.py#L523-L541) shows the changed preprocessing and the pre-existing reduction branch together. No additional `if mean_center` branch or PCA call is introduced.

</details>

## Why the calculation is equivalent

### 1. Define the observed reference statistics

Let $X_o\in\mathbb{R}^{n\times p}$ and $X_s\in\mathbb{R}^{m\times p}$ be the observed and simulated matrices after Scanpy’s existing preprocessing. Rows are cells; columns are the same selected genes.

For each positive-variance gene, use **observed cells only**, including zeros, to calculate

$$
\mu_j=\frac{1}{n}\sum_{i=1}^{n}(X_o)_{ij},
\qquad
\sigma_j^2=\frac{1}{n-1}\sum_{i=1}^{n}\big((X_o)_{ij}-\mu_j\big)^2.
$$

The sample-variance denominator matches `mean_var(..., correction=1)`. Simulated cells use the same observed mean and scale.

### 2. Separate scaling from centering

Write $D=\operatorname{diag}(1/\sigma_1,\ldots,1/\sigma_p)$, with $\mu$ a column vector. The original standardization is

$$
Z_o=(X_o-\mathbf{1}_n\mu^\top)D,
\qquad
Z_s=(X_s-\mathbf{1}_m\mu^\top)D.
$$

Now define $Y_o=X_oD$, $Y_s=X_sD$ and $a=D\mu$. Distributing the multiplication gives

$$
\begin{aligned}
Z_o
&=X_oD-\mathbf{1}_n\mu^\top D\\
&=Y_o-\mathbf{1}_n a^\top,\\
Z_s
&=Y_s-\mathbf{1}_m a^\top.
\end{aligned}
$$

The distinction matters for sparse inputs. Scaling preserves a zero entry, while explicit centering turns it into $-\mu_j/\sigma_j$, usually nonzero. We keep sparse $Y$ and the small vector $a$ instead of storing dense $Z$.

### 3. Apply the correction only when needed

For vectors $v\in\mathbb{R}^p$ and $u\in\mathbb{R}^n$,

$$
\begin{aligned}
Z_o v &= Y_o v-\mathbf{1}_n(a^\top v),\\
Z_o^\top u &= Y_o^\top u-a(\mathbf{1}_n^\top u).
\end{aligned}
$$

These products are enough for the existing implicit-centering ARPACK PCA path. The full standardized matrix need not be materialized.

If $V_k\in\mathbb{R}^{p\times k}$ contains the principal directions fitted on observed cells, simulation projection is

$$
T_s=Z_sV_k=Y_sV_k-\mathbf{1}_m(a^\top V_k).
$$

This first projects sparse counts into the smaller $m\times k$ output, then subtracts the projected observed mean. Observed projection uses the same identity. With variance scaling disabled, take $D=I$ and $a=\mu$.

Simply splitting the formula and then constructing dense $Z$ would not provide this benefit. The saving comes from leaving centering implicit throughout fitting and projection. The mathematical target is unchanged; floating-point reduction order can differ.

The principal directions and embeddings remain dense. This reuses [sklearn PCA](https://scikit-learn.org/stable/modules/generated/sklearn.decomposition.PCA.html) and SciPy’s [sparse/LinearOperator ARPACK SVD](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.svds.html), with no new dependency, custom eigensolver or compiled extension.

The expression matrices $Z_o,Z_s$ are separate from Scrublet’s later `z_scores_ = (doublet_score - threshold) / doublet_error`. The latter is unchanged.

## Controlled comparison and numerical checks

Baseline: [Scanpy b9628ff](https://github.com/scverse/scanpy/commit/b9628ffdfc3b0cfb0eb80933dc00b4fcfce73ff6). The runner verifies all 126 Scanpy Python source files; only the two runtime files above differ. Filtering, HVGs, simulation, total normalization, RNG, neighbors, scoring and thresholding use Scanpy’s implementation in both variants. Standalone Scrublet and Annoy are not used.

Each dataset uses seeds 0/1/2, two fresh-process repeats per seed and variant, and alternating AB/BA order: **36 runs, 18 matched pairs**. Both variants use Python 3.13.16 on a Ryzen 7 8845H, with BLAS/OpenMP/Numba and Scanpy neighbor jobs fixed to one. Count-dtype-matched warmups exercise both neighbor backends. Settings are simulation ratio 2, expected doublet rate 0.1, 30 PCs and `use_approx_neighbors=None`, otherwise matching Scanpy defaults.

Every pair has identical selected genes, cell ordering, normalized observed/simulated input hashes, simulated parents, actual backend and PCA/neighbor RNG state transitions. RSS is sampled every 5 ms, so very brief peaks may be missed.

- **All 18 matched pairs have identical assessable automatic classifications and thresholds.**
- Both PBMC datasets also have bitwise-identical observed/simulated scores and neighbor indices across every tested seed and repeat.
- For J293t-dm, seed 0 changes 2/500 observed scores, seed 1 changes 1/500 and seed 2 changes none. Maximum score difference is 0.0090144; classification is unchanged. Changed neighbor choices differ in baseline distance by at most 1.46e-13, consistent with floating-point changes in distance ties.
- The largest AUROC/AP changes are +0.000129965/+0.000002147; no ranking decrease was observed.

This checks implementation equivalence on the selected inputs, not improved biological detection. Accuracy and recall against the experimental labels are unchanged. Existing threshold limitations remain, including 2.5% recall on pbmc-1A-dm under this protocol. Seeds and timing repeats are not independent biological replicates.

Public inputs are genotype-demultiplexing / Cell Hashing cohorts from Xi and Li’s [doublet-detection benchmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC7897250/), [Zenodo 4062232](https://zenodo.org/records/4062232), under CC-BY-4.0. The registry pins source checksums and label alignment. Labels are only used after fitting/scoring; parameters were not tuned to them.

## Validation and review

- [x] Tests included: **34 Scrublet tests passed**.
- [x] Dense-reference/no-`.toarray()` tests cover float32/float64, variance scaling on/off and modern/legacy RNG interfaces.
- [x] ASV embedding benchmark setup, execution and output-shape smoke check passed.
- [x] Ruff, complexity checks and `git diff --check` passed.
- [x] Performance release note included: [4581.perf.md](../../docs/release-notes/4581.perf.md).
- [x] AI assistance disclosed: GPT-6.1-Sol via Codex, as identified by the author.
- [x] Human author review: the author confirms reading and understanding the implementation and has requested submission.

Automated tests and benchmarks were executed by Codex. Full-repository and cross-platform checks remain for upstream CI.

[Detailed report](report_zh.md) · [Per-run results and controls](results.json) · [Benchmark runner](compare.py) · [Pinned environment](requirements.txt)

## Reproduce from this Scanpy branch

All source, tests, validation scripts, dataset metadata and reports are in this Scanpy branch. No checkout or installation of the standalone Scrublet repository is needed. Python 3.13 is required by the pinned Scanpy revision; converting the hash-verified RDS files additionally requires Rscript with the Matrix package. Large inputs and result arrays are stored under the already-ignored `benchmarks/data/` directory.

Run from the root of this Scanpy checkout:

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

The historical 36-run measurements in `results.json` are preserved. Their original runner hash records the program used at measurement time. The runner was relocated here and split into instrumentation/measurement helpers to meet Scanpy’s style and complexity checks; this migration is recorded separately rather than changing the historical timings or provenance. The two runtime implementation files still match the hashes from the controlled experiment.
