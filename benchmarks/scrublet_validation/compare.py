"""Compare two Scanpy checkouts differing only in the sparse PCA implementation.

Run with a Python environment containing Scanpy and its dependencies::

    python benchmarks/scrublet_validation/compare.py --baseline /tmp/scanpy-baseline \
        --candidate /tmp/scanpy-candidate --data-dir /tmp/bio-data --output /tmp/comparison

All filtering, HVGs, simulation, random streams, neighbor algorithms, scoring,
thresholding, dependencies and thread budgets remain Scanpy's own implementation.
Only two runtime files may differ; the runner verifies every Scanpy Python file.
"""

from __future__ import annotations

import argparse
import csv
import gc
import hashlib
import importlib.metadata
import json
import os
import platform
import statistics
import subprocess
import sys
import threading
import time
import warnings
from pathlib import Path

import numpy as np
from scipy import sparse


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rss_mib():
    return next(
        float(line.split()[1]) / 1024
        for line in Path("/proc/self/status").read_text().splitlines()
        if line.startswith("VmRSS:")
    )


def matrix_digest(matrix):
    matrix = matrix.tocsr(copy=True)
    matrix.sum_duplicates()
    matrix.sort_indices()
    digest = hashlib.sha256()
    for array, dtype in [
        (matrix.shape, "<i8"),
        (matrix.indptr, "<i8"),
        (matrix.indices, "<i8"),
        (matrix.data, "<f8"),
    ]:
        digest.update(np.asarray(array, dtype=dtype).tobytes())
    return digest.hexdigest()


def state_digest(rng):
    return hashlib.sha256(
        json.dumps(rng.bit_generator.state, sort_keys=True).encode()
    ).hexdigest()


def check_sources(baseline, candidate):
    sources = []
    for source in [baseline, candidate]:
        root = source / "src/scanpy"
        sources.append({
            str(p.relative_to(root)): sha256(p) for p in root.rglob("*.py")
        })
    if sources[0].keys() != sources[1].keys():
        msg = "Scanpy source file lists differ"
        raise ValueError(msg)
    changed = {p for p in sources[0] if sources[0][p] != sources[1][p]}
    allowed = {
        "preprocessing/_scrublet/__init__.py",
        "preprocessing/_scrublet/pipeline.py",
    }
    if changed != allowed:
        raise ValueError("Unexpected runtime changes: " + repr(changed))
    return dict(
        python_files_checked=len(sources[0]),
        changed_files=sorted(changed),
        hashes={
            v: {p: s[p] for p in sorted(changed)}
            for v, s in zip(["baseline", "candidate"], sources, strict=True)
        },
    )


def instrument_pipeline(core, pipeline, scrublet_module, neighbors_class):
    captured, timings = {}, {}
    phase = ["preprocessing"]
    phase_peaks = {}
    embedding_begin = [None]
    originals = dict(
        set_manifold=core.Scrublet.set_manifold,
        neighbors=core._get_indices_distances_from_sparse_matrix,
        pca=pipeline.pca,
        preprocess=scrublet_module._preprocess_and_simulate,
        transformer=neighbors_class._handle_transformer,
        score=core.Scrublet.calculate_doublet_scores,
    )

    def set_manifold(self, obs, sim):
        originals["set_manifold"](self, obs, sim)
        captured.update(manifold_obs=obs, manifold_sim=sim)

    def get_neighbors(*args, **kwargs):
        result = originals["neighbors"](*args, **kwargs)
        captured["neighbors"] = result[0]
        return result

    def preprocess(*args, **kwargs):
        result = originals["preprocess"](*args, **kwargs)
        captured["preprocessed"] = result
        return result

    def transformer(*args, **kwargs):
        result = originals["transformer"](*args, **kwargs)
        captured["neighbor_backend"] = (
            type(result[1]).__module__ + "." + type(result[1]).__name__
        )
        return result

    def start_embedding(function):
        def wrapped(*args, **kwargs):
            if embedding_begin[0] is None:
                embedding_begin[0] = time.perf_counter()
                phase[0] = "embedding"
                phase_peaks["embedding"] = rss_mib()
            return function(*args, **kwargs)

        return wrapped

    def pca(*args, **kwargs):
        captured["rng_before_pca"] = state_digest(kwargs["rng"])
        start = time.perf_counter()
        originals["pca"](*args, **kwargs)
        end = time.perf_counter()
        timings["pca_seconds"] = end - start
        timings["embedding_seconds"] = end - embedding_begin[0]
        captured["rng_after_pca"] = state_digest(kwargs["rng"])
        phase_peaks["embedding"] = max(phase_peaks.get("embedding", 0), rss_mib())
        phase[0] = "neighbors_and_scoring"

    def score(self, *args, **kwargs):
        captured["rng_before_neighbors"] = state_digest(self._rng)
        start = time.perf_counter()
        result = originals["score"](self, *args, **kwargs)
        timings["neighbors_and_scoring_seconds"] = time.perf_counter() - start
        captured.update(
            errors=self.doublet_errors_obs_, sim_errors=self.doublet_errors_sim_
        )
        captured["rng_after_neighbors"] = state_digest(self._rng)
        phase_peaks["neighbors_and_scoring"] = max(
            phase_peaks.get("neighbors_and_scoring", 0), rss_mib()
        )
        phase[0] = "threshold_and_output"
        return result

    core.Scrublet.set_manifold = set_manifold
    core.Scrublet.calculate_doublet_scores = score
    core._get_indices_distances_from_sparse_matrix = get_neighbors
    scrublet_module._preprocess_and_simulate = preprocess
    neighbors_class._handle_transformer = transformer
    for name in ["zscore", "mean_center", "normalize_variance"]:
        setattr(pipeline, name, start_embedding(getattr(pipeline, name)))
    pipeline.pca = pca

    return captured, timings, phase, phase_peaks, embedding_begin


def measure_call(run, job, counts, instrumentation):
    from threadpoolctl import threadpool_info, threadpool_limits

    captured, timings, phase, phase_peaks, embedding_begin = instrumentation
    warm_x = sparse.csr_matrix(np.random.default_rng(42).poisson(1, (100, 300))).astype(  # noqa: TID251
        counts.dtype
    )

    with threadpool_limits(limits=1), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        warm_seconds = 0.0
        if job["warm"]:
            start = time.perf_counter()
            run(warm_x, 999, warm=True)
            run(warm_x, 999)
            warm_seconds = time.perf_counter() - start
        del warm_x
        captured.clear()
        timings.clear()
        phase_peaks.clear()
        phase[0] = "preprocessing"
        embedding_begin[0] = None
        gc.collect()
        rss_start = rss_mib()
        peak = [rss_start]
        stop = threading.Event()

        def monitor():
            while not stop.wait(0.005):
                value = rss_mib()
                peak[0] = max(peak[0], value)
                phase_peaks[phase[0]] = max(phase_peaks.get(phase[0], 0), value)

        monitor_thread = threading.Thread(target=monitor)
        monitor_thread.start()
        start = time.perf_counter()
        try:
            model = run(counts, job["seed"])
            elapsed = time.perf_counter() - start
            peak[0] = max(peak[0], rss_mib())
        finally:
            stop.set()
            monitor_thread.join()
        thread_pools = [
            {
                key: pool.get(key)
                for key in ["internal_api", "prefix", "num_threads", "version"]
            }
            for pool in threadpool_info()
        ]

    return model, elapsed, peak[0], rss_start, warm_seconds, thread_pools, list(caught)


def worker(job):
    from sklearn.metrics import average_precision_score, roc_auc_score

    directory = Path(job["data_dir"]) / job["dataset"]
    manifest = json.loads((directory / "manifest.json").read_text())
    for filename, key in [
        ("counts.npz", "counts_sha256"),
        ("labels.tsv", "labels_sha256"),
    ]:
        if sha256(directory / filename) != manifest[key]:
            msg = "Dataset checksum mismatch"
            raise ValueError(msg)
    counts = sparse.load_npz(directory / "counts.npz")
    from anndata import AnnData

    import scanpy as sc
    import scanpy.preprocessing._scrublet as scrublet_module
    from scanpy.neighbors import Neighbors
    from scanpy.preprocessing._scrublet import core, pipeline

    sc.settings.verbosity = 0
    sc.settings.n_jobs = 1
    if not Path(sc.__file__).resolve().is_relative_to(Path(job["source"]) / "src"):
        msg = "Wrong Scanpy checkout imported"
        raise ValueError(msg)
    instrumentation = instrument_pipeline(core, pipeline, scrublet_module, Neighbors)
    captured, timings, _phase, phase_peaks, _ = instrumentation

    def run(x, seed, *, warm=False):
        # Same public Scanpy call in both variants, including RNG and backend.
        adata = AnnData(x.copy())
        sc.pp.scrublet(
            adata,
            rng=seed,
            expected_doublet_rate=0.1,
            sim_doublet_ratio=2,
            n_prin_comps=30,
            verbose=False,
            use_approx_neighbors=True if warm else job["approx"],
        )
        return adata

    model, elapsed, peak_mib, rss_start, warm_seconds, thread_pools, caught = (
        measure_call(run, job, counts, instrumentation)
    )
    scores = model.obs["doublet_score"].to_numpy()
    calls_present = "predicted_doublet" in model.obs
    predictions = (
        model.obs["predicted_doublet"].fillna(value=False).to_numpy(dtype=bool)
        if calls_present
        else np.empty(0, bool)
    )
    sim_scores = model.uns["scrublet"]["doublet_scores_sim"]
    parents = model.uns["scrublet"]["doublet_parents"]
    threshold = model.uns["scrublet"].get("threshold")
    cell_ids = np.flatnonzero(np.isfinite(scores))
    pre_obs, pre_sim = captured.pop("preprocessed")

    # Labels enter only after scoring and timing.
    rows = list(csv.DictReader((directory / "labels.tsv").open(), delimiter="\t"))
    labels = np.array([row["label"] == "doublet" for row in rows])
    valid = np.isfinite(scores)
    record = dict(
        **job,
        seconds=elapsed,
        warmup_seconds=warm_seconds,
        peak_rss_mib=peak_mib,
        starting_rss_mib=rss_start,
        incremental_rss_mib=peak_mib - rss_start,
        auroc=roc_auc_score(labels[valid], scores[valid]),
        average_precision=average_precision_score(labels[valid], scores[valid]),
        predicted_doublets=int(np.sum(predictions)) if calls_present else None,
        threshold=float(threshold) if threshold is not None else None,
        backend=captured.pop("neighbor_backend"),
        valid_cells=len(cell_ids),
        calls_present=calls_present,
        selected_genes=pre_obs.n_vars,
        observed_input_sha256=matrix_digest(pre_obs.X),
        simulated_input_sha256=matrix_digest(pre_sim.X),
        phase_peak_rss_mib=phase_peaks,
        rng_states={
            k: captured.pop(k)
            for k in [
                "rng_before_pca",
                "rng_after_pca",
                "rng_before_neighbors",
                "rng_after_neighbors",
            ]
        },
        thread_pools=thread_pools,
        warnings=sorted({str(w.message) for w in caught}),
        **timings,
    )
    output = Path(job["output"])
    np.savez_compressed(
        output.with_suffix(".npz"),
        scores=scores,
        sim_scores=sim_scores,
        predictions=predictions,
        parents=parents,
        genes=pre_obs.var_names.to_numpy(dtype=str),
        observed_cell_names=pre_obs.obs_names.to_numpy(dtype=str),
        **captured,
    )
    output.write_text(json.dumps(record, indent=2) + "\n")
    print(
        json.dumps({
            k: record[k]
            for k in [
                "variant",
                "dataset",
                "seed",
                "warm",
                "approx",
                "seconds",
                "peak_rss_mib",
                "auroc",
                "average_precision",
            ]
        }),
        flush=True,
    )


def summarize(output):
    records = [json.loads(p.read_text()) for p in sorted(output.glob("run-*.json"))]
    summaries = []
    for dataset in sorted({r["dataset"] for r in records}):
        for variant in sorted({r["variant"] for r in records}):
            group = [
                r
                for r in records
                if r["dataset"] == dataset
                and r["variant"] == variant
                and r["warm"]
                and r["approx"] is None
            ]
            if not group:
                continue
            summaries.append(
                dict(
                    dataset=dataset,
                    variant=variant,
                    runs=len(group),
                    **{
                        key: statistics.median(r[key] for r in group)
                        for key in [
                            "seconds",
                            "peak_rss_mib",
                            "incremental_rss_mib",
                            "embedding_seconds",
                            "pca_seconds",
                            "neighbors_and_scoring_seconds",
                            "auroc",
                            "average_precision",
                        ]
                    },
                )
            )
    paired = []
    for old in records:
        if old["variant"] != "scanpy-baseline":
            continue
        matches = [
            r
            for r in records
            if r["variant"] == "scanpy-candidate"
            and all(
                r[k] == old[k] for k in ["dataset", "seed", "repeat", "warm", "approx"]
            )
        ]
        if not matches:
            continue
        new = matches[0]
        a = np.load(Path(old["output"]).with_suffix(".npz"))
        b = np.load(Path(new["output"]).with_suffix(".npz"))
        comparison = {
            key + "_identical": bool(np.array_equal(a[key], b[key]))
            for key in [
                "scores",
                "sim_scores",
                "errors",
                "sim_errors",
                "predictions",
                "parents",
                "neighbors",
                "genes",
                "observed_cell_names",
            ]
        }
        controls = {
            key + "_identical": old[key] == new[key]
            for key in [
                "observed_input_sha256",
                "simulated_input_sha256",
                "backend",
                "rng_states",
            ]
        }
        if (
            not all(controls.values())
            or not comparison["genes_identical"]
            or not comparison["parents_identical"]
        ):
            msg = "Controlled comparison failed: inputs, RNG or backend changed"
            raise ValueError(msg)
        for key in ["scores", "sim_scores", "manifold_obs", "manifold_sim"]:
            comparison[key + "_max_abs_error"] = float(
                np.nanmax(np.abs(a[key] - b[key]))
            )
        comparison["changed_observed_scores"] = int(np.sum(a["scores"] != b["scores"]))
        comparison["changed_calls"] = int(np.sum(a["predictions"] != b["predictions"]))
        comparison["auroc_delta"] = new["auroc"] - old["auroc"]
        comparison["average_precision_delta"] = (
            new["average_precision"] - old["average_precision"]
        )
        manifold = np.concatenate([a["manifold_obs"], a["manifold_sim"]])
        overlaps, gaps = [], []
        for i, (old_neighbors, new_neighbors) in enumerate(
            zip(a["neighbors"], b["neighbors"], strict=True)
        ):
            left, right = set(old_neighbors), set(new_neighbors)
            overlaps.append(len(left & right) / len(left))
            if left != right:
                da = np.sort(
                    np.linalg.norm(manifold[list(left - right)] - manifold[i], axis=1)
                )
                db = np.sort(
                    np.linalg.norm(manifold[list(right - left)] - manifold[i], axis=1)
                )
                gaps.append(float(np.max(np.abs(da - db))))
        comparison["neighbor_set_overlap"] = float(np.mean(overlaps))
        comparison["maximum_changed_neighbor_distance_gap"] = max(gaps, default=0.0)
        paired.append(
            dict(
                dataset=old["dataset"],
                seed=old["seed"],
                repeat=old["repeat"],
                warm=old["warm"],
                approx=old["approx"],
                speedup=old["seconds"] / new["seconds"],
                embedding_speedup=old["embedding_seconds"] / new["embedding_seconds"],
                pca_speedup=old["pca_seconds"] / new["pca_seconds"],
                rss_reduction=1 - new["peak_rss_mib"] / old["peak_rss_mib"],
                threshold_identical=old["threshold"] == new["threshold"],
                **controls,
                **comparison,
            )
        )
    environment = dict(
        python=sys.version,
        platform=platform.platform(),
        packages={
            p: importlib.metadata.version(p)
            for p in [
                "scanpy",
                "numpy",
                "scipy",
                "scikit-learn",
                "numba",
                "pynndescent",
                "anndata",
            ]
        },
    )
    result = dict(
        environment=environment,
        summary=summaries,
        paired_comparisons=paired,
        runs=records,
    )
    (output / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(summaries, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker")
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--candidate", type=Path)
    parser.add_argument("--data-dir", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument(
        "--datasets", nargs="+", default=["J293t-dm", "pbmc-1A-dm", "pbmc-ch"]
    )
    parser.add_argument("--seeds", nargs="+", type=int, default=[0, 1, 2])
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument("--cold", action="store_true")
    parser.add_argument("--exact", action="store_true")
    args = parser.parse_args()
    if args.worker:
        worker(json.loads(args.worker))
        return
    args.output.mkdir(parents=True, exist_ok=True)
    audit = check_sources(args.baseline, args.candidate)
    protocol = dict(
        baseline_commit=subprocess.check_output(
            ["git", "-C", str(args.baseline), "rev-parse", "HEAD"], text=True
        ).strip(),
        candidate_base_commit=subprocess.check_output(
            ["git", "-C", str(args.candidate), "rev-parse", "HEAD"], text=True
        ).strip(),
        source_audit=audit,
        runner_sha256=sha256(__file__),
        seeds=args.seeds,
        repeats=args.repeats,
        warm=not args.cold,
        approximate=False if args.exact else None,
        threads="BLAS/OMP/Numba=1; Scanpy settings.n_jobs=1 in both variants",
        timing="fresh process, imports/data loading excluded; dtype-matched warmups for both neighbor engines",
        memory="5 ms sampled process VmRSS during measured call; common imports and live counts included",
        order="alternate AB/BA by dataset, seed index and repeat; no concurrent benchmark workers",
        cpu=next(
            line.split(":", 1)[1].strip()
            for line in Path("/proc/cpuinfo").read_text().splitlines()
            if line.startswith("model name")
        ),
        datasets={
            name: json.loads((args.data_dir / name / "manifest.json").read_text())
            for name in args.datasets
        },
    )
    protocol_path = args.output / "protocol.json"
    if protocol_path.exists() and json.loads(protocol_path.read_text()) != protocol:
        msg = "Protocol changed; use a new output directory"
        raise ValueError(msg)
    protocol_path.write_text(json.dumps(protocol, indent=2) + "\n")
    for dataset_index, dataset in enumerate(args.datasets):
        for seed_index, seed in enumerate(args.seeds):
            for repeat in range(args.repeats):
                variants = ["scanpy-baseline", "scanpy-candidate"]
                if (dataset_index + seed_index + repeat) % 2:
                    variants.reverse()
                for variant in variants:
                    source = (
                        args.baseline
                        if variant == "scanpy-baseline"
                        else args.candidate
                    )
                    job = dict(
                        dataset=dataset,
                        seed=seed,
                        repeat=repeat,
                        variant=variant,
                        source=str(source.resolve()),
                        data_dir=str(args.data_dir.resolve()),
                        warm=not args.cold,
                        approx=False if args.exact else None,
                    )
                    suffix = ("cold" if args.cold else "warm") + (
                        "-exact" if args.exact else ""
                    )
                    target = (
                        args.output
                        / f"run-{dataset}-{seed}-{repeat}-{variant}-{suffix}.json"
                    )
                    if target.exists():
                        continue
                    job["output"] = str(target.resolve())
                    env = dict(
                        os.environ,
                        OPENBLAS_NUM_THREADS="1",
                        OMP_NUM_THREADS="1",
                        MKL_NUM_THREADS="1",
                        NUMBA_NUM_THREADS="1",
                        MPLCONFIGDIR="/tmp/scanpy-mpl",
                        NUMBA_CACHE_DIR="/tmp/scanpy-numba",
                        PYTHONHASHSEED="0",
                    )
                    env["PYTHONPATH"] = str(source.resolve() / "src")
                    subprocess.run(
                        [
                            sys.executable,
                            str(Path(__file__).resolve()),
                            "--worker",
                            json.dumps(job),
                        ],
                        env=env,
                        check=True,
                    )
    summarize(args.output)


if __name__ == "__main__":
    main()
