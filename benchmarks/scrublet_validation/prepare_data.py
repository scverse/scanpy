"""Prepare hash-verified experimental benchmark data without changing labels.

python benchmarks/scrublet_validation/prepare_data.py --cache-dir benchmarks/data/scrublet
Requires Rscript with Matrix for conversion; analysis itself remains Python/C.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shutil
import struct
import subprocess
import tempfile
import urllib.request
import zipfile
import zlib
from pathlib import Path

import numpy as np
from scipy import sparse


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def download_member(registry, entry):
    start, stop = entry["range"]
    request = urllib.request.Request(
        registry["archive_url"] + "?subset=" + Path(entry["member"]).stem,
        headers={"Range": f"bytes={start}-{stop}"},
    )
    with urllib.request.urlopen(request, timeout=120) as response:
        expected = f"bytes {start}-{stop}/"
        if response.status != 206 or not response.headers.get(
            "Content-Range", ""
        ).startswith(expected):
            msg = "server did not honor the byte range; use --archive with the full ZIP"
            raise RuntimeError(msg)
        part = response.read(stop - start + 2)
    if len(part) != stop - start + 1 or part[:4] != b"PK\x03\x04":
        msg = "invalid ZIP member range"
        raise ValueError(msg)
    fields = struct.unpack("<4s5H3I2H", part[:30])
    flags, method, name_size, extra_size = fields[2], fields[3], fields[-2], fields[-1]
    name = part[30 : 30 + name_size].decode("utf8")
    if flags & 1 or method != 8 or name != entry["member"]:
        msg = "unexpected ZIP member metadata"
        raise ValueError(msg)
    offset = 30 + name_size + extra_size
    data = zlib.decompress(part[offset : offset + entry["compressed_size"]], -15)
    if len(data) != entry["size"] or zlib.crc32(data) != entry["crc32"]:
        msg = "ZIP member length/CRC verification failed"
        raise ValueError(msg)
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache-dir", type=Path, default=Path("benchmarks/data/scrublet")
    )
    parser.add_argument(
        "--rds-dir", type=Path, help="reuse previously downloaded RDS files"
    )
    parser.add_argument(
        "--archive", type=Path, help="use a downloaded full real_datasets.zip"
    )
    registry = json.loads(Path(__file__).with_name("datasets.json").read_text())
    parser.add_argument(
        "--datasets",
        nargs="+",
        choices=list(registry["datasets"]),
        default=list(registry["datasets"]),
    )
    args = parser.parse_args()
    if args.archive:
        digest = hashlib.md5()
        with args.archive.open("rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(block)
        if digest.hexdigest() != registry["archive_md5"]:
            msg = "archive MD5 differs from the published Zenodo checksum"
            raise ValueError(msg)
    for name in args.datasets:
        entry = registry["datasets"][name]
        target = args.cache_dir / name
        target.mkdir(parents=True, exist_ok=True)
        rds = target / "raw.rds"
        if not rds.exists():
            if args.rds_dir:
                shutil.copyfile(args.rds_dir / (name + ".rds"), rds)
            elif args.archive:
                with zipfile.ZipFile(args.archive) as archive:
                    rds.write_bytes(archive.read(entry["member"]))
            else:
                rds.write_bytes(download_member(registry, entry))
        if sha256(rds) != entry["sha256"]:
            raise ValueError("RDS checksum mismatch: " + name)
        with tempfile.TemporaryDirectory(
            dir=target, prefix="convert-"
        ) as temporary_directory:
            subprocess.run(
                [
                    "Rscript",
                    str(Path(__file__).with_name("export_rds.R")),
                    str(rds.resolve()),
                    str(Path(temporary_directory).resolve()),
                ],
                check=True,
            )
            directory = Path(temporary_directory)
            shape = tuple(map(int, (directory / "shape.tsv").read_text().split()))
            matrix = sparse.csr_matrix(  # noqa: TID251
                (
                    np.fromfile(directory / "data.bin", dtype="<f8"),
                    np.fromfile(directory / "indices.bin", dtype="<i4"),
                    np.fromfile(directory / "indptr.bin", dtype="<i4"),
                ),
                shape=shape,
            )
            matrix.check_format(full_check=True)
            if shape != (entry["cells"], entry["genes"]):
                msg = "dataset dimensions differ from the pinned registry"
                raise ValueError(msg)
            if (
                not np.isfinite(matrix.data).all()
                or (matrix.data < 0).any()
                or not np.equal(matrix.data, np.floor(matrix.data)).all()
                or (np.asarray(matrix.sum(axis=1)).ravel() <= 0).any()
            ):
                msg = "input must contain nonnegative integer counts and nonempty cells"
                raise ValueError(msg)
            rows = list(
                csv.DictReader((directory / "labels.tsv").open(), delimiter="\t")
            )
            if (
                len(rows) != shape[0]
                or len({row["cell_id"] for row in rows}) != shape[0]
            ):
                msg = "labels/cell identifiers do not align"
                raise ValueError(msg)
            sparse.save_npz(target / "counts.npz", matrix)
            shutil.copyfile(directory / "labels.tsv", target / "labels.tsv")
        positives = sum(row["label"] == "doublet" for row in rows)
        manifest = dict(
            dataset=name,
            record_doi=registry["record_doi"],
            source=entry,
            shape=shape,
            nnz=matrix.nnz,
            doublets=positives,
            label_alignment="original RDS column order; named labels checked when present",
            counts_sha256=sha256(target / "counts.npz"),
            labels_sha256=sha256(target / "labels.tsv"),
        )
        (target / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        print(json.dumps(manifest), flush=True)


if __name__ == "__main__":
    main()
