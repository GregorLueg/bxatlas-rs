"""Build every contender's copy of one h5ad and upload it to the bucket.

Writes under `data/<name>/`: one bxatlas experiment per shard size, the
anndata Zarr v3 store at anndata's defaults and a TileDB-SOMA experiment at
tiledbsoma's defaults (`tiledb/write.py`, its own uv env), then mirrors
`data/<name>/` to `<bucket>/<name>/`: `aws s3 sync` for an `s3://` bucket,
`mc mirror` otherwise. Records ingest times, stored bytes and the Zarr
array layout in `data/<name>/prepare.json`.
`--contender` builds only some of them: the Zarr writer loads the whole h5ad
into memory, which caps the data size on a small machine.

Runs in the `python/` project environment:
`uv run --project ../python python prepare.py --h5ad ... --name ...`.
Needs `MC_HOST_bench` set for `mc`, or AWS credentials for `s3://`.
"""

import json
import shutil
import subprocess
import time
from pathlib import Path

import anndata as ad
import click
import zarr
from beartype import beartype

import bxatlas

HERE = Path(__file__).parent
DATA = HERE / "data"
CONTENDERS = ("bxatlas", "zarr", "tiledb")


@beartype
def _dir_bytes(path: Path) -> int:
    """Bytes stored under a directory."""
    return sum(p.stat().st_size for p in path.rglob("*") if p.is_file())


@beartype
def _zarr_layout(path: Path) -> dict[str, dict]:
    """Shape, chunks, shards and codecs of the arrays under X."""
    x = zarr.open_group(path, mode="r")["X"]
    return {
        k: {
            "shape": a.shape,
            "dtype": str(a.dtype),
            "chunks": a.chunks,
            "shards": a.shards,
            "codecs": [str(c) for c in a.metadata.codecs],
        }
        for k, a in x.arrays()
    }


@click.command()
@click.option("--h5ad", type=click.Path(path_type=Path, exists=True), required=True)
@click.option("--name", required=True, help="Data set name, the bucket prefix")
@click.option("--cells-per-shard", type=int, multiple=True, default=[10_000, 50_000])
@click.option(
    "--bucket",
    default="bench/atlas",
    help="mc target alias/bucket, or s3://bucket/prefix for AWS",
)
@click.option(
    "--contender",
    "pick",
    type=click.Choice(CONTENDERS),
    multiple=True,
    default=CONTENDERS,
    help="Build only these; Zarr loads the whole h5ad into memory",
)
@beartype
def main(
    h5ad: Path,
    name: str,
    cells_per_shard: tuple[int, ...],
    bucket: str,
    pick: tuple[str, ...],
) -> None:
    """Build the picked contenders, upload."""
    out = DATA / name
    out.mkdir(parents=True, exist_ok=True)
    report: dict = {"h5ad": str(h5ad), "bxatlas": {}}

    if "bxatlas" in pick:
        for cps in cells_per_shard:
            exp = out / f"bxatlas_{cps}"
            t0 = time.perf_counter()
            bxatlas.ingest_h5ad(h5ad, exp, cells_per_shard=cps)
            report["bxatlas"][str(cps)] = {
                "ingest_s": time.perf_counter() - t0,
                "bytes": _dir_bytes(exp),
            }

    if "zarr" in pick:
        t0 = time.perf_counter()
        adata = ad.read_h5ad(h5ad)
        adata.write_zarr(out / "zarr")
        report["zarr"] = {
            "ingest_s": time.perf_counter() - t0,
            "bytes": _dir_bytes(out / "zarr"),
            "nnz": int(adata.X.nnz),
            "layout": _zarr_layout(out / "zarr"),
        }

    if "tiledb" in pick:
        # from_h5ad refuses to write over an existing experiment.
        shutil.rmtree(out / "tiledb", ignore_errors=True)
        t0 = time.perf_counter()
        subprocess.run(
            [
                "uv",
                "run",
                str(HERE / "tiledb" / "write.py"),
                "--h5ad",
                str(h5ad),
                "--out",
                str(out / "tiledb"),
            ],
            check=True,
        )
        report["tiledb"] = {
            "ingest_s": time.perf_counter() - t0,
            "bytes": _dir_bytes(out / "tiledb"),
        }

    (out / "prepare.json").write_text(json.dumps(report, indent=2))
    if bucket.startswith("s3://"):
        upload = ["aws", "s3", "sync", "--only-show-errors", str(out)]
    else:
        upload = ["mc", "mirror", "--overwrite", "--quiet", str(out)]
    subprocess.run([*upload, f"{bucket}/{name}"], check=True)
    click.echo(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
