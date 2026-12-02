"""Read cells of an anndata Zarr v3 store on S3; one timed run per process.

The user path: anndata's `sparse_dataset` over zarr-python, with obstore (the
same Rust object_store client bxatlas uses) as the zarr store, so the HTTP
stack is matched and the format is what differs. Configured from the same
`AWS_*` environment variables. Prints one JSON line like `bxatlas/read.py`.
"""

import json
import resource
import sys
import time
from pathlib import Path

import anndata as ad
import click
import numpy as np
import scipy.sparse as sp
import zarr
from beartype import beartype
from obstore.store import S3Store
from zarr.storage import ObjectStore

# ru_maxrss is in bytes on macOS, KiB on Linux.
RSS_PER_MB = 2**20 if sys.platform == "darwin" else 2**10


@click.command()
@click.option("--url", required=True, help="s3://bucket/prefix of the .zarr")
@click.option("--cells", type=click.Path(path_type=Path), required=True)
@click.option("--batch", type=int, default=50_000)
@click.option("--out", type=click.Path(path_type=Path), default=None)
@beartype
def main(url: str, cells: Path, batch: int, out: Path | None) -> None:
    """Open the store, read the cells in `cells` (.npy) in batches."""
    bucket, _, prefix = url.removeprefix("s3://").partition("/")
    idx = np.load(cells)
    t0 = time.perf_counter()
    store = ObjectStore(S3Store(bucket, prefix=prefix), read_only=True)
    x = ad.io.sparse_dataset(zarr.open_group(store, mode="r")["X"])
    t_open = time.perf_counter() - t0
    parts = [x[idx[s : s + batch]] for s in range(0, idx.size, batch)]
    t_read = time.perf_counter() - t0 - t_open
    if out is not None:
        sp.save_npz(out, sp.vstack(parts, format="csr"))
    click.echo(
        json.dumps(
            {
                "open_s": t_open,
                "read_s": t_read,
                "nnz": sum(p.nnz for p in parts),
                "maxrss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                / RSS_PER_MB,
            }
        )
    )


if __name__ == "__main__":
    main()
