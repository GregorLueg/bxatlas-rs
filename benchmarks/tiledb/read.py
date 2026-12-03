# /// script
# requires-python = ">=3.11,<3.14"
# dependencies = [
#     "tiledbsoma==2.3.0",
#     "numpy>=2",
#     "scipy>=1.13",
#     "click>=8",
#     "beartype>=0.19",
# ]
# ///
"""Read cells of a TileDB-SOMA experiment on S3; one timed run per process.

The user path: open the experiment, read `X["data"]` of the RNA measurement
by soma_joinid, build CSR. S3 settings come from the same `AWS_*` variables
as the other readers. Prints one JSON line like `bxatlas/read.py`.
"""

import json
import os
import resource
import sys
import time
from pathlib import Path

import click
import numpy as np
import scipy.sparse as sp
import tiledbsoma
from beartype import beartype

# ru_maxrss is in bytes on macOS, KiB on Linux.
RSS_PER_MB = 2**20 if sys.platform == "darwin" else 2**10


@beartype
def _context() -> tiledbsoma.SOMATileDBContext:
    """TileDB S3 config from the `AWS_*` environment.

    `AWS_ENDPOINT` is set for MinIO only, which also needs path-style
    addressing; without it TileDB talks to AWS S3. Without key variables
    (an EC2 instance role) TileDB falls back to its default credential chain.
    """
    cfg = {"vfs.s3.region": os.environ["AWS_REGION"]}
    if key := os.environ.get("AWS_ACCESS_KEY_ID"):
        cfg |= {
            "vfs.s3.aws_access_key_id": key,
            "vfs.s3.aws_secret_access_key": os.environ["AWS_SECRET_ACCESS_KEY"],
            "vfs.s3.aws_session_token": os.environ.get("AWS_SESSION_TOKEN", ""),
        }
    if endpoint := os.environ.get("AWS_ENDPOINT"):
        scheme, _, host = endpoint.partition("://")
        cfg |= {
            "vfs.s3.endpoint_override": host,
            "vfs.s3.scheme": scheme,
            "vfs.s3.use_virtual_addressing": "false",
        }
    return tiledbsoma.SOMATileDBContext(tiledb_config=cfg)


@beartype
def _read(x: tiledbsoma.SparseNDArray, idx: np.ndarray, n_genes: int) -> sp.csr_matrix:
    """Rows `idx` (sorted, unique) of X as CSR, in the order of `idx`."""
    # A contiguous run goes in as a slice (inclusive), the path a user takes.
    if idx[-1] - idx[0] + 1 == idx.size:
        coords = slice(int(idx[0]), int(idx[-1]))
    else:
        coords = idx
    tbl = x.read(coords=(coords,)).tables().concat()
    rows = np.searchsorted(idx, tbl["soma_dim_0"].to_numpy())
    return sp.csr_matrix(
        (tbl["soma_data"].to_numpy(), (rows, tbl["soma_dim_1"].to_numpy())),
        shape=(idx.size, n_genes),
    )


@click.command()
@click.option("--url", required=True, help="s3://bucket/prefix of the experiment")
@click.option("--cells", type=click.Path(path_type=Path), required=True)
@click.option("--batch", type=int, default=50_000)
@click.option("--out", type=click.Path(path_type=Path), default=None)
@beartype
def main(url: str, cells: Path, batch: int, out: Path | None) -> None:
    """Open the experiment, read the cells in `cells` (.npy) in batches."""
    idx = np.load(cells)
    t0 = time.perf_counter()
    exp = tiledbsoma.Experiment.open(url, context=_context())
    x = exp.ms["RNA"].X["data"]
    n_genes = x.shape[1]
    t_open = time.perf_counter() - t0
    parts = [_read(x, idx[s : s + batch], n_genes) for s in range(0, idx.size, batch)]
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
