"""Read cells of a bxatlas experiment; one timed run per process.

Runs in the `python/` project environment (the local bxatlas build), not as a
standalone uv script. Prints one JSON line: open time, read time, nnz, peak
RSS, and the requests and MB the reader itself fetched (open included).
"""

import json
import resource
import sys
import time
from pathlib import Path

import click
import numpy as np
import scipy.sparse as sp
from beartype import beartype

import bxatlas

# ru_maxrss is in bytes on macOS, KiB on Linux.
RSS_PER_MB = 2**20 if sys.platform == "darwin" else 2**10


@click.command()
@click.option("--url", required=True)
@click.option("--cells", type=click.Path(path_type=Path), required=True)
@click.option("--batch", type=int, default=50_000)
@click.option("--out", type=click.Path(path_type=Path), default=None)
@beartype
def main(url: str, cells: Path, batch: int, out: Path | None) -> None:
    """Open the experiment, read the cells in `cells` (.npy) in batches."""
    idx = np.load(cells)
    t0 = time.perf_counter()
    exp = bxatlas.Experiment(url)
    t_open = time.perf_counter() - t0
    parts = [exp.read_cells(idx[s : s + batch]) for s in range(0, idx.size, batch)]
    t_read = time.perf_counter() - t0 - t_open
    if out is not None:
        sp.save_npz(out, sp.vstack(parts, format="csr"))
    click.echo(
        json.dumps(
            {
                "open_s": t_open,
                "read_s": t_read,
                "nnz": sum(p.nnz for p in parts),
                "client_requests": exp.io_stats["requests"],
                "client_mb": exp.io_stats["bytes"] / 2**20,
                "maxrss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                / RSS_PER_MB,
            }
        )
    )


if __name__ == "__main__":
    main()
