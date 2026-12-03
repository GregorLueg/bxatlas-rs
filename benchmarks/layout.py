# ------------------------------------------------------------------------------
# Cell order at ingest: how many shards, runs and bytes a selection touches
# Scores each layout on its cell permutation alone, no ingest and no reads.
# ------------------------------------------------------------------------------
"""Score cell layouts by what a metadata selection would read.

For every layout (native, random, sorted by obs columns, auto at several k)
and every value of a label column, takes the cells with that value and
reports the shards they sit in, the contiguous runs they form and an estimate
of the bytes a cell read fetches. The estimate sizes each chunk as its nnz
times `BYTES_PER_NNZ` and merges ranges within a shard whose gap is at most
`COALESCE_GAP`, as `remote.rs` does.

Labels come from the full source h5ad, joined to the subset by cell name.

Runs in the `python/` project environment:
`uv run --project ../python python layout.py --h5ad ... --source ... --work ...`.
"""

import time
from pathlib import Path

import click
import h5py
import numpy as np
import polars as pl
from beartype import beartype

from bxatlas._bxatlas import auto_cell_order, h5ad_to_store

###########
# Globals #
###########

# Must match CELL_COALESCE_GAP in src/remote.rs.
COALESCE_GAP: int = 1 << 20
# Cell shard bytes per nnz, dejong 300k (dev/bench-2026-12-03-dejong-300k-v3-minio.md).
BYTES_PER_NNZ: float = 1.362
LABELS: tuple[str, ...] = ("cell_type_l1", "author_cell_type", "sample_id")
SORT_BY: tuple[str, ...] = ("cell_type_l1", "sample_id")

# inputs -----------------------------------------------------------------------


@beartype
def _names(f: h5py.File) -> np.ndarray:
    """Cell names of an h5ad, as strings."""
    idx = f["obs"][f["obs"].attrs["_index"]]
    # newer anndata writes the index as a nullable string array group
    if isinstance(idx, h5py.Group):
        idx = idx["values"]
    return idx.asstr()[...]


@beartype
def _labels(h5ad: Path, source: Path) -> pl.DataFrame:
    """`LABELS` of the subset cells, in subset order, from the source h5ad."""
    with h5py.File(h5ad, "r") as f:
        cells = _names(f)
    with h5py.File(source, "r") as f:
        cols = {"cell": _names(f)}
        for c in LABELS:
            g = f["obs"][c]
            cats = g["categories"].asstr()[...]
            cols[c] = cats[g["codes"][...]]
    src = pl.DataFrame(cols)
    out = pl.DataFrame({"cell": cells}).join(src, on="cell", how="left")
    if out.height != cells.size or out[LABELS[0]].null_count():
        raise click.ClickException("subset cells missing from the source")
    return out


@beartype
def _nnz(h5ad: Path) -> np.ndarray:
    """Stored entries per cell of a CSR h5ad."""
    with h5py.File(h5ad, "r") as f:
        return np.diff(f["X"]["indptr"][...]).astype(np.int64)


# scoring ----------------------------------------------------------------------


@beartype
def _score(
    pos: np.ndarray, chunk_bytes: np.ndarray, cells_per_shard: int
) -> tuple[int, int, float]:
    """Shards, runs and estimated MB of reading the cells at sorted `pos`.

    `chunk_bytes` is the estimated size of the chunk at every position.
    """
    shard = pos // cells_per_shard
    n_shards = np.unique(shard).size
    new_run = np.diff(pos) != 1
    n_runs = 1 + int(new_run.sum())
    # bytes between consecutive selected cells, via a prefix sum over positions
    ends = np.concatenate([[0], np.cumsum(chunk_bytes)])
    gap = ends[pos[1:]] - ends[pos[:-1] + 1]
    merge = (shard[1:] == shard[:-1]) & (gap <= COALESCE_GAP)
    total = chunk_bytes[pos].sum() + gap[merge].sum()
    return n_shards, n_runs, total / 1e6


@beartype
def _orders(
    labels: pl.DataFrame, store: Path, ks: tuple[int, ...], seed: int, work: Path
) -> dict[str, np.ndarray]:
    """Source cell of every stored cell, per layout. Auto orders are cached."""
    n = labels.height
    orders = {
        "native": np.arange(n),
        "random": np.random.default_rng(seed).permutation(n),
        "sorted": labels.with_row_index("_row")
        .sort(list(SORT_BY), maintain_order=True)["_row"]
        .to_numpy(),
    }
    for k in ks:
        cache = work / f"auto_k{k}.npy"
        if not cache.exists():
            t0 = time.perf_counter()
            np.save(cache, auto_cell_order(store, k, seed))
            click.echo(f"auto k={k}: {time.perf_counter() - t0:.1f} s")
        orders[f"auto_k{k}"] = np.load(cache)
    return orders


@click.command()
@click.option("--h5ad", type=click.Path(path_type=Path, exists=True), required=True)
@click.option("--source", type=click.Path(path_type=Path, exists=True), required=True)
@click.option("--work", type=click.Path(path_type=Path), required=True)
@click.option("--cells-per-shard", type=int, default=10_000)
@click.option("--k", "ks", type=int, multiple=True, default=(32,))
@click.option("--seed", type=int, default=42)
@click.option("--out", type=click.Path(path_type=Path), required=True)
def main(
    h5ad: Path,
    source: Path,
    work: Path,
    cells_per_shard: int,
    ks: tuple[int, ...],
    seed: int,
    out: Path,
) -> None:
    """Score every layout against every label value; write one row each."""
    work.mkdir(parents=True, exist_ok=True)
    labels_file = work / "labels.parquet"
    if not labels_file.exists():
        _labels(h5ad, source).write_parquet(labels_file)
    labels = pl.read_parquet(labels_file)
    store = work / "store.bx"
    if not store.exists():
        h5ad_to_store(h5ad, store, "X")
    n = labels.height
    nnz = _nnz(h5ad)

    rows = []
    for layout, order in _orders(labels, store, ks, seed, work).items():
        # position of every source cell in this layout
        pos_of = np.empty(n, dtype=np.int64)
        pos_of[order] = np.arange(n)
        chunk_bytes = nnz[order] * BYTES_PER_NNZ
        for col in LABELS:
            values = labels[col].to_numpy()
            for v in np.unique(values):
                pos = np.sort(pos_of[values == v])
                shards, runs, mb = _score(pos, chunk_bytes, cells_per_shard)
                rows.append(
                    {
                        "layout": layout,
                        "label": col,
                        "value": str(v),
                        "n_cells": pos.size,
                        "min_shards": -(-pos.size // cells_per_shard),
                        "shards": shards,
                        "runs": runs,
                        "est_mb": mb,
                        "selected_mb": chunk_bytes[pos].sum() / 1e6,
                    }
                )
    res = pl.DataFrame(rows)
    res.write_parquet(out)
    summary = (
        res.group_by("layout", "label", maintain_order=True)
        .agg(
            pl.col("shards").sum(),
            pl.col("min_shards").sum(),
            pl.col("runs").sum(),
            pl.col("est_mb").sum().round(0),
            pl.col("selected_mb").sum().round(0),
        )
        .sort("label", "layout")
    )
    with pl.Config(tbl_rows=-1, tbl_hide_dataframe_shape=True):
        click.echo(summary)


if __name__ == "__main__":
    main()
