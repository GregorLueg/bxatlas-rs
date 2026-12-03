# ------------------------------------------------------------------------------
# Counts-only random cell subset of an h5ad
# Picks cells at random, keeps them in their original order and writes X plus
# cell and gene names to a new h5ad, so every contender ingests the same data.
# ------------------------------------------------------------------------------
"""Write a counts-only random cell subset of a CSR h5ad.

Reads `X` block by block with h5py, so memory holds one block of the source
plus the subset, never the whole matrix. Everything but `X` and the cell and
gene names is dropped: Zarr and TileDB would otherwise also store obs, obsm
and layers, which bxatlas does not.

Runs in the `python/` project environment:
`uv run --project ../python python make_subset.py --h5ad ... --out ...`.
"""

from pathlib import Path

import anndata as ad
import click
import h5py
import numpy as np
import scipy.sparse as sp
from beartype import beartype

###########
# Globals #
###########

# Source cells read per block: about 125M nnz (1 GB of data plus indices) at
# dejong2026's ~2,500 nnz per cell, so a block fits beside the subset in 18 GB.
BLOCK_CELLS: int = 50_000

# subset -----------------------------------------------------------------------


@beartype
def _read_rows(x: h5py.Group, rows: np.ndarray) -> sp.csr_matrix:
    """Read the sorted `rows` of a CSR group, one block of cells at a time."""
    indptr = x["indptr"][...]
    n_genes = int(x.attrs["shape"][1])
    data, indices, lens = [], [], []
    for start in range(0, indptr.size - 1, BLOCK_CELLS):
        end = min(start + BLOCK_CELLS, indptr.size - 1)
        local = rows[(rows >= start) & (rows < end)]
        if local.size == 0:
            continue
        lo, hi = int(indptr[start]), int(indptr[end])
        row_start = indptr[local] - lo
        row_len = indptr[local + 1] - indptr[local]
        # positions of every selected nnz in the block: row start plus offset
        offset = np.arange(row_len.sum()) - np.repeat(
            np.cumsum(row_len) - row_len, row_len
        )
        pos = np.repeat(row_start, row_len) + offset
        data.append(x["data"][lo:hi][pos])
        indices.append(x["indices"][lo:hi][pos])
        lens.append(row_len)
    indptr_out = np.concatenate([[0], np.cumsum(np.concatenate(lens))])
    return sp.csr_matrix(
        (np.concatenate(data), np.concatenate(indices), indptr_out),
        shape=(rows.size, n_genes),
    )


@beartype
def _names(df: h5py.Group, idx: np.ndarray | slice) -> np.ndarray:
    """Index column of an h5ad dataframe group, as strings."""
    return df[df.attrs["_index"]].asstr()[idx]


# main -------------------------------------------------------------------------


@click.command()
@click.option("--h5ad", type=click.Path(path_type=Path, exists=True), required=True)
@click.option("--out", type=click.Path(path_type=Path), required=True)
@click.option("--n-cells", type=int, default=100_000)
@click.option("--seed", type=int, default=42)
@beartype
def main(h5ad: Path, out: Path, n_cells: int, seed: int) -> None:
    """Write `n_cells` random cells of `h5ad`, counts only, to `out`."""
    with h5py.File(h5ad, "r") as f:
        if f["X"].attrs.get("encoding-type") != "csr_matrix":
            raise click.UsageError(f"{h5ad}: X must be a CSR matrix")
        n_obs = int(f["X"].attrs["shape"][0])
        if not 0 < n_cells <= n_obs:
            raise click.UsageError(f"--n-cells must be in 1..{n_obs}")
        rng = np.random.default_rng(seed)
        rows = np.sort(rng.choice(n_obs, n_cells, replace=False))
        x = _read_rows(f["X"], rows)
        obs_names = _names(f["obs"], rows)
        var_names = _names(f["var"], slice(None))
    adata = ad.AnnData(X=x)
    adata.obs_names = obs_names
    adata.var_names = var_names
    out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out)
    click.echo(f"{out}: {x.shape[0]} cells, {x.shape[1]} genes, {x.nnz} nnz")


if __name__ == "__main__":
    main()
