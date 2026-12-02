# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "anndata>=0.12",
#     "numpy>=2",
#     "scipy>=1.13",
#     "click>=8",
#     "beartype>=0.19",
# ]
# ///
"""Write a synthetic count h5ad with a single-cell-like sparsity pattern.

Stand-in until the real data set is on this machine. Library sizes are
log-normal, genes follow a Zipf-like popularity, counts are 1 plus a
geometric draw. Compression ratios on this will not match real data.
"""

from pathlib import Path

import anndata as ad
import click
import numpy as np
import scipy.sparse as sp
from beartype import beartype

BLOCK_CELLS = 20_000


@beartype
def _block(
    rng: np.random.Generator, n: int, n_genes: int, mean_nnz: int, p_gene: np.ndarray
) -> sp.csr_matrix:
    """One block of cells as CSR, genes sorted within each row."""
    nnz = np.clip(rng.lognormal(np.log(mean_nnz), 0.5, n).astype(np.int64), 1, n_genes)
    rows = []
    for k in nnz:
        genes = np.sort(rng.choice(n_genes, size=k, replace=False, p=p_gene))
        rows.append(genes)
    indices = np.concatenate(rows).astype(np.int32)
    indptr = np.concatenate([[0], np.cumsum(nnz)]).astype(np.int64)
    data = rng.geometric(0.6, size=indices.size).astype(np.float32)
    return sp.csr_matrix((data, indices, indptr), shape=(n, n_genes))


@click.command()
@click.option("--out", type=click.Path(path_type=Path), required=True)
@click.option("--n-cells", type=int, default=100_000)
@click.option("--n-genes", type=int, default=20_000)
@click.option("--mean-nnz", type=int, default=1_200)
@click.option("--seed", type=int, default=42)
@beartype
def main(out: Path, n_cells: int, n_genes: int, mean_nnz: int, seed: int) -> None:
    """Write the synthetic h5ad."""
    rng = np.random.default_rng(seed)
    weight = 1.0 / np.arange(1, n_genes + 1) ** 0.8
    p_gene = rng.permutation(weight / weight.sum())
    blocks = [
        _block(rng, min(BLOCK_CELLS, n_cells - s), n_genes, mean_nnz, p_gene)
        for s in range(0, n_cells, BLOCK_CELLS)
    ]
    x = sp.vstack(blocks, format="csr")
    out.parent.mkdir(parents=True, exist_ok=True)
    ad.AnnData(X=x).write_h5ad(out)
    click.echo(f"{out}: {n_cells} cells, {n_genes} genes, {x.nnz} nnz")


if __name__ == "__main__":
    main()
