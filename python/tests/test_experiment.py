from pathlib import Path

import anndata as ad
import numpy as np
import polars as pl
import pytest
import scipy.sparse as sp

import bxatlas

N_CELLS = 53
N_GENES = 17


def _counts(seed: int) -> sp.csr_matrix:
    rng = np.random.default_rng(seed)
    dense = rng.poisson(0.8, size=(N_CELLS, N_GENES)).astype(np.float32)
    dense[5] = 0
    return sp.csr_matrix(dense)


def _write(
    path: Path, x: sp.csr_matrix | sp.csc_matrix, *, layer: bool = False
) -> None:
    adata = ad.AnnData(X=x if not layer else sp.csr_matrix(x.shape, dtype=np.float32))
    if layer:
        adata.layers["counts"] = x
    adata.write_h5ad(path)


def _cols(exp: Path) -> list[int]:
    """h5ad column of every experiment gene; var names are anndata's 0..n-1."""
    var = pl.read_parquet(exp / "ms" / "rna" / "var.parquet")
    return [int(v) for v in var["var_index"]]


@pytest.mark.parametrize("fmt", ["csr", "csc"])
def test_round_trip_every_cell(tmp_path: Path, fmt: str) -> None:
    x = _counts(1)
    _write(tmp_path / "in.h5ad", x if fmt == "csr" else sp.csc_matrix(x))
    m = bxatlas.ingest_h5ad(tmp_path / "in.h5ad", tmp_path / "exp", cells_per_shard=10)
    assert [s["n_cells"] for s in m["measurements"]["rna"]["shards"]] == [10] * 5 + [3]

    e = bxatlas.Experiment(tmp_path / "exp")
    assert (e.n_cells, e.n_genes) == (N_CELLS, N_GENES)
    got = e.read_cells(range(N_CELLS))
    np.testing.assert_array_equal(
        got.toarray(), x.toarray()[:, _cols(tmp_path / "exp")]
    )


def test_subset_across_shards_with_repeats(tmp_path: Path) -> None:
    x = _counts(2)
    _write(tmp_path / "in.h5ad", x)
    bxatlas.ingest_h5ad(tmp_path / "in.h5ad", tmp_path / "exp", cells_per_shard=10)
    cells = [52, 9, 10, 0, 5, 10, 31]
    got = bxatlas.Experiment(tmp_path / "exp").read_cells(np.array(cells))
    np.testing.assert_array_equal(
        got.toarray(), x[cells].toarray()[:, _cols(tmp_path / "exp")]
    )


def test_layers_counts_slot(tmp_path: Path) -> None:
    x = _counts(3)
    _write(tmp_path / "in.h5ad", x, layer=True)
    bxatlas.ingest_h5ad(
        tmp_path / "in.h5ad",
        tmp_path / "exp",
        cells_per_shard=100,
        raw_slot="layers.counts",
    )
    got = bxatlas.Experiment(tmp_path / "exp").read_cells(range(N_CELLS))
    np.testing.assert_array_equal(
        got.toarray(), x.toarray()[:, _cols(tmp_path / "exp")]
    )


def test_bad_indices_and_missing_shard(tmp_path: Path) -> None:
    _write(tmp_path / "in.h5ad", _counts(4))
    bxatlas.ingest_h5ad(tmp_path / "in.h5ad", tmp_path / "exp", cells_per_shard=10)
    e = bxatlas.Experiment(tmp_path / "exp")
    with pytest.raises(ValueError, match="non-negative"):
        e.read_cells([-1])
    with pytest.raises(ValueError, match="out of range"):
        e.read_cells([N_CELLS])
    (tmp_path / "exp" / "ms" / "rna" / "cells" / "000002.bx").unlink()
    with pytest.raises(RuntimeError):
        e.read_cells([25])


@pytest.mark.parametrize("mode", ["columns", "array", "auto"])
def test_cell_order(tmp_path: Path, mode: str) -> None:
    x = _counts(5)
    group = [f"g{i % 3}" for i in range(N_CELLS)]
    adata = ad.AnnData(X=x, obs={"group": group})
    adata.write_h5ad(tmp_path / "in.h5ad")
    match mode:
        case "columns":
            order = ["group"]
        case "array":
            order = np.random.default_rng(0).permutation(N_CELLS)
        case _:
            order = "auto"
    bxatlas.ingest_h5ad(
        tmp_path / "in.h5ad", tmp_path / "exp", cells_per_shard=10, cell_order=order
    )

    obs = pl.read_parquet(tmp_path / "exp" / "obs.parquet")
    rows = [int(c) for c in obs["cell_id"]]
    assert sorted(rows) == list(range(N_CELLS))
    if mode == "columns":
        assert obs["group"].is_sorted()
    if isinstance(order, np.ndarray):
        assert rows == order.tolist()
    got = bxatlas.Experiment(tmp_path / "exp").read_cells(range(N_CELLS))
    np.testing.assert_array_equal(
        got.toarray(), x[rows].toarray()[:, _cols(tmp_path / "exp")]
    )


def test_cell_order_rejects_bad_input(tmp_path: Path) -> None:
    _write(tmp_path / "in.h5ad", _counts(6))
    with pytest.raises(ValueError, match="list"):
        bxatlas.ingest_h5ad(
            tmp_path / "in.h5ad", tmp_path / "a", cells_per_shard=10, cell_order="x"
        )
    with pytest.raises(ValueError, match="no columns"):
        bxatlas.ingest_h5ad(
            tmp_path / "in.h5ad", tmp_path / "b", cells_per_shard=10, cell_order=["x"]
        )
    with pytest.raises(ValueError, match="permutation"):
        bxatlas.ingest_h5ad(
            tmp_path / "in.h5ad",
            tmp_path / "c",
            cells_per_shard=10,
            cell_order=np.zeros(N_CELLS, dtype=np.int64),
        )
