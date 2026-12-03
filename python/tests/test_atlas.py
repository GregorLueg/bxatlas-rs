import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import pytest
import scipy.sparse as sp

import bxatlas

# Two experiments with overlapping genes, var in neither sorted nor versionless
# order. Universe: ENSG01..ENSG06.
GENES_A = ["ENSG05.2", "ENSG01.1", "ENSG03.7", "ENSG02.1"]
GENES_B = ["ENSG04.1", "ENSG03.1", "ENSG06.3"]
UNIVERSE = ["ENSG01", "ENSG02", "ENSG03", "ENSG04", "ENSG05", "ENSG06"]


def _write(path: Path, genes: list[str], n_cells: int, seed: int) -> np.ndarray:
    """Write an h5ad with versioned Ensembl var names; returns dense counts."""
    rng = np.random.default_rng(seed)
    x = rng.poisson(1.2, size=(n_cells, len(genes))).astype(np.float32)
    obs = pd.DataFrame(
        {
            "donor": pd.Categorical(rng.choice(["d1", "d2"], n_cells)),
            "n_genes": (x > 0).sum(1).astype(np.int32),
        },
        index=[f"{path.stem}_{i}" for i in range(n_cells)],
    )
    var = pd.DataFrame({"symbol": [f"S{g[4:6]}" for g in genes]}, index=genes)
    ad.AnnData(X=sp.csr_matrix(x), obs=obs, var=var).write_h5ad(path)
    return x


def _universe(x: np.ndarray, genes: list[str]) -> np.ndarray:
    """Dense counts moved into the universe columns."""
    out = np.zeros((x.shape[0], len(UNIVERSE)), dtype=x.dtype)
    out[:, [UNIVERSE.index(g.split(".")[0]) for g in genes]] = x
    return out


@pytest.fixture
def atlas(tmp_path: Path) -> tuple[bxatlas.Atlas, np.ndarray, list[Path]]:
    xa = _write(tmp_path / "a.h5ad", GENES_A, 23, 1)
    xb = _write(tmp_path / "b.h5ad", GENES_B, 17, 2)
    exps = [tmp_path / "exp_a", tmp_path / "exp_b"]
    bxatlas.ingest_h5ad(tmp_path / "a.h5ad", exps[0], cells_per_shard=10)
    bxatlas.ingest_h5ad(tmp_path / "b.h5ad", exps[1], cells_per_shard=10)
    dense = np.vstack([_universe(xa, GENES_A), _universe(xb, GENES_B)])
    return bxatlas.Atlas(exps), dense, exps


def test_ingest_sorts_genes_and_writes_tables(tmp_path: Path) -> None:
    x = _write(tmp_path / "a.h5ad", GENES_A, 23, 1)
    m = bxatlas.ingest_h5ad(tmp_path / "a.h5ad", tmp_path / "exp", cells_per_shard=10)
    assert m["format_version"] == 3
    assert m["obs"]["path"] == "obs.parquet"

    var = pl.read_parquet(tmp_path / "exp" / m["measurements"]["rna"]["var"]["path"])
    assert var["gene_id"].to_list() == ["ENSG01", "ENSG02", "ENSG03", "ENSG05"]
    assert var["var_index"].to_list() == [
        "ENSG01.1",
        "ENSG02.1",
        "ENSG03.7",
        "ENSG05.2",
    ]
    assert var["symbol"].to_list() == ["S01", "S02", "S03", "S05"]

    obs = pl.read_parquet(tmp_path / "exp" / "obs.parquet")
    src = ad.read_h5ad(tmp_path / "a.h5ad")
    assert obs["cell_id"].to_list() == list(src.obs_names)
    assert obs["donor"].to_list() == list(src.obs["donor"].astype(str))
    assert obs["n_genes"].dtype == pl.Int32

    got = bxatlas.Experiment(tmp_path / "exp").read_cells(range(23)).toarray()
    cols = [GENES_A.index(v) for v in var["var_index"]]
    np.testing.assert_array_equal(got, x[:, cols])


def test_ingest_rejects_duplicate_gene_ids(tmp_path: Path) -> None:
    _write(tmp_path / "a.h5ad", ["ENSG01.1", "ENSG01.2"], 5, 1)
    with pytest.raises(ValueError, match="not unique"):
        bxatlas.ingest_h5ad(tmp_path / "a.h5ad", tmp_path / "exp", cells_per_shard=10)
    with pytest.raises(ValueError, match="no string column"):
        bxatlas.ingest_h5ad(
            tmp_path / "a.h5ad",
            tmp_path / "exp",
            cells_per_shard=10,
            gene_id_column="nope",
        )


def test_atlas_reads_in_union_space(
    atlas: tuple[bxatlas.Atlas, np.ndarray, list[Path]],
) -> None:
    a, dense, _ = atlas
    assert (a.n_cells, a.n_genes) == (40, 6)
    assert a.genes["gene_id"].to_list() == UNIVERSE
    assert a.experiments["first_cell"].to_list() == [0, 23]

    cells = [39, 0, 22, 23, 7, 39]
    np.testing.assert_array_equal(a.read_cells(cells).toarray(), dense[cells])
    keep = [30, 2, 24]
    np.testing.assert_array_equal(
        a.read_genes([5, 0, 2], cells=keep).toarray(), dense[np.ix_(keep, [5, 0, 2])]
    )
    np.testing.assert_array_equal(a.read_genes(range(6)).toarray(), dense)
    with pytest.raises(ValueError, match="distinct"):
        a.read_genes([0], cells=[1, 1])


def test_materialise_tables(
    atlas: tuple[bxatlas.Atlas, np.ndarray, list[Path]], tmp_path: Path
) -> None:
    a, _, exps = atlas
    out = tmp_path / "local"
    bxatlas.materialise(a, [35, 2, 24, 11], out)
    assert (out / "counts_cells.bin").exists() and (out / "counts_genes.bin").exists()

    var = pl.read_parquet(out / "var.parquet")
    assert var["gene_id"].to_list() == UNIVERSE

    obs = pl.read_parquet(out / "obs.parquet")
    assert obs.columns[:2] == ["experiment", "local_row"]
    assert obs["experiment"].to_list() == [
        str(exps[1]),
        str(exps[0]),
        str(exps[1]),
        str(exps[0]),
    ]
    assert obs["local_row"].to_list() == [12, 2, 1, 11]
    assert obs["cell_id"].to_list() == ["b_12", "a_2", "b_1", "a_11"]

    presence = pl.read_parquet(out / "presence.parquet")
    got = {
        e: sorted(g)
        for e, g in presence.group_by("experiment").agg("gene_idx").iter_rows()
    }
    assert got == {str(exps[0]): [0, 1, 2, 4], str(exps[1]): [2, 3, 5]}

    # cells of one experiment keep only its genes
    one = tmp_path / "one"
    bxatlas.materialise(a, [30, 25], one)
    assert pl.read_parquet(one / "var.parquet")["gene_id"].to_list() == [
        "ENSG03",
        "ENSG04",
        "ENSG06",
    ]
    assert pl.read_parquet(one / "presence.parquet")["gene_idx"].to_list() == [0, 1, 2]
    with pytest.raises(ValueError, match="out of range"):
        bxatlas.materialise(a, [40], tmp_path / "bad")


def test_atlas_needs_tables(tmp_path: Path) -> None:
    _write(tmp_path / "a.h5ad", GENES_A, 5, 1)
    bxatlas.ingest_h5ad(tmp_path / "a.h5ad", tmp_path / "exp", cells_per_shard=10)
    m = json.loads((tmp_path / "exp" / "manifest.json").read_text())
    del m["obs"]
    (tmp_path / "exp" / "manifest.json").write_text(json.dumps(m))
    with pytest.raises(ValueError, match="re-ingest"):
        bxatlas.Atlas([tmp_path / "exp"])


def test_atlas_rejects_tampered_table(tmp_path: Path) -> None:
    _write(tmp_path / "a.h5ad", GENES_A, 5, 1)
    bxatlas.ingest_h5ad(tmp_path / "a.h5ad", tmp_path / "exp", cells_per_shard=10)
    var = tmp_path / "exp" / "ms" / "rna" / "var.parquet"
    raw = bytearray(var.read_bytes())
    raw[len(raw) // 2] ^= 0xFF
    var.write_bytes(bytes(raw))
    with pytest.raises(RuntimeError, match="does not match its manifest"):
        bxatlas.Atlas([tmp_path / "exp"])
