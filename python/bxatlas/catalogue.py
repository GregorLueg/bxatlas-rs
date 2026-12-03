"""DuckLake catalogue over bxatlas experiments.

The catalogue is an index: which experiments exist, their genes and the
harmonised cell metadata, versioned by DuckLake snapshots. Experiments own
their bytes and stay readable without it. Everything in it is copied out of
the experiments, never registered in place: DuckLake's file maintenance
deletes registered parquet files it rewrites, which would delete experiment
objects.

Needs the `catalogue` extra (`duckdb`); the `ducklake` extension is
installed on first use.
"""

from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import duckdb
import numpy as np
import polars as pl
from beartype import beartype

from . import Atlas
from ._bxatlas import Experiment as _Experiment

###########
# Globals #
###########

CATALOGUE = "bxcat"
# Harmonised cell columns, all strings, null when an experiment lacks them.
CELL_COLUMNS = (
    "cell_type_ontology_term_id",
    "tissue_ontology_term_id",
    "assay_ontology_term_id",
    "donor_id",
    "sample_id",
)
SCHEMA = f"""
CREATE TABLE IF NOT EXISTS {CATALOGUE}.experiments (
    experiment_id BIGINT, url VARCHAR, n_cells BIGINT, n_genes BIGINT
);
CREATE TABLE IF NOT EXISTS {CATALOGUE}.experiment_genes (
    experiment_id BIGINT, gene_idx INTEGER, gene_id VARCHAR
);
CREATE TABLE IF NOT EXISTS {CATALOGUE}.cells (
    experiment_id BIGINT, local_row BIGINT,
    {", ".join(f"{c} VARCHAR" for c in CELL_COLUMNS)}
);
"""


class Catalogue:
    """A DuckLake catalogue of experiments.

    Tables, all keyed by `experiment_id`:

    - `experiments`: `url`, `n_cells`, `n_genes`.
    - `experiment_genes`: `gene_idx` (local gene, the row of the experiment's
      `var.parquet`) and `gene_id` (unversioned Ensembl id).
    - `cells`: `local_row` plus the harmonised columns in `CELL_COLUMNS`.

    Query them through `con` as `bxcat.<table>`.
    """

    @beartype
    def __init__(
        self,
        metadata: str | Path,
        data_path: str | Path,
        *,
        con: duckdb.DuckDBPyConnection | None = None,
    ) -> None:
        """Attach a catalogue, creating it if missing.

        Args:
            metadata: DuckLake metadata database, e.g. a local `.ducklake` file
                or `postgres:dbname=...`.
            data_path: Where DuckLake writes its parquet files.
            con: Connection to attach to, e.g. one with S3 secrets set up.
                `None` opens an in-memory one.
        """
        self.con = duckdb.connect() if con is None else con
        self.con.execute("INSTALL ducklake; LOAD ducklake")
        self.con.execute(
            f"ATTACH 'ducklake:{metadata}' AS {CATALOGUE} (DATA_PATH '{data_path}')"
        )
        self.con.execute(SCHEMA)

    @beartype
    def experiments(self) -> pl.DataFrame:
        """The registered experiments, by `experiment_id`."""
        return self.con.sql(
            f"SELECT * FROM {CATALOGUE}.experiments ORDER BY experiment_id"
        ).pl()

    @beartype
    def register(
        self,
        url: str | Path,
        *,
        obs_columns: Mapping[str, str] | None = None,
    ) -> int:
        """Register an experiment, in one snapshot.

        Reads the manifest, `var.parquet` and `obs.parquet` (size and xxh3
        checked) and copies the gene ids and harmonised cell columns into the
        catalogue.

        Args:
            url: Experiment root, as readers will open it.
            obs_columns: Harmonised column to obs column, for names that differ.
                A harmonised column not mapped is taken from the obs column of
                the same name, or left null if there is none.

        Returns:
            The new `experiment_id`.

        Raises:
            ValueError: If the url is registered already, an `obs_columns` key
                is not a harmonised column, or a mapped obs column is missing.
        """
        url = str(url).rstrip("/")
        mapping = dict(obs_columns or {})
        unknown = set(mapping) - set(CELL_COLUMNS)
        if unknown:
            raise ValueError(f"not harmonised columns: {sorted(unknown)}")
        exp = _Experiment(url)
        obs = pl.read_parquet(exp.read_table("obs"))
        missing = set(mapping.values()) - set(obs.columns)
        if missing:
            raise ValueError(f"{url}: obs has no columns {sorted(missing)}")
        var = pl.read_parquet(exp.read_table("var"))

        self.con.execute("BEGIN")
        try:
            if self.con.execute(
                f"SELECT 1 FROM {CATALOGUE}.experiments WHERE url = ?", [url]
            ).fetchone():
                raise ValueError(f"{url}: registered already")
            eid = self.con.execute(
                f"SELECT coalesce(max(experiment_id) + 1, 0) "
                f"FROM {CATALOGUE}.experiments"
            ).fetchall()[0][0]
            self.con.execute(
                f"INSERT INTO {CATALOGUE}.experiments VALUES (?, ?, ?, ?)",
                [eid, url, exp.n_cells, exp.n_genes],
            )
            genes = pl.DataFrame(
                {
                    "experiment_id": eid,
                    "gene_idx": np.arange(var.height, dtype=np.int32),
                    "gene_id": var["gene_id"],
                }
            )
            self.con.from_arrow(genes.to_arrow()).insert_into(
                f"{CATALOGUE}.experiment_genes"
            )
            cells = obs.select(
                pl.lit(eid, pl.Int64).alias("experiment_id"),
                pl.int_range(obs.height, dtype=pl.Int64).alias("local_row"),
                *[_harmonised(obs, c, mapping.get(c, c)) for c in CELL_COLUMNS],
            )
            self.con.from_arrow(cells.to_arrow()).insert_into(f"{CATALOGUE}.cells")
            self.con.execute("COMMIT")
        except BaseException:
            self.con.execute("ROLLBACK")
            raise
        return eid

    @beartype
    def remove(self, experiment_id: int) -> None:
        """Drop an experiment from the catalogue, in one snapshot.

        Its objects stay where they are; the catalogue never deletes them.
        """
        self.con.execute("BEGIN")
        try:
            for t in ("cells", "experiment_genes", "experiments"):
                self.con.execute(
                    f"DELETE FROM {CATALOGUE}.{t} WHERE experiment_id = ?",
                    [experiment_id],
                )
            self.con.execute("COMMIT")
        except BaseException:
            self.con.execute("ROLLBACK")
            raise

    @beartype
    def atlas(self, experiment_ids: Sequence[int] | None = None) -> Atlas:
        """Open registered experiments as one atlas, in `experiment_id` order.

        Args:
            experiment_ids: Experiments to open, `None` for all.

        Raises:
            ValueError: If an id is not registered.
        """
        urls = self._urls(experiment_ids)
        return Atlas(list(urls.values()))

    @beartype
    def select(
        self, query: str, params: Sequence[Any] | None = None
    ) -> tuple[Atlas, np.ndarray]:
        """Select cells by SQL and open the atlas they live in.

        Args:
            query: SQL over `bxcat.*` returning `experiment_id` and `local_row`,
                e.g. `SELECT experiment_id, local_row FROM bxcat.cells WHERE
                cell_type_ontology_term_id = ?`.
            params: Query parameters.

        Returns:
            The atlas over the experiments the cells come from, and the cells as
            dense indices into it, sorted. Feed both to `materialise`.

        Raises:
            ValueError: If the query selects no cells.
        """
        sel = (
            self.con.sql(query, params=params or [])
            .pl()
            .select("experiment_id", "local_row")
            .unique()
            .sort("experiment_id", "local_row")
        )
        if sel.height == 0:
            raise ValueError("query selected no cells")
        ids = sel["experiment_id"].unique(maintain_order=True).to_list()
        atlas = Atlas(list(self._urls(ids).values()))
        first = dict(zip(ids, atlas.experiments["first_cell"].to_list(), strict=True))
        cells = (
            sel["experiment_id"].replace_strict(first, return_dtype=pl.Int64)
            + sel["local_row"]
        ).to_numpy()
        return atlas, cells

    @beartype
    def _urls(self, experiment_ids: Sequence[int] | None) -> dict[int, str]:
        """Experiment id to url, in id order."""
        rows = self.con.execute(
            f"SELECT experiment_id, url FROM {CATALOGUE}.experiments "
            "ORDER BY experiment_id"
        ).fetchall()
        urls = dict(rows)
        if experiment_ids is None:
            return urls
        missing = set(experiment_ids) - set(urls)
        if missing:
            raise ValueError(f"experiments not registered: {sorted(missing)}")
        return {e: u for e, u in urls.items() if e in set(experiment_ids)}


@beartype
def _harmonised(obs: pl.DataFrame, name: str, source: str) -> pl.Expr:
    """One harmonised column from obs as strings, null if obs lacks it."""
    if source in obs.columns:
        return pl.col(source).cast(pl.String).alias(name)
    return pl.lit(None, pl.String).alias(name)
