"""Atlas-scale, cloud-first storage for single cell counts."""

import json
from pathlib import Path
from typing import Any, Literal

import numpy as np
import scipy.sparse as sp
from beartype import beartype

from ._bxatlas import Experiment as _Experiment
from ._bxatlas import __version__
from ._bxatlas import ingest_h5ad as _ingest_h5ad

__all__ = ["Experiment", "__version__", "ingest_h5ad"]


class Experiment:
    """An experiment opened for reading, locally or on object storage.

    Opening fetches the manifest only. Each read fetches the chunks of the
    requested cells (plus, on first touch, each shard's header and tail).
    """

    @beartype
    def __init__(self, url: str | Path) -> None:
        """Open an experiment.

        Args:
            url: `s3://bucket/prefix` (credentials and endpoint from the
                `AWS_*` environment variables) or a local directory.
        """
        self._inner = _Experiment(str(url))

    @property
    @beartype
    def n_cells(self) -> int:
        """Cells in the experiment."""
        return self._inner.n_cells

    @property
    @beartype
    def n_genes(self) -> int:
        """Genes in the `rna` measurement."""
        return self._inner.n_genes

    @property
    @beartype
    def manifest(self) -> dict[str, Any]:
        """The parsed manifest."""
        return json.loads(self._inner.manifest_json())

    @property
    @beartype
    def io_stats(self) -> dict[str, int]:
        """Requests made and bytes received since opening, manifest included.

        Bytes count what the store returned, including the gaps fetched when
        nearby chunk ranges are coalesced into one request.
        """
        requests, n_bytes = self._inner.io_stats()
        return {"requests": requests, "bytes": n_bytes}

    @beartype
    def read_cells(self, cells: np.ndarray | list[int] | range) -> sp.csr_matrix:
        """Read the raw counts of cells.

        Args:
            cells: Cell indices, in output row order. Repeats are allowed.

        Returns:
            CSR of shape `(len(cells), n_genes)`, `uint32` counts.
        """
        idx = np.ascontiguousarray(cells, dtype=np.int64)
        data, indices, indptr, shape = self._inner.read_cells(idx)
        return sp.csr_matrix((data, indices, indptr), shape=shape)


@beartype
def ingest_h5ad(
    h5ad: str | Path,
    out_dir: str | Path,
    *,
    cells_per_shard: int,
    raw_slot: Literal["X", "raw", "layers.counts"] = "X",
) -> dict[str, Any]:
    """Ingest the raw counts of an h5ad file into an experiment directory.

    Keeps every cell and gene. CSR and CSC `X` are supported, dense is not.

    Args:
        h5ad: The h5ad file.
        out_dir: Experiment directory, created if missing.
        cells_per_shard: Cells per shard; the last shard may hold fewer.
        raw_slot: Where the raw counts live.

    Returns:
        The manifest.
    """
    manifest = _ingest_h5ad(Path(h5ad), Path(out_dir), cells_per_shard, raw_slot)
    return json.loads(manifest)
