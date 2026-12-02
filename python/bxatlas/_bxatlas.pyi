# Type stub for the compiled `_bxatlas` extension. Mirrors src/lib.rs.

from pathlib import Path

import numpy as np

__version__: str

class Experiment:
    def __init__(self, url: str) -> None: ...
    @property
    def n_cells(self) -> int: ...
    @property
    def n_genes(self) -> int: ...
    def manifest_json(self) -> str: ...
    def read_cells(
        self, cells: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, tuple[int, int]]: ...

def ingest_h5ad(
    h5ad: Path, out_dir: Path, cells_per_shard: int, raw_slot: str
) -> str: ...
