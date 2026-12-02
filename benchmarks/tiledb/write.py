# /// script
# requires-python = ">=3.11,<3.14"
# dependencies = [
#     "tiledbsoma==2.3.0",
#     "anndata<0.13",
#     "click>=8",
#     "beartype>=0.19",
# ]
# ///
"""Write an h5ad as a TileDB-SOMA experiment at tiledbsoma's defaults.

Writes to a local directory; `prepare.py` mirrors it to the bucket with the
other contenders. Relative member URIs, so the copy opens from S3.

anndata is pinned below 0.13: 0.13 lists X as `layers[None]`, which
tiledbsoma 2.3.0 tries to write as a layer named None and fails.
"""

from pathlib import Path

import click
import tiledbsoma.io
from beartype import beartype

MEASUREMENT = "RNA"


@click.command()
@click.option("--h5ad", type=click.Path(path_type=Path, exists=True), required=True)
@click.option("--out", type=click.Path(path_type=Path), required=True)
@beartype
def main(h5ad: Path, out: Path) -> None:
    """Ingest `h5ad` into a new SOMA experiment at `out`."""
    tiledbsoma.io.from_h5ad(str(out), h5ad, MEASUREMENT, use_relative_uri=True)


if __name__ == "__main__":
    main()
