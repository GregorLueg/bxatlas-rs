# Handover: shape A ingest, read and tests

Branch to start from: `main` after
`git merge --ff-only worktree-radiant-snacking-quilt` (repo skeleton, commit
`feat: repo skeleton, agent instructions and design proposal`). Start a new
branch or worktree for this work.

## State

- Root crate `bxatlas-rs` (lib `bxatlas`) compiles, has only
  `src/errors.rs`. Depends on `bixverse-sc-data` 0.12 (crates.io, no default
  features), which has v5.
- `python/` is a maturin stub exposing `__version__`. CI wired for both.
- Design: `dev/design-proposal.md`. Read sections 2, 3 and 6 first.

## Decision taken

Settle shape A against shape B (design section 3) by building A first. A
reuses `store/v5.rs` unchanged: one v5 file per fragment-sized shard, all
shards listed in `manifest.json`. B only gets built if A's numbers say so.

## Task

1. Ingest: local v5 cell store in, experiment directory out:
   `manifest.json` plus `ms/rna/cells/<shard>.bx`, fixed cells per shard
   (a parameter, no default tuned yet), xxh3 hash and byte size per shard in
   the manifest. Bucket sort is out of scope.
2. Read: open an experiment from the manifest, read a cell subset by global
   index into CSR, error on missing shard or hash mismatch. Local paths only.
3. Python: thin wrappers over 1 and 2 in `bxatlas`, beartype, numpy/scipy out.
4. Tests: round trip (every cell read back equals the source), subset across
   shard boundaries, last partial shard, one-shard experiment, missing shard,
   corrupted shard. Rust inline tests plus one pytest per wrapper.

Upstream APIs to read before writing anything (in
`~/.cargo/registry/src/*/bixverse-sc-data-0.12.0/src/store/`):
`writer.rs` (`CellGeneSparseWriter::new`, `write_cell_chunk`,
`write_compressed_cell_chunks`, `finalise`), `reader.rs`
(`ParallelSparseReader::new`, `read_cells_parallel`), `v5.rs`
(`peek_store_info`, `verify_store`). Copying already compressed chunks
without decoding (`write_compressed_cell_chunks`) is the path to prefer.

## Open decisions (Gregor's)

1. Who writes `obs.parquet` / `var.parquet`: Rust (adds the `parquet`
   crate) or Python (polars). Ask before picking.
2. Input formats beyond a v5 store (h5ad needs the `h5` feature and HDF5).
3. Manifest schema: draft it in the PR, don't treat it as final.

## After this

Shape A against MinIO: requests and bytes for open, 1 % random subset,
contiguous selection. Then decide whether B is worth building.
