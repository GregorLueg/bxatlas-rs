# Handover: shape A PoC and benchmark harness

For Mi (and her agents), taking over from Gregor's session.

## Branches

- bxatlas: `worktree-quirky-sparking-blanket`, fast-forwards onto `main`
  (`git merge --ff-only worktree-quirky-sparking-blanket`). Once merged, work
  from `main`.
- bixverse-rs: `feat-bxatlas-seacell-fix`, commit `18f8b8d` adds
  `store/chunk_index.rs` (`CellChunkIndex`: decode v5 cell chunks fetched by
  byte range, xxh3 checked) and `v5_tail_start` in `store/v5.rs`. Not
  released. Gregor is cutting 0.12.1 from that branch (also carries a
  SEACells fix).
- Both `Cargo.toml`s (root and `python/`) carry a `[patch.crates-io]` to
  that bixverse-rs checkout, relative to a worktree under
  `.claude/worktrees/`. From the main checkout or CI the path is wrong. Drop
  the patch and bump to `bixverse-sc-data = "0.12.1"` once it is out; CI
  fails until then.

## State

- Format, shape A (design section 3): `manifest.json` plus
  `ms/rna/cells/NNNNNN.bx`, each shard a plain v5 store. Manifest has per
  shard size, xxh3 and tail offset. `src/manifest.rs`, `src/ingest.rs`
  (v5 store or h5ad in, `h5` feature), `src/remote.rs` (`Experiment`, reads
  over `object_store`, S3 behind `cloud`, implements `SingleCellReading` for
  cell reads only). 10 Rust tests, 6 pytest.
- Python: `bxatlas.Experiment(url).read_cells(idx) -> scipy CSR`,
  `bxatlas.ingest_h5ad(...)`. Build with `uv run maturin develop --release`
  in `python/`.
- Benchmarks: `benchmarks/README.md` is the protocol and setup (MinIO and
  toxiproxy from Homebrew). Contenders: bxatlas at 10k and 50k cells per
  shard, anndata Zarr v3 defaults, TileDB-SOMA defaults. Every contender is
  checked against the h5ad before timing.
- Results so far, synthetic 100k cells on local MinIO at 0 and 20 ms
  latency: `dev/bench-2026-12-02-synth-100k-minio.md`. bxatlas is ahead of
  Zarr and TileDB on every workload there; none of it is real S3 or real
  data yet.
- MinIO and toxiproxy run as plain processes, not services: start them as
  in `benchmarks/README.md` after a reboot. MinIO data lives in
  `benchmarks/data/minio` of the worktree that ran it; on a fresh checkout
  rerun `prepare.py`.
- Not built: `obs.parquet`, `var.parquet`, gene-major reads, catalogue,
  materialise, shape B.

## Open decisions (Gregor's unless he hands them over)

1. Shape A against B: A's numbers are in; B only if they say so.
2. Shard size (10k against 50k cells): 50k needs fewer requests, 10k is
   slightly faster on random reads at 20 ms latency. Settle on real S3.
3. Who writes `obs.parquet` / `var.parquet` (Rust parquet crate or polars).
4. Whether the remote `SingleCellReading` reader stays, or reads only go
   through materialise (design section 1 said no remote reader).

## Next

1. The real h5ad through `prepare.py` and `run.py` (small case first).
2. Real S3 in-region for numbers that count; MinIO is development only.
3. Missing from the protocol: `zarrs` reader, matched codec and chunk run,
   gene slices, cold server cache.
