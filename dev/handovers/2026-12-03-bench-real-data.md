# Handover: first benchmarks on real data

From Mi's session:
Follows `2026-12-02-bxatlas-poc-takeover.md`, whose next step 1 (the real
h5ad through `prepare.py` and `run.py`) is done.

## Branch

- `bench-real-data`, stacked on `feat-first-prototype`. Rebase onto it if
  the stack moves.

## State

- Results: `dev/bench-2026-12-02-dejong-real-data-minio.md`. dejong2026
  snRNA (972,533 cells, 2.41e9 nnz, raw counts in `X`) at 100k and 300k
  cells with all four contenders, and all cells with bxatlas only. Every
  contender matched its h5ad in every run. Local MinIO, machine not quiet:
  development numbers.
- New `benchmarks/make_subset.py`: counts-only random cell subset of a CSR
  h5ad, read block by block (300k cells in about 2 min, under 2.2 GB).
- `prepare.py --contender`: builds only some contenders. The Zarr writer
  loads the whole h5ad into memory, so full dejong cannot be built for Zarr
  on an 18 GB machine. `run.py` lists Zarr only if it was built.
- Environment: MinIO from Homebrew core (`brew install minio minio-mc`); the
  `minio/stable` tap returns HTTP 410. MinIO runs as a plain process from
  this checkout's `benchmarks/data/minio`, still holding the 300k and full
  copies; local copies are in `benchmarks/data/`.

## Open decisions (Gregor's)

1. Shard size: at 300k, 10k cells per shard beat 50k on `full`, `rand_10`
   and `rand_1`; at 972k the result is mixed and was measured under
   different load. Still for real S3.
2. Shape A against B: A holds on real counts, 1.36 B/nnz against 1.96 for
   Zarr, 7 to 9x faster than Zarr on a full scan.

## Known problem

- Request and byte counts from `mc admin trace` are truncated once a run
  makes about 160 S3 calls (rows marked † in the results). MinIO only; the
  bxatlas reader now counts its own traffic, so it does not depend on the
  trace. Cause not established.

## Update: real S3 on EC2

- Results: `dev/bench-2026-12-03-dejong-s3-ec2.md`. All four contenders on
  S3 from an `r5.2xlarge` in eu-west-2, quiet machine, 100k and all 972k
  cells. bxatlas fastest on every workload at both sizes; full scan at 972k
  3.6x Zarr, 4.1x TileDB. Data on S3 under
  `s3://cosyne-public-processed-data/gbm/bxatlas-bench/`.
- New: `run.py` and `prepare.py` target AWS S3 (`--prefix`, `--bucket
  s3://...`); the bxatlas reader counts its own requests and bytes
  (`Experiment.io_stats`). Client and MinIO server counts agree at 100k.

## Next

1. Time fetch and decode of one `full` batch: full-scan throughput is
   80 MiB/s, and whole-shard single GETs over sequential 50k-cell batches are
   the untested suspect.
2. Pick a coalescing gap for S3 instead of the 1 MiB default: `rand_1`
   fetches 73 times the bytes it needs.
3. Traffic for Zarr and TileDB on S3; peak RSS without the inherited floor.
4. Shard size (Gregor's) after 1 and 2.
