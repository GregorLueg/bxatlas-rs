# Benchmark: shape A against anndata Zarr v3 and TileDB-SOMA, synthetic 100k, local MinIO

First PoC numbers. Development runs only: local MinIO, warm server page
cache, once without and once with 20 ms of added latency per response.
Numbers that count have to come from real S3 (see `benchmarks/README.md`).

## Setup

- Machine: Apple M1 Max, 10 cores, 64 GB, macOS. MinIO on the same machine
  (`RELEASE.2025-10-15T17-29-55Z`, Homebrew), loopback. Latency run: toxiproxy
  in front of MinIO, 20 ms downstream latency toxic, no jitter.
- Data: `make_synthetic.py --n-cells 100000 --n-genes 20000 --mean-nnz 1200
  --seed 42`. 136,252,241 nnz. Log-normal library sizes, Zipf-like genes,
  geometric counts. Synthetic, so compression says little about real data.
- bxatlas: shape A, one v5 store per shard, 10k and 50k cells per shard,
  `bixverse-sc-data` 0.12.0 plus the `CellChunkIndex` commit `18f8b8d` on
  `feat-bxatlas-seacell-fix`. Read through `object_store` 0.14 (1 MB range
  coalescing, 10 parallel ranges per `get_ranges`, 16 shards in flight).
- Zarr: `adata.write_zarr` at anndata 0.13.4 defaults: Zarr v3, auto-sharding
  (one shard for `data` and `indices`), chunks of 133,059 elements, zstd
  level 0. Read through `ad.io.sparse_dataset` on zarr-python 3.4.2 with an
  obstore 0.12.1 `S3Store`, so the HTTP client is the same Rust crate.
- TileDB-SOMA: `tiledbsoma.io.from_h5ad` at tiledbsoma 2.3.0 defaults
  (written with anndata 0.12, see `benchmarks/tiledb/write.py`). Read with
  `X["data"].read(coords=(rows,))`, a slice for contiguous rows, then CSR.
  TileDB's own S3 client.
- Each timed run is a fresh process. 3 reps, medians. Requests and bytes from
  `mc admin trace` on the server. Every contender's 1 % read was checked
  against the h5ad before timing. Quiet machine, other sessions held.

## Results, no added latency

| workload | contender | open s | read s | requests | MB sent | peak RSS MB |
|---|---|---|---|---|---|---|
| open | bxatlas_10000 | 0.001 | 0.003 | 4 | 0.2 | 57 |
| open | bxatlas_50000 | 0.002 | 0.004 | 4 | 1.1 | 58 |
| open | zarr | 0.004 | 0.010 | 10 | 0.7 | 120 |
| open | tiledb | 0.018 | 0.013 | 37 | 5.1 | 187 |
| rand_0.1 | bxatlas_10000 | 0.002 | 0.029 | 74 | 24.8 | 91 |
| rand_0.1 | bxatlas_50000 | 0.002 | 0.028 | 57 | 25.3 | 90 |
| rand_0.1 | zarr | 0.004 | 0.088 | 83 | 70.1 | 178 |
| rand_0.1 | tiledb | 0.019 | 0.341 | 54 | 225.8 | 1814 |
| rand_1 | bxatlas_10000 | 0.001 | 0.072 | 33 | 158.2 | 246 |
| rand_1 | bxatlas_50000 | 0.001 | 0.089 | 9 | 160.1 | 249 |
| rand_1 | zarr | 0.004 | 0.321 | 33 | 270.6 | 416 |
| rand_1 | tiledb | 0.019 | 0.751 | 60 | 262.8 | 3144 |
| rand_10 | bxatlas_10000 | 0.002 | 0.108 | 31 | 163.3 | 466 |
| rand_10 | bxatlas_50000 | 0.001 | 0.102 | 7 | 163.5 | 466 |
| rand_10 | zarr | 0.004 | 0.631 | 12 | 280.3 | 1077 |
| rand_10 | tiledb | 0.019 | 1.418 | 60 | 262.8 | 3526 |
| contig_1 | bxatlas_10000 | 0.001 | 0.008 | 4 | 1.8 | 89 |
| contig_1 | bxatlas_50000 | 0.001 | 0.009 | 4 | 2.7 | 90 |
| contig_1 | zarr | 0.004 | 0.033 | 10 | 3.4 | 196 |
| contig_1 | tiledb | 0.020 | 0.044 | 37 | 5.5 | 275 |
| full | bxatlas_10000 | 0.002 | 0.373 | 31 | 163.6 | 1852 |
| full | bxatlas_50000 | 0.002 | 0.401 | 7 | 163.6 | 1740 |
| full | zarr | 0.004 | 2.030 | 34 | 280.6 | 5360 |
| full | tiledb | 0.018 | 3.333 | 62 | 268.0 | 5133 |

## Results, 20 ms latency per response

| workload | contender | open s | read s | requests | MB sent | peak RSS MB |
|---|---|---|---|---|---|---|
| open | bxatlas_10000 | 0.023 | 0.046 | 4 | 0.2 | 56 |
| open | bxatlas_50000 | 0.023 | 0.047 | 4 | 1.1 | 58 |
| open | zarr | 0.026 | 0.119 | 10 | 0.7 | 120 |
| open | tiledb | 0.440 | 0.097 | 37 | 5.1 | 188 |
| rand_0.1 | bxatlas_10000 | 0.023 | 0.082 | 74 | 24.8 | 90 |
| rand_0.1 | bxatlas_50000 | 0.023 | 0.112 | 57 | 25.3 | 89 |
| rand_0.1 | zarr | 0.026 | 0.347 | 83 | 70.1 | 174 |
| rand_0.1 | tiledb | 0.455 | 0.512 | 54 | 225.8 | 1894 |
| rand_1 | bxatlas_10000 | 0.023 | 0.140 | 33 | 158.2 | 246 |
| rand_1 | bxatlas_50000 | 0.023 | 0.177 | 9 | 160.1 | 248 |
| rand_1 | zarr | 0.026 | 0.514 | 33 | 270.6 | 421 |
| rand_1 | tiledb | 0.438 | 0.941 | 60 | 262.8 | 3146 |
| rand_10 | bxatlas_10000 | 0.023 | 0.177 | 31 | 163.3 | 465 |
| rand_10 | bxatlas_50000 | 0.023 | 0.208 | 7 | 163.5 | 467 |
| rand_10 | zarr | 0.026 | 0.733 | 12 | 280.3 | 1106 |
| rand_10 | tiledb | 0.474 | 1.652 | 60 | 262.8 | 3527 |
| contig_1 | bxatlas_10000 | 0.023 | 0.051 | 4 | 1.8 | 89 |
| contig_1 | bxatlas_50000 | 0.023 | 0.053 | 4 | 2.7 | 90 |
| contig_1 | zarr | 0.026 | 0.144 | 10 | 3.4 | 196 |
| contig_1 | tiledb | 0.456 | 0.125 | 37 | 5.5 | 276 |
| full | bxatlas_10000 | 0.023 | 0.497 | 31 | 163.6 | 1849 |
| full | bxatlas_50000 | 0.023 | 0.509 | 7 | 163.6 | 1740 |
| full | zarr | 0.026 | 2.302 | 34 | 280.6 | 5632 |
| full | tiledb | 0.428 | 3.562 | 62 | 268.0 | 5918 |

Workloads: `open` reads cell 0; `rand_x` is a sorted random x % of cells
(seed 42); `contig_1` is 1 % of cells from the middle; `full` is every cell.
Requests include the manifest (bxatlas) or the metadata files (Zarr,
TileDB). `read s` excludes `open s`.

Stored: bxatlas 171.5 MB (1.26 B/nnz) at both shard sizes, Zarr 294.0 MB
(2.16 B/nnz), TileDB-SOMA 276.3 MB (2.03 B/nnz). Ingest from h5ad was not
timed in a quiet window; ignore it.

## What the numbers say

- 20 ms latency adds roughly a constant per contender. bxatlas: 0.02 s on
  open (one round trip, the manifest) and 0.04 to 0.12 s on read, the time
  of 2 to 6 round trips. Zarr: 0.02 s on open, 0.1 to 0.3 s on read. TileDB:
  0.42 s on open alone, the time of about 21 round trips for 37 requests.
- TileDB at its defaults pulls 226 MB for a 0.1 % random subset, nearly the
  whole array. bxatlas 25 MB, Zarr 70 MB.
- 50k-cell shards: fewer requests, but 0.03 to 0.04 s slower than 10k under
  latency on random reads. Cause not measured; not settled at this size.

## Caveats

- From 1 % random upwards bxatlas and Zarr pull almost the whole dataset:
  `object_store` merges ranges less than 1 MB apart, so a 1 % subset becomes
  whole-shard reads. Only `rand_0.1` is a selective read.
- Opening a shard fetches its whole v5 tail (offsets, library sizes,
  checksums): about 0.2 MB per 10k-cell shard, 1.1 MB per 50k-cell shard.
- Loopback bandwidth is effectively unlimited, so bytes sent cost nothing in
  time here. On S3 they will.
- Warm server page cache, against the "cold cache" rule.
- Every contender at its defaults only. No matched codec and chunk run, no
  `zarrs` reader, no TileDB tuning (tile extents, capacity), no gene slices.

## Next

1. The real h5ad through `prepare.py` and `run.py`.
2. Real S3 in-region.
