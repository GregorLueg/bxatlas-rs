# Benchmark: shape A against anndata Zarr v3, synthetic 100k, local MinIO

First PoC numbers. Development run only: local MinIO, no added latency, warm
server page cache. Reported numbers have to come from real S3 (see
`benchmarks/README.md`).

## Setup

- Machine: Apple M1 Max, 10 cores, 64 GB, macOS. MinIO on the same machine
  (`RELEASE.2025-10-15T17-29-55Z`, Homebrew), loopback, no latency injection.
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
- Each timed run is a fresh process. 3 reps, medians. Requests and bytes from
  `mc admin trace` on the server. Every contender's 1 % read was checked
  against the h5ad before timing. Quiet machine, other sessions notified.

## Results

| workload | contender | open s | read s | requests | MB sent | peak RSS MB |
|---|---|---|---|---|---|---|
| open | bxatlas_10000 | 0.002 | 0.003 | 4 | 0.2 | 57 |
| open | bxatlas_50000 | 0.002 | 0.004 | 4 | 1.1 | 58 |
| open | zarr | 0.004 | 0.011 | 10 | 0.7 | 120 |
| rand_0.1 | bxatlas_10000 | 0.001 | 0.031 | 74 | 24.8 | 92 |
| rand_0.1 | bxatlas_50000 | 0.001 | 0.030 | 57 | 25.3 | 90 |
| rand_0.1 | zarr | 0.004 | 0.087 | 83 | 70.1 | 181 |
| rand_1 | bxatlas_10000 | 0.002 | 0.071 | 33 | 158.2 | 246 |
| rand_1 | bxatlas_50000 | 0.001 | 0.087 | 9 | 160.1 | 249 |
| rand_1 | zarr | 0.004 | 0.318 | 33 | 270.6 | 421 |
| rand_10 | bxatlas_10000 | 0.002 | 0.103 | 31 | 163.3 | 466 |
| rand_10 | bxatlas_50000 | 0.001 | 0.103 | 7 | 163.5 | 467 |
| rand_10 | zarr | 0.004 | 0.603 | 12 | 280.3 | 1076 |
| contig_1 | bxatlas_10000 | 0.001 | 0.007 | 4 | 1.8 | 89 |
| contig_1 | bxatlas_50000 | 0.001 | 0.009 | 4 | 2.7 | 90 |
| contig_1 | zarr | 0.004 | 0.032 | 10 | 3.4 | 197 |
| full | bxatlas_10000 | 0.002 | 0.355 | 31 | 163.6 | 1850 |
| full | bxatlas_50000 | 0.001 | 0.361 | 7 | 163.6 | 1741 |
| full | zarr | 0.004 | 1.925 | 34 | 280.6 | 5186 |

Workloads: `open` reads cell 0; `rand_x` is a sorted random x % of cells
(seed 42); `contig_1` is 1 % of cells from the middle; `full` is every cell.
Requests include the manifest (bxatlas) or the metadata files (Zarr).

Stored: bxatlas 171.5 MB (1.26 B/nnz) at both shard sizes, Zarr 294.0 MB
(2.16 B/nnz). Ingest from h5ad was not timed in a quiet window; ignore it.

## Caveats

- No latency, so request count costs next to nothing here. These numbers
  mostly measure decode, not how each format copes with S3 time to first byte.
- From 1 % random upwards both formats pull almost the whole dataset:
  `object_store` merges ranges less than 1 MB apart, so a 1 % subset becomes
  whole-shard reads. Only `rand_0.1` is a selective read.
- Opening a shard fetches its whole v5 tail (offsets, library sizes,
  checksums): about 0.2 MB per 10k-cell shard, 1.1 MB per 50k-cell shard.
- Warm server page cache, against the "cold cache" rule.
- Zarr runs at its defaults only. No matched codec and chunk run, no `zarrs`
  reader, no gene slices yet.

## Next

1. Latency injection (toxiproxy) or real S3, so request count shows up.
2. The real h5ad through `prepare.py` and `run.py`.
