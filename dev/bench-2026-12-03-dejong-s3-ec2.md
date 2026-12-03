# Benchmark: shape A against anndata Zarr v3 and TileDB-SOMA on AWS S3, dejong2026 snRNA, 100k and all 972k cells

First runs on real S3, read from an EC2 instance in the bucket's region.
Same data, contenders and workloads as
`dev/bench-2026-12-02-dejong-real-data-minio.md`, plus the first full-size
Zarr and TileDB baseline. All four contenders matched their h5ad on the 1 %
random subset before timing, at both sizes.

## Setup

- Machine: EC2 `r5.2xlarge`, eu-west-2, Intel Xeon Platinum 8259CL at
  2.5 GHz, 8 vCPUs, 62 GiB, Ubuntu 22.04, kernel 6.8.0-1070-aws. Credentials
  from the instance role.
- Storage: S3 bucket `cosyne-public-processed-data` (eu-west-2), prefix
  `gbm/bxatlas-bench/`. Same region as the instance.
- Source: `dejong2026_snrna.h5ad` (bx466 annotate step, v1), counts-only
  copies made with `benchmarks/make_subset.py`:
  - 100k cells, seed 42: 247,327,058 nnz. The same cells as the MinIO run;
    stored sizes match it to the byte.
  - All 972,533 cells: 2,407,786,246 nnz, 36,407 genes.
- Code: bxatlas commit `3c0e03a`, `bixverse-sc-data` 0.13.0 (crates.io),
  `object_store` 0.14.2. 10k and 50k cells per shard.
- Zarr: `adata.write_zarr`, anndata 0.13.4 defaults (Zarr v3, one shard per
  array, zstd level 0). At full size `indices` and `indptr` are int64.
  Read through `ad.io.sparse_dataset` on zarr-python 3.4.2 with an obstore
  0.12.1 `S3Store`.
- TileDB-SOMA: `tiledbsoma.io.from_h5ad`, tiledbsoma 2.3.0 defaults (pinned
  in `benchmarks/tiledb/`).
- Each timed run is a fresh process, 3 reps, medians. Every reader reads in
  batches of 50,000 cells, one batch after another.
- Traffic: AWS has no server-side trace. Requests and bytes are counted by
  the bxatlas reader itself (`Experiment.io_stats`); none for Zarr and
  TileDB. At 100k the client counts equal the MinIO server counts of the
  earlier run in every row, so the two methods agree.
- Quiet machine: nothing else ran on the instance during the runs; load
  average 0.00 when the environment was recorded afterwards.

## Results, 100k cells

MiB fetched counts what the store returned, coalescing gaps included. Peak
RSS is in MiB, as in the earlier reports. ‡: at the memory floor, see
Caveats.

| workload | contender | open s | read s | requests | MiB fetched | peak RSS MB |
|---|---|---|---|---|---|---|
| open | bxatlas_10000 | 0.095 | 0.065 | 4 | 0.2 | 269 ‡ |
| open | bxatlas_50000 | 0.094 | 0.080 | 4 | 1.2 | 269 ‡ |
| open | zarr | 0.106 | 0.179 | - | - | 269 ‡ |
| open | tiledb | 0.511 | 0.197 | - | - | 231 ‡ |
| rand_0.1 | bxatlas_10000 | 0.100 | 0.200 | 93 | 16.4 | 269 ‡ |
| rand_0.1 | bxatlas_50000 | 0.101 | 0.330 | 76 | 17.0 | 269 ‡ |
| rand_0.1 | zarr | 0.110 | 0.629 | - | - | 269 ‡ |
| rand_0.1 | tiledb | 0.496 | 1.854 | - | - | 2391 |
| rand_1 | bxatlas_10000 | 0.093 | 0.494 | 78 | 246.8 | 375 |
| rand_1 | bxatlas_50000 | 0.093 | 0.520 | 55 | 249.3 | 375 |
| rand_1 | zarr | 0.096 | 1.487 | - | - | 541 |
| rand_1 | tiledb | 0.493 | 3.515 | - | - | 5158 |
| rand_10 | bxatlas_10000 | 0.101 | 0.728 | 31 | 320.9 | 774 |
| rand_10 | bxatlas_50000 | 0.094 | 2.057 | 7 | 321.2 | 784 |
| rand_10 | zarr | 0.099 | 2.868 | - | - | 1548 |
| rand_10 | tiledb | 0.503 | 5.266 | - | - | 5568 |
| contig_1 | bxatlas_10000 | 0.097 | 0.140 | 4 | 3.4 | 269 ‡ |
| contig_1 | bxatlas_50000 | 0.094 | 0.141 | 4 | 4.3 | 269 ‡ |
| contig_1 | zarr | 0.098 | 0.353 | - | - | 269 ‡ |
| contig_1 | tiledb | 0.501 | 0.272 | - | - | 309 |
| full | bxatlas_10000 | 0.093 | 3.761 | 31 | 321.2 | 3491 |
| full | bxatlas_50000 | 0.088 | 6.481 | 7 | 321.2 | 3356 |
| full | zarr | 0.096 | 13.536 | - | - | 7359 |
| full | tiledb | 0.508 | 15.376 | - | - | 6431 |

Stored: bxatlas 321.2 MiB (1.362 B/nnz), Zarr 461.0 MiB (1.955 B/nnz),
TileDB-SOMA 458.6 MiB (1.944 B/nnz).

## Results, all 972,533 cells

| workload | contender | open s | read s | requests | MiB fetched | peak RSS MB |
|---|---|---|---|---|---|---|
| open | bxatlas_10000 | 0.096 | 0.069 | 4 | 0.3 | 1227 ‡ |
| open | bxatlas_50000 | 0.095 | 0.101 | 4 | 1.2 | 1227 ‡ |
| open | zarr | 0.111 | 0.237 | - | - | 1227 ‡ |
| open | tiledb | 0.743 | 0.286 | - | - | 244 ‡ |
| rand_0.1 | bxatlas_10000 | 0.096 | 1.246 | 880 | 152.8 | 1227 ‡ |
| rand_0.1 | bxatlas_50000 | 0.092 | 0.849 | 720 | 155.7 | 1227 ‡ |
| rand_0.1 | zarr | 0.111 | 1.706 | - | - | 1227 ‡ |
| rand_0.1 | tiledb | 0.670 | 16.523 | - | - | 6456 |
| rand_1 | bxatlas_10000 | 0.090 | 3.820 | 833 | 2269.9 | 2768 |
| rand_1 | bxatlas_50000 | 0.095 | 3.086 | 615 | 2295.2 | 2827 |
| rand_1 | zarr | 0.106 | 10.099 | - | - | 2482 |
| rand_1 | tiledb | 0.693 | 30.056 | - | - | 7165 |
| rand_10 | bxatlas_10000 | 0.095 | 7.167 | 296 | 3120.7 | 4413 |
| rand_10 | bxatlas_50000 | 0.099 | 7.788 | 62 | 3125.7 | 4453 |
| rand_10 | zarr | 0.103 | 33.248 | - | - | 8652 |
| rand_10 | tiledb | 0.678 | 48.392 | - | - | 9528 |
| contig_1 | bxatlas_10000 | 0.099 | 0.605 | 7 | 31.8 | 1227 ‡ |
| contig_1 | bxatlas_50000 | 0.089 | 0.769 | 4 | 32.5 | 1227 ‡ |
| contig_1 | zarr | 0.102 | 2.002 | - | - | 1337 |
| contig_1 | tiledb | 0.679 | 1.806 | - | - | 1217 |
| full | bxatlas_10000 | 0.094 | 38.860 | 295 | 3126.7 | 19664 |
| full | bxatlas_50000 | 0.094 | 69.474 | 61 | 3126.7 | 20402 |
| full | zarr | 0.107 | 140.290 | - | - | 24675 |
| full | tiledb | 0.701 | 158.254 | - | - | 24079 |

| contender | stored | B/nnz | ingest s |
|---|---|---|---|
| bxatlas, 10k cells per shard | 3.05 GiB | 1.362 | 84.0 |
| bxatlas, 50k cells per shard | 3.05 GiB | 1.362 | 83.6 |
| Zarr | 4.03 GiB | 1.799 | 56.5 |
| TileDB-SOMA | 4.35 GiB | 1.940 | 2512.7 |

Ingest times are not comparable, see Caveats.

## Speed-up of bxatlas (10k cells per shard) in read time

| workload | S3, 100k: over Zarr / TileDB | S3, 972k: over Zarr / TileDB | MinIO, 100k: over Zarr / TileDB |
|---|---|---|---|
| full | 3.6x / 4.1x | 3.6x / 4.1x | 6.9x / 9.2x |
| rand_10 | 3.9x / 7.2x | 4.6x / 6.8x | 5.1x / 18.3x |
| rand_1 | 3.0x / 7.1x | 2.6x / 7.9x | 4.7x / 20.2x |
| rand_0.1 | 3.1x / 9.3x | 1.4x / 13.3x | 3.3x / 20.2x |
| contig_1 | 2.5x / 1.9x | 3.3x / 3.0x | 3.0x / 3.8x |

The MinIO column comes from a different machine (M3 Pro laptop, loopback),
so it changes storage and machine at once.

## What the numbers say

- bxatlas is the fastest contender on every workload on real S3, at both
  sizes. On a full scan of all 972k cells it reads 62 M nnz/s against 17 for
  Zarr and 15 for TileDB (38.9 s against 140.3 and 158.3 s), and peaks at
  19,664 MiB against 24,675 and 24,079 MiB. The result itself (u32 counts
  and indices) is 18,370 MiB, so bxatlas peaks about 1.3 GiB above it.
- The lead is smaller than on MinIO (3.6x Zarr on `full` against 6.9x)
  because every contender now pays network time.
- Storage: bxatlas stores 24 % less than Zarr and 30 % less than TileDB at
  full size. Zarr's B/nnz drops from 1.96 to 1.80 at full size despite int64
  indices; not investigated.
- Random reads fetch far more than they need. At full size `rand_1` needs
  about 32.5 MB of encoded cells and fetches 2,270 MiB, 73 times as much;
  `rand_10` fetches the whole store. Chunk ranges less than 1 MiB apart are
  merged into one request, gap included (`object_store` default). bxatlas is
  still 2.6 to 3.3x faster than Zarr on `rand_1`.
- Shard size: 10k cells per shard won `full` (38.9 against 69.5 s),
  `rand_10` and `contig_1`; 50k won `rand_1` (3.1 against 3.8 s) and
  `rand_0.1` (0.85 against 1.25 s) at full size. At 100k, 10k won or tied
  everything.
- Full-scan throughput is low for the instance: 80 MiB/s at 10k and
  45 MiB/s at 50k cells per shard. A hypothesis, not timed: the readers go
  through 50,000-cell batches one after another, and each shard is fetched as
  one large request, so a 50k-cell batch over 50k-cell shards is a single
  GET of about 160 MiB, then a decode, with no overlap. The request counts
  fit this (61 at 50k: manifest, 2 per shard for the index, 1 per shard for
  the chunks). Zarr and TileDB read in the same batches.
- TileDB at its defaults is the slowest on all but `contig_1`, needs 0.5 to
  0.7 s just to open, and took 42 min to ingest the full set.

## Caveats

- Peak RSS has a floor. On Linux `ru_maxrss` survives `execve`, so each
  reader starts at the peak of the process that launched it: `run.py` for
  bxatlas and Zarr (269 MB at 100k, 1227 MB at full size, where it holds
  the backed h5ad and the verification read), `uv run` for TileDB. Values
  at the floor (‡) mean "no more than this", not the reader's peak. Values
  well above it are the reader's own.
- No traffic counts for Zarr and TileDB on S3.
- Ingest times are distorted by the page cache: the first contender read the
  h5ad from disk, later ones from memory (bxatlas at 100k: 21 s for the
  first shard size, 9 s for the second). TileDB's 42 min is long enough not
  to depend on that.
- Every contender at its defaults only. No matched codec and chunk run, no
  `zarrs` reader, no TileDB tuning, no gene slices.
- `contig_1` is the middle 1 % of cells, not one cell type in bucket order.
- One instance type, one run per size; no repeat on a second day.

## Next

1. Time the fetch and decode stages of a `full` batch, then decide whether
   to split large ranges into parallel requests or overlap batches.
2. Choose a coalescing gap for S3 instead of the 1 MiB default, measured on
   `rand_1` and `rand_0.1`.
3. Count traffic for Zarr and TileDB (S3 server access logs), and fix the
   peak RSS floor (measure in a process started without the parent's peak).
4. Settle the shard size after 1 and 2; today's split depends on both.
