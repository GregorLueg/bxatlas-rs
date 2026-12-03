# Benchmark: shape A on real data (dejong2026 snRNA), 100k, 300k and all 972k cells, local MinIO

First runs on real counts. Development runs only: local MinIO, warm server
page cache, no added latency, a machine that was not quiet. They answer two
questions: does the synthetic ranking hold on real data, and does bxatlas
ingest and read a ~1M-cell atlas on an 18 GB laptop. Numbers that count
still have to come from real S3 (see `benchmarks/README.md`).

## Setup

- Machine: Apple M3 Pro, 11 cores, 18 GB, macOS 27.2. MinIO on the same
  machine (`RELEASE.2025-10-15T17-29-55Z`, Homebrew core formula; the
  `minio/stable` tap returns HTTP 410), loopback, no latency toxic.
- Source: `dejong2026_snrna.h5ad` (bx466 annotate step, v1). 972,533 cells,
  36,407 genes, 2,407,786,246 nnz. Raw counts in `X` (CSR, float32,
  integer-valued in the values checked, gzip). No `raw`, no layers.
- Subsets: `benchmarks/make_subset.py`, random cells (seed 42) kept in
  source order, counts only (X plus cell and gene names, uncompressed h5ad).
  Counts only, because Zarr and TileDB would otherwise also store obs (75
  columns) and obsm, which bxatlas does not. Rows spot-checked against the
  source.
  - 100k cells: 247,327,058 nnz (2,473 nnz per cell). Written in 98 s,
    2.2 GB peak RSS.
  - 300k cells: 742,136,587 nnz. Written in 123 s, 2.0 GB peak RSS.
- bxatlas: shape A, `bixverse-sc-data` 0.13.0 from GitHub
  `feat-bxatlas-seacell-fix` at `5c868a8`, `object_store` 0.14.2. 10k and
  50k cells per shard.
- Zarr: `adata.write_zarr`, anndata 0.13.4 defaults (Zarr v3, one shard per
  array, zstd level 0; `data` chunks of 241,531 elements at 100k and 181,186
  at 300k). Read through `ad.io.sparse_dataset` on zarr-python 3.4.2 with an
  obstore 0.12.1 `S3Store`.
- TileDB-SOMA: `tiledbsoma.io.from_h5ad`, tiledbsoma 2.3.0 defaults.
- Each timed run is a fresh process, 3 reps, medians. Every contender's read
  of the 1 % random subset was checked against its h5ad before timing; all
  passed in all three runs.

## Results, 100k cells, all contenders

Load average 4 to 8 during the run (Zoom, Chrome, Microsoft Defender).

| workload | contender | open s | read s | requests | MB sent | peak RSS MB |
|---|---|---|---|---|---|---|
| open | bxatlas_10000 | 0.014 | 0.006 | 4 | 0.2 | 57 |
| open | bxatlas_50000 | 0.003 | 0.008 | 4 | 1.2 | 59 |
| open | zarr | 0.016 | 0.014 | 10 | 0.8 | 121 |
| open | tiledb | 0.068 | 0.035 | 40 | 10.8 | 203 |
| rand_0.1 | bxatlas_10000 | 0.003 | 0.043 | 93 | 16.4 | 87 |
| rand_0.1 | bxatlas_50000 | 0.003 | 0.032 | 76 | 17.0 | 86 |
| rand_0.1 | zarr | 0.008 | 0.144 | 113 | 78.1 | 198 |
| rand_0.1 | tiledb | 0.026 | 0.869 | 74 | 373.2 | 1517 |
| rand_1 | bxatlas_10000 | 0.003 | 0.092 | 78 | 246.8 | 376 |
| rand_1 | bxatlas_50000 | 0.003 | 0.095 | 55 | 249.3 | 364 |
| rand_1 | zarr | 0.007 | 0.433 | 54 | 417.2 | 565 |
| rand_1 | tiledb | 0.020 | 1.860 | 82 | 457.1 | 1758 |
| rand_10 | bxatlas_10000 | 0.010 | 0.185 | 31 | 320.9 | 828 |
| rand_10 | bxatlas_50000 | 0.002 | 0.179 | 7 | 321.2 | 845 |
| rand_10 | zarr | 0.012 | 0.948 | 42 | 460.3 | 1852 |
| rand_10 | tiledb | 0.040 | 3.394 | 82 | 457.5 | 2331 |
| contig_1 | bxatlas_10000 | 0.003 | 0.019 | 4 | 3.4 | 113 |
| contig_1 | bxatlas_50000 | 0.003 | 0.020 | 4 | 4.3 | 115 |
| contig_1 | zarr | 0.006 | 0.057 | 10 | 5.4 | 259 |
| contig_1 | tiledb | 0.021 | 0.072 | 40 | 8.5 | 351 |
| full | bxatlas_10000 | 0.011 | 1.056 | 31 | 321.2 | 3086 |
| full | bxatlas_50000 | 0.004 | 0.995 | 7 | 321.2 | 2530 |
| full | zarr | 0.020 | 7.324 | 46 | 460.7 | 4064 |
| full | tiledb | 0.041 | 9.734 | 83 | 465.8 | 3979 |

Stored: bxatlas 321.2 MiB (1.362 B/nnz) at both shard sizes, Zarr
461.0 MiB (1.955 B/nnz), TileDB-SOMA 458.6 MiB (1.944 B/nnz).

## Results, 300k cells, all contenders

Load average about 4 to 6. Traffic marked † is truncated, see Caveats.

| workload | contender | open s | read s | requests | MB sent | peak RSS MB |
|---|---|---|---|---|---|---|
| open | bxatlas_10000 | 0.002 | 0.004 | 4 | 0.2 | 57 |
| open | bxatlas_50000 | 0.002 | 0.005 | 4 | 1.2 | 59 |
| open | zarr | 0.005 | 0.012 | 11 | 1.4 | 123 |
| open | tiledb | 0.030 | 0.029 | 55 | 14.3 | 213 |
| rand_0.1 | bxatlas_10000 | 0.011 | 0.135 | 161 † | 20.8 † | 136 |
| rand_0.1 | bxatlas_50000 | 0.003 | 0.089 | 160 † | 28.7 † | 136 |
| rand_0.1 | zarr | 0.021 | 0.237 | 168 † | 98.3 † | 328 |
| rand_0.1 | tiledb | 0.033 | 2.646 | 137 | 884.7 | 1805 |
| rand_1 | bxatlas_10000 | 0.013 | 0.239 | 158 † | 317.2 † | 901 |
| rand_1 | bxatlas_50000 | 0.003 | 0.292 | 159 † | 546.3 † | 856 |
| rand_1 | zarr | 0.018 | 1.148 | 165 † | 1091.7 † | 1206 |
| rand_1 | tiledb | 0.059 | 4.511 | 137 | 778.2 | 3131 |
| rand_10 | bxatlas_10000 | 0.009 | 0.365 | 91 | 962.0 | 2088 |
| rand_10 | bxatlas_50000 | 0.003 | 0.521 | 19 | 963.4 | 1718 |
| rand_10 | zarr | 0.032 | 3.095 | 114 | 1394.9 | 3722 |
| rand_10 | tiledb | 0.053 | 10.369 | 137 | 774.2 | 3741 |
| contig_1 | bxatlas_10000 | 0.003 | 0.032 | 4 | 9.9 | 235 |
| contig_1 | bxatlas_50000 | 0.002 | 0.030 | 4 | 10.8 | 235 |
| contig_1 | zarr | 0.017 | 0.138 | 11 | 15.7 | 541 |
| contig_1 | tiledb | 0.025 | 0.186 | 55 | 16.8 | 663 |
| full | bxatlas_10000 | 0.011 | 1.884 | 91 | 963.7 | 4892 |
| full | bxatlas_50000 | 0.003 | 2.829 | 19 | 963.7 | 4002 |
| full | zarr | 0.024 | 16.345 | 119 | 1397.3 | 6060 |
| full | tiledb | 0.054 | 26.212 | 137 | 777.1 | 6566 |

Stored: bxatlas 963.7 MiB (1.362 B/nnz) at both shard sizes, Zarr
1397.5 MiB (1.974 B/nnz), TileDB-SOMA 1373.6 MiB (1.941 B/nnz). Peak RSS of
`prepare.py` (Zarr in memory) 4.9 GB.

## Results, all 972,533 cells, bxatlas only

Ingested straight from the source h5ad (counts in `X`, obs and obsm ignored
by bxatlas), one shard size at a time. `full` not run, see below.

| shard size | shards | bytes | B/nnz | ingest s | peak RSS GB |
|---|---|---|---|---|---|
| 10k cells | 98 | 3,278,590,070 | 1.362 | 24.6 | 4.0 |
| 50k cells | 20 | 3,278,553,039 | 1.362 | 31.3 | 3.8 |

Peak RSS is for the whole `prepare.py` process. The two shard sizes were
timed in separate runs a few minutes apart: load average about 6 falling to
3 for 10k, 6 to 10 for 50k. Compare them with that in mind; `rand_0.1` at
50k ranged from 0.20 to 0.73 s across reps.

| workload | contender | open s | read s | requests | MB sent | peak RSS MB |
|---|---|---|---|---|---|---|
| open | bxatlas_10000 | 0.003 | 0.004 | 4 | 0.3 | 57 |
| open | bxatlas_50000 | 0.003 | 0.006 | 4 | 1.2 | 59 |
| rand_0.1 | bxatlas_10000 | 0.002 | 0.161 | 160 † | 18.3 † | 300 |
| rand_0.1 | bxatlas_50000 | 0.006 | 0.316 | 160 † | 45.0 † | 195 |
| rand_1 | bxatlas_10000 | 0.003 | 1.520 | 160 † | 18.1 † | 1202 |
| rand_1 | bxatlas_50000 | 0.002 | 1.248 | 158 † | 154.3 † | 1251 |
| rand_10 | bxatlas_10000 | 0.003 | 1.713 | 159 † | 1600.3 † | 2573 |
| rand_10 | bxatlas_50000 | 0.005 | 2.316 | 62 | 3125.7 | 2557 |
| contig_1 | bxatlas_10000 | 0.002 | 0.073 | 7 | 31.8 | 653 |
| contig_1 | bxatlas_50000 | 0.002 | 0.065 | 4 | 32.5 | 595 |

### Why only bxatlas at full size

- Memory. `X` of the full file is about 19 GB in memory (2.41e9 nnz at 4 B
  data plus 4 B indices). The Zarr contender is written from an in-memory
  AnnData (`prepare.py` reads the whole h5ad; anndata 0.13.4 also writes each
  sparse array whole even from a backed file), so it cannot be built on an
  18 GB machine. The `full` read workload builds the whole matrix in each
  reader process, so it was dropped for bxatlas too. TileDB's `from_h5ad`
  memory use was not measured; it was left out with Zarr so the run stays a
  single-contender ingest and read test.
- What it shows: bxatlas ingest streams. 2.41e9 nnz (past the 2^31 int32
  limit) ingest in 25 to 31 s at no more than 4.0 GB peak, and a
  10 % random read of 97k cells needs 2.6 GB. The local laptop is not the limit for bxatlas; it is for the
  Zarr baseline as `prepare.py` builds it.

## Against the synthetic run

Synthetic: `dev/bench-2026-12-02-synth-100k-minio.md` (100k cells,
136.3M nnz, M1 Max, quiet machine). bxatlas at 10k cells per shard.

| measure | synthetic 100k | dejong 100k | dejong 300k |
|---|---|---|---|
| B/nnz: bxatlas / Zarr / TileDB | 1.26 / 2.16 / 2.03 | 1.36 / 1.96 / 1.94 | 1.36 / 1.97 / 1.94 |
| `full` speed-up over Zarr / TileDB | 5.4x / 8.9x | 6.9x / 9.2x | 8.7x / 13.9x |
| `full` M nnz/s: bxatlas / Zarr / TileDB | 365 / 67 / 41 | 234 / 34 / 25 | 394 / 45 / 28 |
| `rand_1` speed-up over Zarr | 4.5x | 4.7x | 4.8x |
| `rand_10` speed-up over Zarr | 5.8x | 5.1x | 8.5x |
| `rand_0.1` speed-up over Zarr | 3.0x | 3.3x | 1.8x |
| `full` peak RSS, bxatlas / Zarr | 0.35 | 0.76 | 0.81 |

## What the numbers say

- The ranking from synthetic data holds on real counts, and bxatlas's lead
  on bulk reads grows with size: 8.7x Zarr and 13.9x TileDB on a full scan
  at 300k.
- Synthetic data overstated compression. bxatlas stores 30 % less than Zarr
  on real counts (1.36 against 1.96 B/nnz), not 42 %. bxatlas B/nnz is the
  same at 100k, 300k and 972k.
- TileDB at its defaults is the slowest on every workload and at 300k pulls
  about 880 MB for a 0.1 % random subset.
- Shard size: at 300k, 10k cells per shard beat 50k on `full` (1.88 against
  2.83 s), `rand_10` and `rand_1`; 50k won `rand_0.1`. At 100k they were
  within noise. At 972k, 10k won `rand_0.1` and `rand_10` (1.71 against
  2.32 s), 50k won `rand_1`, under different machine load. Not settled; real
  S3 decides.
- Memory: bxatlas still peaks below Zarr and TileDB on `full`, but the gap
  is much smaller than on synthetic data. Not explained.

## Caveats

- Request and byte counts are truncated once a run makes about 160 S3
  calls: every such row sits at 158 to 168 requests and varies between reps,
  while rows below about 120 requests are identical across reps. At 972k,
  `rand_1` reports 18.1 MB, less than the encoded counts of its 9,725 cells
  (about 33 MB). Cause not established; `mc admin trace` dropping events or
  the 1 s settle time in `run.py` are candidates. Rows marked † are lower
  bounds. Wall times and verification do not depend on the trace.
- Not a quiet machine (load average 3 to 8 from Zoom, Chrome and Microsoft
  Defender). Read times are indicative; ingest times especially so, since
  Defender scans new files.
- Warm server page cache and loopback bandwidth; bytes cost no time here.
- TileDB sends less than it stores on `full` at 300k (777 MB against
  1374 MiB) but more on `rand_0.1` (885 MB). Not investigated.
- From 1 % random upwards bxatlas and Zarr pull most of their store
  (`object_store` merges ranges less than 1 MB apart), as in the synthetic
  run.
- `contig_1` is the middle 1 % of cells, not one cell type in bucket order.
  No gene slices, no matched codec and chunk run, no `zarrs` reader.

## Next

1. Count requests and bytes client side, or fix the trace, before any number
   from a large run is quoted for traffic.
2. Rerun 300k on a quiet machine.
3. Real S3 in-region on a machine with 64 GB or more, which also allows a
   full-size Zarr and TileDB baseline.
