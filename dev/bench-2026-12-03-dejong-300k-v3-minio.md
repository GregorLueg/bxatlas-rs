# Benchmark: dejong 300k after manifest v3, local MinIO, 0 and 20 ms

Rerun of the 300k rows in `dev/bench-2026-12-02-dejong-real-data-minio.md`
after the tuned cell fetch, manifest v3 and gene ordering at ingest, with
the trace fixed. Development numbers: local MinIO, warm server page cache,
and not a quiet machine (Teams call with camera, a VM; load average 7 to 22).

## Setup

- Machine: Apple M1 Max, 10 cores, 64 GB, macOS 26.6.2. MinIO
  `RELEASE.2025-10-15T17-29-55Z` on loopback. 20 ms run: toxiproxy
  downstream latency toxic in front of MinIO.
- Data: `make_subset.py --n-cells 300000 --seed 42` of
  `dejong2026_snrna.h5ad`, 742,136,587 nnz, 36,407 genes (already sorted by
  id, so ingest skipped the reorder pass).
- bxatlas: branch `worktree-staged-skipping-trinket`, `bixverse-sc-data`
  0.13.1 from the local `feat-gene-chunk-index` checkout, `object_store`
  0.14.2. Zarr: anndata 0.13.4 defaults, zarr-python 3.4.2, obstore 0.12.1.
  TileDB-SOMA 2.3.0 defaults.
- Fresh process per timed run, 3 reps, medians. Every contender's 1 % read
  matched the h5ad before timing.
- Trace fix: `run.py` piped `mc admin trace` and only drained it after the
  reader exited. The pipe filled at 64 KiB (about 170 calls at 380 B per
  JSON line), `mc` blocked and MinIO dropped events. It now writes to a
  file. Request and byte counts below are complete.

## Ingest and storage

| contender | ingest s | stored MB |
|---|---|---|
| bxatlas 10k cells per shard | 9.0 | 1743 (cells 964, genes.bx 703) |
| bxatlas 50k cells per shard | 8.7 | 1743 |
| Zarr | 9.0 | 1465 |
| TileDB-SOMA | 243.4 | 1440 |

Cell shards stay at 1.362 B/nnz. `genes.bx` (the gene-major copy, new since
the Dec 2 run) adds 0.984 B/nnz.

Gene reorder pass at ingest, bxatlas 10k, 2 reps alternating, identity
permutation forced through the decode and encode pass: 10.2 s without,
13.7 s with (+3.5 s).

## Reads, 0 ms

| workload | contender | open s | read s | requests | MB sent | peak RSS MB |
|---|---|---|---|---|---|---|
| open | bxatlas_10000 | 0.002 | 0.005 | 4 | 0.2 | 81 |
| open | bxatlas_50000 | 0.002 | 0.009 | 4 | 1.2 | 82 |
| open | zarr | 0.006 | 0.023 | 11 | 1.4 | 125 |
| open | tiledb | 0.033 | 0.074 | 55 | 14.3 | 211 |
| rand_0.1 | bxatlas_10000 | 0.002 | 0.130 | 273 | 46.2 | 163 |
| rand_0.1 | bxatlas_50000 | 0.002 | 0.135 | 224 | 46.8 | 169 |
| rand_0.1 | zarr | 0.011 | 0.383 | 335 | 194.7 | 320 |
| rand_0.1 | tiledb | 0.048 | 2.589 | 168 | 1225.2 | 6545 |
| rand_1 | bxatlas_10000 | 0.002 | 1.019 | 288 | 695.7 | 1055 |
| rand_1 | bxatlas_50000 | 0.003 | 1.175 | 225 | 703.7 | 1200 |
| rand_1 | zarr | 0.006 | 2.422 | 174 | 1206.9 | 1412 |
| rand_1 | tiledb | 0.062 | 5.205 | 196 | 1370.2 | 9504 |
| rand_10 | bxatlas_10000 | 0.004 | 1.664 | 195 | 962.0 | 2640 |
| rand_10 | bxatlas_50000 | 0.003 | 2.832 | 136 | 963.4 | 3063 |
| rand_10 | zarr | 0.007 | 3.883 | 104 | 1395.3 | 5157 |
| rand_10 | tiledb | 0.053 | 9.087 | 193 | 1370.6 | 10160 |
| contig_1 | bxatlas_10000 | 0.002 | 0.054 | 5 | 9.9 | 299 |
| contig_1 | bxatlas_50000 | 0.002 | 0.054 | 5 | 10.8 | 302 |
| contig_1 | zarr | 0.006 | 0.158 | 11 | 15.7 | 553 |
| contig_1 | tiledb | 0.048 | 0.224 | 55 | 16.8 | 662 |
| full | bxatlas_10000 | 0.010 | 3.416 | 195 | 963.7 | 6748 |
| full | bxatlas_50000 | 0.003 | 3.589 | 136 | 963.7 | 7172 |
| full | zarr | 0.013 | 10.354 | 119 | 1397.3 | 15097 |
| full | tiledb | 0.057 | 20.479 | 200 | 1411.3 | 18544 |

## Reads, 20 ms

| workload | contender | open s | read s | requests | MB sent | peak RSS MB |
|---|---|---|---|---|---|---|
| open | bxatlas_10000 | 0.024 | 0.060 | 4 | 0.2 | 81 |
| open | bxatlas_50000 | 0.024 | 0.064 | 4 | 1.2 | 82 |
| open | zarr | 0.030 | 0.195 | 11 | 1.4 | 125 |
| open | tiledb | 0.558 | 0.147 | 55 | 14.3 | 211 |
| rand_0.1 | bxatlas_10000 | 0.025 | 0.281 | 273 | 46.2 | 158 |
| rand_0.1 | bxatlas_50000 | 0.025 | 0.275 | 224 | 46.8 | 164 |
| rand_0.1 | zarr | 0.032 | 0.858 | 335 | 194.7 | 317 |
| rand_0.1 | tiledb | 0.617 | 4.689 | 168 | 1225.2 | 6581 |
| rand_1 | bxatlas_10000 | 0.027 | 1.975 | 288 | 695.7 | 1002 |
| rand_1 | bxatlas_50000 | 0.026 | 2.134 | 225 | 703.7 | 1050 |
| rand_1 | zarr | 0.028 | 3.910 | 174 | 1206.9 | 1394 |
| rand_1 | tiledb | 0.602 | 7.285 | 196 | 1370.2 | 8340 |
| rand_10 | bxatlas_10000 | 0.027 | 3.048 | 195 | 962.0 | 2499 |
| rand_10 | bxatlas_50000 | 0.025 | 2.893 | 136 | 963.4 | 3044 |
| rand_10 | zarr | 0.029 | 6.193 | 104 | 1395.3 | 5100 |
| rand_10 | tiledb | 0.602 | 11.431 | 193 | 1370.6 | 10638 |
| contig_1 | bxatlas_10000 | 0.025 | 0.116 | 5 | 9.9 | 301 |
| contig_1 | bxatlas_50000 | 0.024 | 0.105 | 5 | 10.8 | 301 |
| contig_1 | zarr | 0.029 | 0.324 | 11 | 15.7 | 556 |
| contig_1 | tiledb | 0.561 | 0.306 | 55 | 16.8 | 662 |
| full | bxatlas_10000 | 0.030 | 5.194 | 195 | 963.7 | 6672 |
| full | bxatlas_50000 | 0.027 | 5.378 | 136 | 963.7 | 7277 |
| full | zarr | 0.036 | 12.618 | 119 | 1397.3 | 15059 |
| full | tiledb | 0.579 | 23.152 | 200 | 1411.3 | 20457 |

## What the numbers say

- Ranking unchanged: bxatlas is 2 to 3x Zarr and 4 to 6x TileDB on every
  read workload, at 0 and 20 ms.
- With the trace complete, a 1 % random read pulls 72 % of the bxatlas store
  (696 of 964 MB) and 86 % of Zarr. Range coalescing (1 MB gap) turns
  scattered cells into near-full shard reads. The Dec 2 counts for this row
  were truncated (317 MB).
- `full` peaks at 6.7 GB RSS for bxatlas against 15 GB for Zarr; the reader
  builds the whole 742M nnz CSR in memory, so most of that is the result.
- Not comparable to the Dec 2 wall times: different machine (M3 Pro there)
  and a loaded one here. Zarr `full` is 10.4 s here against 16.3 s there,
  bxatlas 3.4 s against 1.9 s; not explained, rerun quiet before reading
  anything into it.
