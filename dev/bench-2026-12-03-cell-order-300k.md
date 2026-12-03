# Benchmark: cell order at ingest, dejong 300k

What a metadata selection would read under each cell layout. Scored on the
cell permutation alone (`benchmarks/layout.py`), no ingest and no reads, so
the numbers do not depend on machine load.

## Setup

- Data: `dejong_300k.h5ad` (300k cells, source order, which is by sample).
  Labels joined by cell name from `dejong2026_snrna.h5ad`: `cell_type_l1`
  (9 values), `author_cell_type` (18), `sample_id` (57).
- 10k cells per shard. Bytes estimated: chunk size = cell nnz x 1.362 B/nnz
  (measured shard density), ranges within a shard merged across gaps up to
  1 MB as `remote.rs` does. Sum over the label's values; the whole store is
  about 1011 MB, so 1011 means every selection reads only its own cells.
- Layouts: native, random, sorted by `[cell_type_l1, sample_id]`, and auto
  (HVG VST top 2000 on 50k cells, 30 PCs, every cell projected, k-means,
  centroids chained by nearest neighbour, native order within a cluster).

## Estimated MB read, summed over values

| layout | cell_type_l1 | author_cell_type | sample_id |
|---|---|---|---|
| random | 8224 | 16266 | 48956 |
| native | 6834 | 9242 | 1011 |
| sorted | 1011 | 5708 | 1011 |
| auto k=9 | 4534 | 5153 | 1026 |
| auto k=16 | 4398 | 4965 | 1070 |
| auto k=32 | 4286 | 4687 | 1171 |
| auto k=64 | 4105 | 4383 | 1504 |
| auto k=128 | 3970 | 4027 | 1901 |
| auto k=548 (sqrt N) | 3717 | 3618 | 5399 |
| auto k=2192 (4 sqrt N) | 3576 | 3317 | 9757 |

Rare types at any k: pericyte about 600 MB against 37 ideal, endothelial
about 480 against 11, B/plasma about 255 against 4; native reads 878, 633
and 263.

## What the numbers say

- An annotation sort is exact for its own column and keeps sample locality
  as the second key. Use it when labels exist.
- Auto beats native 1.5 to 2.8x on cell type queries. Large k scatters
  samples (5 to 10x), small k keeps them within 1.0 to 1.2x. Default set to
  k = 32.
- Auto does not help rare types: k-means folds them into large clusters.
- Auto order took 3.1 to 3.9 s at 300k for any k. Not an announced timing
  run, loaded machine.
