# Handover: cell order at ingest, merged with bench-real-data

From Gregor's session 4. Follows `2026-12-03-atlas-materialise-python.md`.

## Branch

- `worktree-staged-skipping-trinket`. `origin/bench-real-data` (Mi's S3
  runs) is merged in, so the branch fast-forwards from it.

## State

- bixverse-rs comes from the GitHub branch `feat-gene-chunk-index` through a
  `[patch.crates-io]` in both `Cargo.toml`s. Further upstream changes go on
  that branch, one release for all of them.
- Cell order at ingest. `bxatlas.ingest_h5ad(..., cell_order=...)` takes
  `None` (source order), a permutation array, obs column names (stable sort,
  nulls last) or `"auto"`. Rust: `ingest_store(src, out, cps, cell_order,
  gene_order)`, which permutes into a temp store first, and
  `h5ad_to_store`. The Rust `ingest_h5ad` is gone.
- `"auto"` (`src/order.rs`, cargo feature `order`, on in the wheel): HVG VST
  on 50k evenly spaced cells, 30 PCs (10 when the rank is too low), every
  cell projected, k-means with k = 32 by default, centroids chained by
  nearest neighbour, source order within a cluster. No cluster id is written
  to obs.
- Layout scores on dejong 300k: `dev/bench-2026-12-03-cell-order-300k.md`,
  script `benchmarks/layout.py`. Auto at k = 32 reads 4286 MB summed over
  cell types against 6834 for source order and 1011 for an annotation sort,
  and keeps samples nearly local (1171 against 1011). Rare types gain
  nothing at any k.
- Merge: Mi's `IoStats` now counts every GET of the reworked reader:
  manifest, tables, shard and gene store header and tail, cell chunks, gene
  chunks and readahead (bytes of a readahead that is never used still
  count).
- Tests: Rust 27 with `--features order`, Python 21. clippy, fmt, ruff, ty
  clean.

## Open decisions (Gregor's)

1. Rare types under auto: try bixverse `fast_clusters` (k-means, then
   Leiden), or sort by sample first and run auto within each sample. Both
   unmeasured; `benchmarks/layout.py` scores either without a re-ingest.
2. Whether `fast_clusters` or anything else needs bixverse-rs changes, to
   go on `feat-gene-chunk-index` before the release.

## Out of date

- AGENTS.md: the `order` feature, `h5ad_to_store` and the split ingest
  flow.
- `dev/design-proposal.md` question 7 still says cell order is not built.

## Next step

Decide 1, then score the chosen variant with `benchmarks/layout.py` at
300k.
