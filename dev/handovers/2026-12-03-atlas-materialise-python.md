# Handover: atlas, materialise and the Python layer

## Branch

- `worktree-staged-skipping-trinket`, 33 commits on `main`, fast-forwards.
- Upstream: `bixverse-sc-data` 0.13.1 (`CellChunkIndex::decode_gene_chunks`)
  is not on crates.io. An untracked `.cargo/config.toml` patches it to a
  local bixverse-rs checkout, branch `feat-gene-chunk-index`; the lockfiles
  record that path. Kept on purpose until the release.

## State

- Gene path and cell fetch tuned. HVG on 300k cells: fs 0.85 s, MinIO
  ~1.7 s, with 20 ms latency ~2.35 s; bit-identical to local.
- Manifest v3: `obs` and per-measurement `var` tables with size and xxh3.
  Older builds refuse v3 manifests.
- Ingest (`bxatlas.ingest_h5ad`): Python writes `obs.parquet` and
  `ms/rna/var.parquet` with polars from the upstream h5ad frame reader.
  Genes sorted by unversioned Ensembl id (`gene_id`), counts reordered to
  match (one extra decode and encode pass, unmeasured). Categoricals stored
  as strings, so obs from different experiments concatenates.
- `bxatlas.Atlas(urls)`: union gene space built from each experiment's
  `var.parquet`, read through `Experiment::read_table` (size and xxh3
  checked). `read_cells`, `read_genes`.
- `bxatlas.materialise`: local bixverse store over the union of the genes
  the selected experiments measured, plus `obs.parquet` (`experiment`,
  `local_row`, obs columns), `var.parquet` and `presence.parquet`
  (`experiment`, `gene_idx`).
- Tests: Rust 23, Python 12, clippy, ruff, ty clean.

## Open

1. Bench experiments in MinIO are pre-v3; re-ingest before `run.py`
   (verification now maps columns through `var_index`).
2. Real-S3 numbers, unmeasured.
3. Cost of the gene reorder pass at ingest, unmeasured.

## Next

Gregor picks: re-ingest and rerun the benchmarks, or start the catalogue
(DuckLake, `dev/design-proposal.md` section 4).
