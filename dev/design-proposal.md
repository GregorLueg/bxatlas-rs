# Design proposal: bxatlas

Status: draft for discussion, written 2026-12-02. Shape A (section 3) is
built as a PoC; its first numbers, synthetic data on local MinIO, are in
`dev/bench-2026-12-02-synth-100k-minio.md`. Atlas reads, materialise
and a first DuckLake catalogue (section 4) are built.
Everything else is unmeasured.
Statements about Zarr, TileDB-SOMA and anndata come from memory and need
checking against their code before we lean on them.

Builds on the older atlas-scale proposal in
`bixverse-project/proposals/atlas-scale/` (not in this repo). That one was
written against v4. v5 has since landed in `bixverse-sc-data` 0.12.0, so
parts of it are out of date; section 1 says which.

## 1. Goal

Store tens of millions of cells across many datasets on object storage. Query
them remotely, pull a selection down into a local bixverse `SingleCells`
store, run the analysis there. Rust core, Python wrapper, R later through
bixverse.

Carried over from the atlas-scale proposal:

- **Select once remotely, compute many times locally.** HVG, PCA, kNN,
  clustering, DGE all read the data many times. They run on a materialised
  local v5 store. One-pass jobs (atlas-wide QC, one signature across 40M
  cells, pseudobulk) stream from the bucket instead. Both stay: materialise
  writes a plain local v5 store (CSR and CSC) for parameter sweeps, and a
  remote reader behind `SingleCellReading` serves one-pass work across the
  atlas, e.g. AUCell on a user gene set over every cell (section 4).
- **Union feature space.** Each dataset keeps the genes it measured, keyed by
  unversioned Ensembl ID. The atlas universe is the union plus a dataset x
  gene presence matrix, so "not measured" stays distinct from zero. Remap on
  read, never rewrite counts to change the feature space.
- **Cell order.** Sort cells at ingest by user columns (cell type, then
  sample) or, without labels, by a coarse k-means cluster on a few PCs.
  Layout only changes speed, never correctness. No cluster id is stored.
- **Fingerprints.** A content hash per fragment and per object. A missing or
  mismatched fragment is an error, never zeros.

Out of date: every v4 reference, and the header refactor (v5 moved the
offsets into tail sections and dropped the bincode header and the index hash
map). The v5 container (`store/v5.rs`) is now the starting point.

## 2. Experiment layout

```text
<experiment>/
  manifest.json              format version, n_cells, measurements, every
                             object with byte size and xxh3 hash, snapshot id
  obs.parquet                one row per cell: global cell id, sample, donor,
                             QC metrics, annotations, Cell Ontology id
  ms/<measurement>/          one per modality (RNA, ADT, ATAC)
    var.parquet              Ensembl id, symbol, Ensembl release
    cells.bx                 cell-major counts, fragmented (shape A:
                             cells/NNNNNN.bx, one v5 store per shard)
    genes.bx                 gene-major counts (optional, see section 6)
```

Built so far (manifest version 3): h5ad ingest writes `obs.parquet` as the
h5ad obs in cell order (index as `cell_id`, categoricals as strings) and
`var.parquet` as `gene_id` (unversioned Ensembl id, ascending, unique),
`var_index` (the h5ad var name) and the other var columns. Counts are
reordered to match, so local gene `j` is var row `j`. Cells and obs rows
follow the cell order chosen at ingest (section 6, question 7). No
harmonised columns or Ensembl release yet. Readers fetch each table whole
through the experiment's object store (`Experiment::read_table`) and check
size and xxh3 before polars parses it.

The manifest is the only thing a reader must fetch to know what exists. No
bucket listing, ever: listing is slow and eventually consistent on some
stores. One request for the manifest, then range reads.

**Parquet over feather for obs and var.** Parquet gives column pruning and
row-group statistics through range reads, and DuckDB and polars read it off
S3 directly. Feather (Arrow IPC) is faster to open locally but has no
row-group pruning worth the name over HTTP. Feather stays on the table for
the materialised local copy only. Polars on the Python side writes obs and
var (decided 2026-12-03); Rust takes no parquet dependency.

## 3. The binary format

What v5 gets right and we keep: the chunk codec. Per cell: a fixed 32-byte
chunk header, indices delta bit-packed in blocks of 128, counts bit-packed,
lz4 or zstd over the body. Plus the container's evolution story
(`incompat` / `ro_compat` / `compat` bits, required and derived sections).

What v5 gets wrong for the cloud:

- **Open is O(n_cells).** The chunk offsets live in one tail section, 8 bytes
  per cell: 8 MB per 1M cells, 320 MB at 40M, fetched before the first read.
  Locally that's an mmap and nobody cares. Over S3 it's the whole budget.
- **One chunk per cell.** A 1% random subset becomes one range per cell
  unless we coalesce, and coalescing drags in the cells in between.
- **mmap everywhere.** The reader assumes a local file.
- **Compression per cell.** A few KB per zstd frame is small. Fragment-level
  compression might beat it on bytes; unmeasured.

Proposed container:

- Fixed cell count per fragment, set after the bucket sort. Fragment id is
  `cell / n_per_fragment`, pure arithmetic.
- A fragment is a run of v5 chunks plus its own small offset table. Decode a
  fragment with nothing else in hand.
- One object per measurement, fragment directory in the footer: byte range,
  xxh3 hash, bucket and sample histogram per fragment. O(n_fragments), so
  tens of KB, not hundreds of MB.
- Open is two range reads at most: fixed header plus a suffix read of the
  footer. Same trick as parquet, PMTiles, COG and zarr v3 shard indices.
- Reads go through `object_store` with coalesced parallel `get_ranges`,
  behind a private tokio runtime and a `cloud` feature, off by default. The
  public API stays synchronous.
- Materialise is a ranged byte copy of fragments, chunks dropped by cell
  mask without decoding, plus a new offset table. The feature remap applies on
  read in the local store, not at materialise.

Two shapes to settle:

- **(A) v5 file per fragment-sized shard.** Reuse `store/v5.rs` unchanged;
  each shard's O(n_cells) offsets are then only O(n_per_fragment). Many
  objects per experiment, listed in the manifest. Cheapest to build, and
  every shard is a valid local v5 file.
- **(B) One object per measurement.** New container, v5 chunks inside. Fewer
  objects and requests, needs its own reader and writer.

Shape A as built: the manifest lists every shard with byte size, whole-file
xxh3 and where its v5 tail starts. Opening a shard is two range reads (the
128-byte header, then the tail with the offsets, library sizes and per-chunk
checksums). Chunks come through `get_ranges` and are checked against their
xxh3 before decode (`CellChunkIndex` in bixverse-sc-data). The tail is
O(cells per shard), not O(n_fragments): about 0.2 MB per 10k-cell shard.

Fragment target size is unmeasured. Object stores have tens of ms to first
byte and like parallel ranges of a few to tens of MB. CyteArc runs 1 GB
shards with 100 MB inner chunks; the older proposal guessed 10k to 50k cells.
The benchmarks pick it.

## 4. Catalogue across experiments

Agreed 2026-12-03.

**Two layers.** An experiment owns its bytes: immutable once written, the
manifest goes up last and is the commit, readable with no catalogue at all.
The catalogue (DuckLake: metadata in DuckDB, Postgres or MySQL, data in
parquet) owns which experiments exist, snapshots, harmonised cell metadata
and the gene universe. It is an index over the experiments and can be rebuilt
from their manifests and parquet. Removing an experiment is a catalogue
change; its objects are garbage collected later.

**Catalogue tables.**

- `experiments`: id, url, n_cells, snapshot range.
- `shards`: the manifest shard tables, so opening the atlas is one query, not
  one manifest GET per experiment. Manifests on S3 stay the reference.
  Per-shard cell type counts let a query skip shards.
- `cells`: harmonised columns only (cell type ontology id, donor, tissue,
  assay, QC), partitioned by experiment, keyed by `(experiment_id,
  local_row)`. Experiment-specific columns stay in that experiment's
  `obs.parquet` (the CELLxGENE Census split).
- `genes`: the universe, global gene id to unversioned Ensembl id.
- `gene_maps`: per experiment, local gene id to global gene id. Presence is
  derived from it.
- Gene summaries per experiment (nnz, mean, pseudobulk per cell type) for the
  common atlas-wide gene questions without touching counts.

**Cell identity.** The stable key is `(experiment_id, local_row)`, packable
into a `u64`. A dense global index exists only within a pinned snapshot: each
experiment gets a contiguous range, so the map is a prefix sum of length
`n_experiments + 1` (KBs), not a per-cell table (8 B per cell, 320 MB at 40M).
Queries return selections, `(experiment_id, local_row)` sorted by experiment;
the only dense index a user sees is `0..n_selected` of the result.

**Gene identity.** Ingest sorts each experiment's genes by Ensembl id, and
the universe is sorted the same way. Every local to global map is then
monotone: remapping a chunk is one gather and rows stay sorted.

**Rust stays database agnostic.** Python (`duckdb`, polars) and R (`duckdb`)
run the SQL and hand Rust Arrow tables: experiments with their shard tables,
gene maps, selections. Rust holds an `Atlas` with the experiment list, the
cell offset prefix sum and the gene maps, opens experiments lazily, and never
links DuckDB. The experiment loading query is duplicated in both wrappers,
accepted.

**Reads.**

- Materialise: selection in, a plain local v5 store out (CSR and CSC,
  `obs.parquet`, `var.parquet`, `presence.parquet`). Cells from different
  experiments live in different local gene spaces, so chunks are decoded,
  remapped to the union and re-encoded; no byte copy across experiments.
  Re-encode cost is unmeasured. Rust writes the counts and returns the store
  genes; Python writes the parquet. `obs.parquet` leads with `experiment`
  and `local_row`; `presence.parquet` is long form, `experiment` and
  `gene_idx`.
- Remote: `Atlas` implements `SingleCellReading`, built on `Experiment`: map
  indices, group by experiment, read, remap, restore order.
  `dims().total_genes` is the universe size.
- Atlas-wide scoring (AUCell and friends) streams cells per experiment and
  maps the gene set into each experiment's local ids instead of remapping
  every chunk.
- Gene-major per experiment (`genes.bx`) and gene summaries in the catalogue,
  both: summaries for fixed questions, gene-major for a gene in an arbitrary
  cell subset. An atlas-wide gene read is at least one range read per
  experiment.

**Feature space of a materialised store:** the union of the genes measured
by the experiments the selected cells come from (decided 2026-12-03), with a
dataset x gene presence table alongside, so "not measured" stays distinct
from zero.

**Built (2026-12-03), `bxatlas.catalogue.Catalogue`.** Decided: harmonised
cell columns are copied into DuckLake-owned parquet (see question 9); genes
are keyed by unversioned Ensembl id (`experiment_genes`: `experiment_id`,
`gene_idx`, `gene_id`), no integer global gene id, and an atlas builds the
dense sorted union of its experiments at open; `cells` carries
`cell_type_ontology_term_id`, `tissue_ontology_term_id`,
`assay_ontology_term_id`, `donor_id`, `sample_id`, nullable; the atlas still
fetches each manifest, so no `shards` table yet. `register` and `remove` are
one snapshot each. `select(sql)` returns an `Atlas` over the experiments the
cells come from plus dense indices for `materialise`.

Without a catalogue, `bxatlas.Atlas` builds the universe itself: it
reads every experiment's manifest and `var.parquet` and sorts the union of
`gene_id`. Gene metadata of the universe comes from the first experiment, in
atlas order, that measured the gene.

## 5. Fair comparison

Is this worth building over sharded Zarr on S3, which everyone already reads?
That's the question the benchmarks answer, so they have to be fair to Zarr.

Contenders:

- **bxatlas**, shape A and shape B once both exist.
- **anndata Zarr v3 on S3**, sharded, zstd and lz4, read through `zarrs` in
  Rust (no Python overhead, same footing as us) and through zarr-python /
  anndata (what users run).
- **TileDB-SOMA**, optional third.

Rules:

- Same input data for everyone: Parse 1M PBMC, plus a synthetic scale-up to
  tens of millions of cells.
- Same machine, in the bucket's region. Cold cache for every timed run, and
  say so.
- Every contender at its own documented best settings, plus one run with
  matched codec and chunk size so codec and layout effects separate.
- Cell order is part of the setup: run Zarr both in its native order and in
  our ingest order, otherwise we measure the sort, not the format.
- MinIO locally for development. Reported numbers only from real S3.
- Quiet machine, per `AGENTS.md`.

Workloads:

1. Open: time and bytes until the first cell can be read.
2. Random cell subsets: 0.1, 1 and 10 % of cells.
3. Contiguous selection: one cell type under a cell type order.
4. Gene slice: 1 gene, a 200-gene signature.
5. Full scan throughput.
6. Ingest time from h5ad.

Report wall time, bytes transferred, request count, bytes stored per nnz and
peak memory. Every table states machine, region, dataset and versions.

## 6. Open questions

1. Shape A or B (section 3).
2. Fragment size, and fragment-level against per-cell compression.
3. Pre- or post-QC counts in the cold store.
4. Library size over native genes or over the analysis universe.
5. Ontology IDs mandatory at ingest, or allowed missing.
6. Feather or parquet for the materialised local obs.
7. Built 2026-12-03: `ingest_h5ad(cell_order=...)` takes obs columns (e.g.
   cell type then sample), a permutation, or `"auto"`: HVG and 30 PCs on
   50k evenly spaced cells, every cell projected, k-means (k = 32), centroids
   chained by nearest neighbour, source order within a cluster. Layout
   scores at 300k (`dev/bench-2026-12-03-cell-order-300k.md`): auto reads
   4286 MB summed over cell types against 6834 source order and 1011 for a
   cell type sort, and keeps samples nearly local. Open: rare cell types
   gain nothing under auto at any k.
8. Small experiments make tiny shards and request-bound reads. Unmeasured.
9. Answered 2026-12-03 (duckdb 2.0.1): `ducklake_add_data_files` registers
   existing parquet in place, but `ducklake_rewrite_data_files` plus
   `cleanup_old_files` then deletes the registered file. The catalogue
   therefore copies, never registers experiment objects.
10. Re-encode cost at materialise: time it on 300k cells.
