# Design proposal: bxatlas

Status: draft for discussion, written 2026-12-02. Shape A (section 3) is
built as a PoC; its first numbers, synthetic data on local MinIO, are in
`dev/bench-2026-12-02-synth-100k-minio.md`. Everything else is unmeasured.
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
  cells, pseudobulk) stream from the bucket instead. The shape A PoC does
  put a remote cell reader behind `SingleCellReading` (`src/remote.rs`), for
  benchmarking against Zarr; whether it stays is open.
- **Union feature space.** Each dataset keeps the genes it measured, keyed by
  unversioned Ensembl ID. The atlas universe is the union plus a dataset x
  gene presence matrix, so "not measured" stays distinct from zero. Remap on
  read, never rewrite counts to change the feature space.
- **Bucket order.** Sort cells at ingest by a coarse k-means bucket on a few
  PCs, then by sample. Layout only changes speed, never correctness.
  Per-fragment bucket histograms let the query skip fragments.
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
                             QC metrics, annotations, Cell Ontology id, bucket
  ms/<measurement>/          one per modality (RNA, ADT, ATAC)
    var.parquet              Ensembl id, symbol, Ensembl release
    cells.bx                 cell-major counts, fragmented (shape A:
                             cells/NNNNNN.bx, one v5 store per shard)
    genes.bx                 gene-major counts (optional, see section 6)
```

The manifest is the only thing a reader must fetch to know what exists. No
bucket listing, ever: listing is slow and eventually consistent on some
stores. One request for the manifest, then range reads.

**Parquet over feather for obs and var.** Parquet gives column pruning and
row-group statistics through range reads, and DuckDB and polars read it off
S3 directly. Feather (Arrow IPC) is faster to open locally but has no
row-group pruning worth the name over HTTP. Feather stays on the table for
the materialised local copy only.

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

A DuckDB catalogue over the experiments' manifests and parquet: datasets,
samples, cells, features, presence, fragments, gene summaries, snapshots.
Rust receives fragment lists, cell masks and the feature remap, nothing else.
DuckLake against a plain DuckDB file plus parquet is open.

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
  our bucket order, otherwise we measure the sort, not the format.
- MinIO locally for development. Reported numbers only from real S3.
- Quiet machine, per `AGENTS.md`.

Workloads:

1. Open: time and bytes until the first cell can be read.
2. Random cell subsets: 0.1, 1 and 10 % of cells.
3. Contiguous selection: one cell type under bucket order.
4. Gene slice: 1 gene, a 200-gene signature.
5. Full scan throughput.
6. Ingest time from h5ad.

Report wall time, bytes transferred, request count, bytes stored per nnz and
peak memory. Every table states machine, region, dataset and versions.

## 6. Open questions

1. Shape A or B (section 3).
2. Fragment size, and fragment-level against per-cell compression.
3. Gene-major copy: mandatory, optional per dataset, or dropped in favour of
   gene summaries in the catalogue. Doubles cold storage.
4. Pre- or post-QC counts in the cold store.
5. Library size over native genes or over the analysis universe.
6. Ontology IDs mandatory at ingest, or allowed missing.
7. Feather or parquet for the materialised local obs.
