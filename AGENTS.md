# Agent instructions

Read by Claude Code (via `CLAUDE.md`), Codex and other agents that honour
`AGENTS.md`. Humans are welcome too. Two people work on this repo, each with
their own agents, so assume someone else is changing things in parallel.

## What this repo is

bxatlas is atlas-scale, cloud-first storage for single cell counts: a
TileDB-SOMA equivalent built on the bixverse v5 chunk codec. Tens of millions
of cells on object storage (S3), selected remotely, materialised locally for
analysis. This is high-performance code. Every byte read from the bucket and
every request counts.

Structure (shape A PoC: ingest with cell order, atlas reads, materialise
and a DuckLake catalogue):

- `src/`: the Rust core, crate `bxatlas-rs`, lib `bxatlas`.
  `manifest.rs` (experiment manifest), `ingest.rs` (`h5ad_to_store`
  converts an h5ad to a local v5 store, behind the `h5` feature;
  `ingest_store` permutes cells and genes if asked and writes the sharded
  experiment), `order.rs` (data-driven cell order: HVG, PCA, k-means,
  behind the `order` feature), `remote.rs` (cell and gene reads over
  `object_store`, S3 behind the `cloud` feature, implements
  `SingleCellReading`, counts requests and bytes), `atlas.rs` (many
  experiments as one over the union gene space, `materialise` into a local
  bixverse store). Errors in `src/errors.rs`, one enum.
- `python/`: the PyO3 wrapper (`bxatlas._bxatlas`, built with `cloud`, `h5`
  and `order`) and the thin `bxatlas` Python package over it (`Experiment`,
  `Atlas`, `ingest_h5ad`, `materialise`, and `bxatlas.catalogue` behind the
  `catalogue` extra). `ingest_h5ad` validates obs and var, picks the cell
  order (`None`, a permutation, obs columns or `"auto"`) and writes obs and
  var before Rust writes the manifest that hashes them. Python writes every
  parquet file with polars; Rust takes no parquet dependency. Its own cargo
  workspace root, so a root `cargo test` never compiles pyo3.
- `benchmarks/`: fair comparisons against other storage, Zarr on S3 first.
  The protocol is in `benchmarks/README.md`. Read it before running anything.
- `dev/`: design proposals and agent handovers, see `dev/README.md`. The
  current design under discussion is `dev/design-proposal.md`.
- Upstream: bixverse-rs. `bixverse-sc-data` owns the v5 chunk codec, the
  local `SingleCells` store and the h5ad obs / var reader; `bixverse-sc` and
  `bixverse-core` (optional, `order` feature) the HVG, PCA and k-means.
  Codec bugs get fixed there, not patched over here. Both `Cargo.toml`s ask
  for 0.13.1, which carries `CellChunkIndex::decode_gene_chunks` and is not
  on crates.io yet. Until it is, a `[patch.crates-io]` in both `Cargo.toml`s
  points every bixverse crate at the bixverse-rs GitHub branch
  `feat-gene-chunk-index`. Further upstream changes go on that branch, one
  release for all of them.

The on-disk layout of an experiment, still open for discussion. Shape A
(built) shards the cell-major counts into plain v5 stores. Genes are sorted
by unversioned Ensembl id at ingest, so local gene `j` is row `j` of
`var.parquet`. Cells are stored in the order chosen at ingest and
`obs.parquet` follows it. Manifest version 3 lists every object, parquet
included, with size and xxh3:

```text
<experiment>/
  manifest.json
  obs.parquet
  ms/<measurement>/var.parquet
  ms/<measurement>/cells/000000.bx, 000001.bx, ...
  ms/<measurement>/genes.bx
```

A materialised store (`bxatlas.materialise`) is a plain local bixverse
store over the union of the genes its experiments measured:
`counts_cells.bin`, `counts_genes.bin`, `obs.parquet`, `var.parquet` and
`presence.parquet` (which experiment measured which store gene).

## Commands

```bash
cargo build && cargo test --features order
cargo fmt --check && cargo clippy --features order --all-targets -- -D warnings

cd python
uv sync                           # environment, dev group included
uv run maturin develop --release  # build the extension into the venv
uv run pytest
uv run ruff check . && uv run ruff format --check .
uv run ty check
```

HDF5: the Python bindings build libhdf5 from source (`hdf5-static`), so
they need cmake 3.26 or newer, not an installed HDF5 (Ubuntu 22.04 ships
3.22; `uv tool install cmake` gets a current one). The first build takes
about a minute longer. The root crate's `h5` feature links a system libhdf5
instead (found via `HDF5_DIR` or pkg-config); default features need neither.

Python: 3.11 to 3.14. uv picks the newest Python it can find, and h5py has no
wheel for 3.15, so a fresh machine needs `uv python pin 3.13` in `python/`
before `uv sync`.

## Style guides

Read the matching guide before writing or reviewing code:

- Rust: [.claude/skills/rust-style/SKILL.md](.claude/skills/rust-style/SKILL.md)
- Python: [.claude/skills/python-style/SKILL.md](.claude/skills/python-style/SKILL.md)

Heavy work goes to Rust. Python validates inputs, calls into Rust and hands
back polars frames or numpy arrays. No numerics in Python.

## How to write code here

### Decision ladder

Before writing anything, walk down this list and stop at the first yes:

1. Does this need to exist? No: skip it (YAGNI).
2. Does the stdlib do it? Use it.
3. Does a native platform feature do it? Use it.
4. Does an installed dependency (or upstream bixverse-rs) do it? Use it.
5. Is it one line? Write one line.
6. Only then: the minimum that works.

### Rules

- KISS. No needless abstraction, no helpers that wrap one call, no being
  clever for its own sake.
- No Java. No trait or class hierarchies for their own sake, no
  `*Manager`, `*Factory`, `*Service`, no builder for a struct with three
  fields. Plain functions and flat data first; a trait earns its place when
  there are two real implementations.
- Write only the code the task asks for. No speculative options, scaffolding
  or tests nobody asked for. Doc comments are not optional, see the style guides.
- Validate inputs once, at the boundary. Don't check the same thing in both
  Python and Rust.
- Comments are rare: gotchas, invariants, non-obvious decisions. Never
  narrate the code, never leave tombstones for removed code. Delete dead code
  outright.
- If a docstring and the function body disagree, the body wins: fix the
  docstring.
- Don't guess APIs or signatures. Read the source (including the upstream
  crate in `~/.cargo/registry`) or ask. If a file is truncated or the task is
  unclear, ask.
- `pub` Rust items and public Python names may be used by other packages. Ask
  before removing them.
- Don't touch `README.md` or `CHANGELOG.md` unless asked. If a change alters
  behaviour, API, format or performance, say which docs are now out of date.
- Measure before claiming. Nothing is faster, fixed or working until a
  number or a passing test says so. Don't name a bottleneck before the stages
  are timed. Reference values from R or Python come from running them, never
  from memory.
- British English everywhere: `normalise`, `behaviour`, `serialise`.
- No emojis. No em dashes as punctuation.

### Format changes

The bytes on disk outlive the code. Any change to the container, the
manifest schema or a section layout needs a version or compatibility bit,
a round-trip test, and a note in the PR on what an older reader does with the
new file.

## Working together

- One branch (or worktree) per task. Never push to `main`, never merge, never
  publish or bump versions unless asked. The humans review and merge.
- Commit once the change builds and its tests pass. One-line messages, no
  body: `feat: ...`, `fix: ...`, `refactor: ...`, `docs: ...`, `test: ...`,
  `bench: ...`.
- Before planning, before each commit and before handing back, check `main`
  for drift (`git log --oneline HEAD..main`) and rebase if it moved. On
  conflicts, stop and ask.
- Handing work to another session or the other person: write
  `dev/handovers/YYYY-MM-DD-<topic>.md` (branch, state, open decisions, next
  step). Short.
- Benchmarks only count on a quiet machine. Announce a timing run to the
  other sessions on the machine, run nothing heavy during someone else's run,
  and mark numbers from an overlapping run as suspect.
