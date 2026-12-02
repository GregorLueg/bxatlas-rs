# Benchmarks

Fair comparisons of bxatlas against other ways of putting single cell counts
on object storage. The full reasoning is in `dev/design-proposal.md`,
section 5. This is the contract.

## Layout

```text
benchmarks/
  <contender>/        one directory per contender: bxatlas, zarr, tiledb
    *.py              standalone uv scripts, dependencies inline (PEP 723)
  data/               inputs, never committed
  results/            raw outputs, never committed
```

Run a script with `uv run benchmarks/<contender>/<script>.py`. Results worth
keeping go into the PR description or `dev/`, as tables.

## Rules

- Same input data for everyone: Parse 1M PBMC, plus a synthetic scale-up.
- Same machine, in the bucket's region. Cold cache for every timed run.
- Each contender at its own documented best settings, plus one run with
  matched codec and chunk size.
- Cell order is part of the setup. Run Zarr in its native order and in our
  bucket order.
- MinIO for development only. Reported numbers come from real S3.
- Quiet machine: announce the run to other sessions, nothing heavy in
  parallel, mark overlapping runs as suspect.

## Workloads

1. Open: time and bytes until the first cell can be read.
2. Random cell subsets: 0.1, 1 and 10 % of cells.
3. Contiguous selection: one cell type under bucket order.
4. Gene slice: 1 gene, a 200-gene signature.
5. Full scan throughput.
6. Ingest time from h5ad.

## Report

Wall time, bytes transferred, request count, bytes stored per nnz, peak
memory. Every table states machine, region, dataset and versions.
