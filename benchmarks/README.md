# Benchmarks

Fair comparisons of bxatlas against other ways of putting single cell counts
on object storage. The full reasoning is in `dev/design-proposal.md`,
section 5. This is the contract.

## Layout

```text
benchmarks/
  make_synthetic.py   synthetic h5ad, standalone uv script (PEP 723)
  prepare.py          h5ad -> bxatlas, anndata Zarr, TileDB-SOMA; upload
  run.py              verify every contender, then time every workload
  <contender>/read.py one reader per contender: bxatlas, zarr, tiledb
  tiledb/write.py     h5ad -> TileDB-SOMA, called by prepare.py
  data/               inputs and the MinIO data dir, never committed
  results/            raw outputs (runs<tag>.jsonl), never committed
```

`make_synthetic.py` and the `tiledb/` scripts are standalone uv scripts
(PEP 723); tiledbsoma stays out of the `python/` env. The rest runs in the
`python/` project environment, because the bxatlas reader needs the local
build: `uv run --project ../python python run.py ...` from `benchmarks/`. Results worth keeping go into the PR description or `dev/`, as
tables.

## MinIO

Docker images for MinIO no longer pull, so it comes from Homebrew
(`brew install minio minio-mc`):

```bash
MINIO_ROOT_USER=bench MINIO_ROOT_PASSWORD=benchbench \
  minio server --address 127.0.0.1:9000 --console-address 127.0.0.1:9002 \
  benchmarks/data/minio
export MC_HOST_bench=http://bench:benchbench@127.0.0.1:9000
mc mb bench/atlas
```

Requests and bytes sent are counted server side with `mc admin trace`
around each reader process. MinIO's Prometheus counters lag by more than a
minute, too slow to diff per run.

Latency comes from toxiproxy (`brew install toxiproxy`) in front of MinIO,
20 ms on every response:

```bash
toxiproxy-server -host 127.0.0.1 -port 8474 &
toxiproxy-cli create -l 127.0.0.1:9001 -u 127.0.0.1:9000 minio
toxiproxy-cli toxic add -t latency -a latency=20 -d minio
uv run --project ../python python run.py --name synth_100k --h5ad ... \
  --endpoint http://127.0.0.1:9001 --tag _20ms
```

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
