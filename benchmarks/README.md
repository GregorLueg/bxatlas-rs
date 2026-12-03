# Benchmarks

Fair comparisons of bxatlas against other ways of putting single cell counts
on object storage. The full reasoning is in `dev/design-proposal.md`,
section 5. This is the contract.

## Layout

```text
benchmarks/
  make_synthetic.py   synthetic h5ad, standalone uv script (PEP 723)
  make_subset.py      counts-only random cell subset of a real h5ad
  prepare.py          h5ad -> bxatlas, anndata Zarr, TileDB-SOMA; upload
  run.py              verify every contender, then time every workload
  layout.py           score cell orders by what a selection would read,
                      no ingest and no reads
  <contender>/read.py one reader per contender: bxatlas, zarr, tiledb
  tiledb/write.py     h5ad -> TileDB-SOMA, called by prepare.py
  data/               inputs, built contenders and the MinIO data dir,
                      never committed
  results/            raw outputs (runs<tag>.jsonl), never committed
```

`make_synthetic.py` and the `tiledb/` scripts are standalone uv scripts
(PEP 723); tiledbsoma stays out of the `python/` env. The rest runs in the
`python/` project environment, because the bxatlas reader needs the local
build: `uv run --project ../python python run.py ...` from `benchmarks/`.
Results worth keeping go into the PR description or `dev/`, as tables.

Every contender gets a counts-only input (`make_subset.py`, also with all
cells), so Zarr and TileDB do not also store obs and obsm, which bxatlas
does not.

## AWS S3

Reported numbers. Run on an EC2 instance in the bucket's region with an
instance role that can read and write the prefix; the last run used an
`r5.2xlarge` (64 GiB) in eu-west-2, because building Zarr from the full
972k-cell h5ad and the `full` workload each hold the whole matrix (about
19 GB) in memory. Setup on a fresh Ubuntu machine: build tools, Rust, uv,
cmake 3.26 or newer and Python 3.13, see `AGENTS.md`.

```bash
P=s3://cosyne-public-processed-data/gbm/bxatlas-bench
export AWS_REGION=eu-west-2
uv run --project ../python python make_subset.py --h5ad source.h5ad \
  --out data/dejong_100k.h5ad --n-cells 100000 --seed 42
uv run --project ../python python prepare.py --h5ad data/dejong_100k.h5ad \
  --name dejong_100k --bucket $P
uv run --project ../python python run.py --name dejong_100k \
  --h5ad data/dejong_100k.h5ad --prefix $P --tag _ec2
```

`prepare.py --bucket s3://...` uploads with `aws s3 sync`. `run.py` without
`--endpoint` hands the readers the caller's `AWS_*` environment. Outside EC2,
export SSO credentials first (`eval "$(aws configure export-credentials
--format env)"`); the Rust and obstore clients do not read SSO profiles.

AWS has no server-side trace, so requests and bytes come from the bxatlas
reader itself (`Experiment.io_stats`, columns `client requests` and
`client MB`). Zarr and TileDB have no traffic numbers on S3 yet.

Peak RSS on Linux has a floor: `ru_maxrss` survives `execve`, so a reader
starts at the peak of the process that launched it (`run.py`, or `uv run`
for TileDB). Values at that floor mean "no more than this".

Ingest times in `prepare.json` are distorted by the page cache: the first
contender reads the h5ad from disk, later ones from memory.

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

`run.py` targets MinIO only when given `--endpoint`
(`--endpoint http://127.0.0.1:9000`), with the bench credentials; without it,
it goes to AWS S3. Requests and bytes sent are counted server side with
`mc admin trace` around each reader process. MinIO's Prometheus counters lag by more than a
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
