"""Run the read workloads for every contender against the bucket.

Each timed run is a fresh process (cold client: no cached manifest, indptr or
connections). Before timing, every contender's read of the 1 % subset is
checked against the h5ad.

Two targets. With `--endpoint` the readers go to local MinIO (or a toxiproxy
port in front of it, to add latency) with the bench credentials, and
requests and bytes sent come from the server: `mc admin trace` runs around
each read and logs every S3 call, so every client is counted the same way.
(MinIO's Prometheus counters lag by more than a minute, too slow to diff per
run.) The server's page cache stays warm; say so when reporting.

Without `--endpoint` the readers go to AWS S3 with the caller's `AWS_*`
environment (`AWS_REGION` and credentials, e.g. from
`aws configure export-credentials --format env`). AWS has no trace, so
server-side requests and bytes are not reported. The bxatlas reader also
reports its own count (`client_requests`, `client_mb`) on either target.

Runs in the `python/` project environment:
`uv run --project ../python python run.py --name synth_100k --h5ad ...`.
"""

import json
import os
import statistics
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path

import anndata as ad
import click
import numpy as np
import polars as pl
import scipy.sparse as sp
from beartype import beartype

HERE = Path(__file__).parent
MC_ENV = {"MC_HOST_bench": "http://bench:benchbench@127.0.0.1:9000"}
# Time for `mc admin trace` to attach before, and to flush after, a run.
TRACE_SETTLE_S = 1.0
MINIO_ENV = {
    "AWS_ACCESS_KEY_ID": "bench",
    "AWS_SECRET_ACCESS_KEY": "benchbench",
    "AWS_REGION": "us-east-1",
    "AWS_ALLOW_HTTP": "true",
}
SEED = 42


@beartype
def _traced(cmd: list[str], url: str, cells: Path, env: dict[str, str]) -> dict:
    """Run one reader process under `mc admin trace`.

    Returns the reader's JSON plus the S3 calls it made and the bytes the
    server sent for them.
    """
    # To a file, not a pipe: a pipe nobody drains during the run fills at
    # 64 KiB (~170 calls), mc blocks and MinIO drops the rest of the trace.
    with tempfile.TemporaryFile("w+") as log:
        trace = subprocess.Popen(
            ["mc", "admin", "trace", "--json", "bench"],
            env={**os.environ, **MC_ENV},
            stdout=log,
            text=True,
        )
        time.sleep(TRACE_SETTLE_S)
        r = _read(cmd, url, cells, env)
        time.sleep(TRACE_SETTLE_S)
        trace.terminate()
        trace.wait()
        log.seek(0)
        calls = [json.loads(line) for line in log]
    calls = [c for c in calls if c.get("type") == "S3"]
    return r | {
        "requests": len(calls),
        "gets": sum(c["api"] == "s3.GetObject" for c in calls),
        "mb_sent": sum(c["callStats"]["tx"] for c in calls) / 2**20,
    }


@beartype
def _workloads(n_cells: int, out: Path) -> dict[str, Path]:
    """Write the cell index files every contender reads."""
    rng = np.random.default_rng(SEED)
    sets = {
        "open": np.array([0]),
        "rand_0.1": np.sort(rng.choice(n_cells, n_cells // 1000, replace=False)),
        "rand_1": np.sort(rng.choice(n_cells, n_cells // 100, replace=False)),
        "rand_10": np.sort(rng.choice(n_cells, n_cells // 10, replace=False)),
        "contig_1": np.arange(n_cells // 2, n_cells // 2 + n_cells // 100),
        "full": np.arange(n_cells),
    }
    out.mkdir(parents=True, exist_ok=True)
    paths = {}
    for k, v in sets.items():
        paths[k] = out / f"{k}.npy"
        np.save(paths[k], v.astype(np.int64))
    return paths


@beartype
def _contenders(name: str, prefix: str) -> dict[str, tuple[list[str], str]]:
    """Reader command and URL per contender, from what prepare.py wrote.

    URLs are `<prefix>/<name>/<contender>`, the layout prepare.py uploads.

    bxatlas and Zarr run in this env (the local bxatlas build); TileDB-SOMA
    runs as a standalone uv script, so `uv run` resolves its env first.
    """
    report = json.loads((HERE / "data" / name / "prepare.json").read_text())
    out = {
        f"bxatlas_{cps}": (
            [sys.executable, str(HERE / "bxatlas" / "read.py")],
            f"{prefix}/{name}/bxatlas_{cps}",
        )
        for cps in report["bxatlas"]
    }
    if "zarr" in report:
        out["zarr"] = (
            [sys.executable, str(HERE / "zarr" / "read.py")],
            f"{prefix}/{name}/zarr",
        )
    if "tiledb" in report:
        out["tiledb"] = (
            ["uv", "run", "--quiet", str(HERE / "tiledb" / "read.py")],
            f"{prefix}/{name}/tiledb",
        )
    return out


@beartype
def _read(
    cmd: list[str],
    url: str,
    cells: Path,
    env: dict[str, str],
    extra: list[str] | None = None,
) -> dict:
    """Run one reader process and parse its JSON line."""
    res = subprocess.run(
        [*cmd, "--url", url, "--cells", str(cells), *(extra or [])],
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    return json.loads(res.stdout.strip().splitlines()[-1])


@click.command()
@click.option("--name", required=True)
@click.option("--h5ad", type=click.Path(path_type=Path, exists=True), required=True)
@click.option("--reps", type=int, default=3)
@click.option("--workload", "only", multiple=True, help="Run only these workloads")
@click.option("--contender", "pick", multiple=True, help="Run only these contenders")
@click.option(
    "--endpoint",
    default=None,
    help="MinIO endpoint, e.g. http://127.0.0.1:9000 or the toxiproxy port; "
    "omit for AWS S3",
)
@click.option(
    "--prefix",
    default="s3://atlas",
    help="Bucket and prefix the data sets were uploaded under",
)
@click.option("--tag", default="", help="Suffix for runs<tag>.jsonl")
@beartype
def main(
    name: str,
    h5ad: Path,
    reps: int,
    only: tuple[str, ...],
    pick: tuple[str, ...],
    endpoint: str | None,
    prefix: str,
    tag: str,
) -> None:
    """Verify, then time every workload for every contender."""
    adata = ad.read_h5ad(h5ad, backed="r")
    work = _workloads(adata.n_obs, HERE / "results" / name / "cells")
    contenders = {
        c: v for c, v in _contenders(name, prefix).items() if not pick or c in pick
    }
    if endpoint is None:
        env = dict(os.environ)
    else:
        env = {**os.environ, **MINIO_ENV, "AWS_ENDPOINT": endpoint}

    want = sp.csr_matrix(adata.X[np.load(work["rand_1"])])
    for c, (cmd, url) in contenders.items():
        dump = HERE / "results" / name / f"verify_{c}.npz"
        _read(cmd, url, work["rand_1"], env, ["--out", str(dump)])
        got = sp.load_npz(dump)
        expect = want
        if c.startswith("bxatlas"):
            # bxatlas stores genes sorted by id; var.parquet keeps the h5ad name
            var = pl.read_parquet(HERE / "data" / name / c / "ms/rna/var.parquet")
            expect = want[:, adata.var_names.get_indexer(var["var_index"].to_list())]
        if got.shape != expect.shape or (got.astype(np.float64) != expect).nnz:
            raise SystemExit(f"{c}: 1 % subset differs from the h5ad")
    click.echo(f"verified {', '.join(contenders)} on the 1 % subset", err=True)

    rows = []
    for w in only or work:
        for _ in range(reps):
            for c, (cmd, url) in contenders.items():
                if endpoint is None:
                    r = _read(cmd, url, work[w], env)
                else:
                    r = _traced(cmd, url, work[w], env)
                rows.append(r | {"workload": w, "contender": c, "endpoint": endpoint})
    out = HERE / "results" / name / f"runs{tag}.jsonl"
    out.write_text("".join(json.dumps(r) + "\n" for r in rows))

    by = defaultdict(list)
    for r in rows:
        by[(r["workload"], r["contender"])].append(r)
    click.echo(
        "| workload | contender | open s | read s | requests | MB sent "
        "| client requests | client MB | peak RSS MB |"
    )
    click.echo("|---|---|---|---|---|---|---|---|---|")
    for (w, c), rs in by.items():

        def med(k: str, fmt: str, rs: list[dict] = rs) -> str:
            if k not in rs[0]:
                return "-"
            return format(statistics.median(x[k] for x in rs), fmt)

        click.echo(
            f"| {w} | {c} | {med('open_s', '.3f')} | {med('read_s', '.3f')} | "
            f"{med('requests', '.0f')} | {med('mb_sent', '.1f')} | "
            f"{med('client_requests', '.0f')} | {med('client_mb', '.1f')} | "
            f"{med('maxrss_mb', '.0f')} |"
        )


if __name__ == "__main__":
    main()
