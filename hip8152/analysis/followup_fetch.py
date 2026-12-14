"""Fetch the archive inputs for the independent HIP 8152 checks."""

import csv
import hashlib
import tempfile
from concurrent.futures import ThreadPoolExecutor

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import requests
from retrieve import raw, retrieve


def read_range(row, start, stop):
    span = f"bytes={start}-{stop - 1}"
    with requests.get(
        row["url"],
        auth=lambda request: request,
        headers={"Range": span, "Accept-Encoding": "identity"},
        stream=True,
        timeout=120,
    ) as r:
        r.raise_for_status()
        if r.headers.get("Content-Range") != f"bytes {start}-{stop - 1}/{row['bytes']}":
            raise ValueError("Unexpected byte range for " + row["url"])
        b = r.content
        if len(b) != stop - start:
            raise ValueError("Incomplete response")
        return b


def gaia_group(row, *, field_ids=None):
    # DR4 maps source 5140454049422547200 to partition 832.
    j = int(row["group"])
    path = raw / (
        "g4_"
        + row["product"]
        + "_"
        + row["url"].split("_")[-1].split(".")[0]
        + f"_{j}.parquet"
    )
    if field_ids is not None:
        path = raw / "g4_neighbors.parquet"
    if path.exists():
        return
    group = read_group(row)
    ids = [5140454049422547200] if field_ids is None else field_ids
    target = group.filter(pc.is_in(group["source_id"], value_set=pa.array(ids)))
    if set(target["source_id"].unique().to_pylist()) != set(ids):
        raise ValueError("Target absent from row group")
    pq.write_table(target, path)


def read_group(row, columns=None):
    "Read one complete and checksum-verified Gaia row group."
    n, l, r, j = [int(row[k]) for k in ["bytes", "start", "stop", "group"]]
    tail = read_range(row, n - 65536, n)
    size = int.from_bytes(tail[-8:-4], "little") + 8
    with tempfile.TemporaryFile(dir=raw) as f:
        f.write(b"PAR1")
        f.seek(n - size)
        f.write(tail[-size:] if size <= len(tail) else read_range(row, n - size, n))
        f.seek(l)
        digest = hashlib.sha256()
        for offset in range(l, r, 12000000):
            data = read_range(row, offset, min(offset + 12000000, r))
            f.write(data)
            digest.update(data)
        if digest.hexdigest() != row["sha256"]:
            raise ValueError("Gaia group checksum changed")
        f.seek(0)
        return pq.ParquetFile(f).read_row_group(j, columns=columns, use_threads=False)


if __name__ == "__main__":
    raw.mkdir(exist_ok=True)
    with open("followup.tsv") as f, ThreadPoolExecutor(3) as pool:
        list(pool.map(retrieve, csv.DictReader(f, delimiter="\t")))
    with open("gaia_groups.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            gaia_group(row)
