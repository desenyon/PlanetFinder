"""Identify the correct Gaia DR4 products and restrict them to the verified sources."""

import csv
import hashlib
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import requests
from followup_fetch import read_group
from gaia669_fetch import HOST, fetch
from toi669_inputs import raw

NEAR = [3777506754255904000, 3777506754255904512]
COUNTS = {
    "rvs": (46, 27),
    "xpe": (27, 60),
    "xpq": (1, 59),
    "Astrometry": (3, 3),
    "Photometry": (3, 3),
}
HERE = Path(__file__).resolve().parent


def listing(row):
    # A web file-browser page can return HTTP 200 for a missing index.
    # Require an actual complete object list and the declared file size.
    base = "https://cdn.gea.esac.esa.int/"
    key = row["url"].removeprefix(base)
    prefix = key.split("/sector_")[0] + "/"
    assert prefix.endswith("/region=620/")
    uri = "https://gaia-dr4.eu-1.cdn77-storage.com/?prefix=" + prefix + "&max-keys=1000"
    reply = requests.get(uri, timeout=50, auth=lambda x: x)
    reply.raise_for_status()
    root = ET.fromstring(reply.content)
    assert (
        root.tag.endswith("ListBucketResult") and root.findtext("{*}Prefix") == prefix
    )
    assert root.findtext("{*}IsTruncated") == "false"
    files = {
        item.findtext("{*}Key"): int(item.findtext("{*}Size"))
        for item in root.findall("{*}Contents")
        if item.findtext("{*}Key").endswith(".parquet")
    }
    assert len(files) == COUNTS[row["product"]][0] and files[key] == int(row["bytes"])
    print(row["product"], len(files), "files", flush=True)


def canonical_digest(content):
    # ESO updates a single 80-byte FITS comment on each transfer.
    # Preserve every other byte, including all scientific data/headers.
    stable = re.sub(
        rb"COMMENT processed by hotfly version [^\r\n]{0,12}? on [0-9T:.\-]{23} UT",
        b"COMMENT processed by hotfly",
        content,
        count=1,
    )
    return hashlib.sha256(stable).hexdigest()


def comparison(row):
    path = raw / row["file"]
    if path.exists():
        content = path.read_bytes()
    else:
        r = requests.get(row["url"], auth=lambda x: x, timeout=100)
        r.raise_for_status()
        content = r.content
    if (
        not content.startswith(b"SIMPLE")
        or canonical_digest(content) != row["canonical_sha256"]
    ):
        raise ValueError(path)
    if not path.exists():
        path.write_bytes(content)


def load():
    fetch()
    with open(HERE / "gaia669_comparison.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            comparison(row)
    with open(HERE / "gaia669_spectra.tsv") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert sorted(r["product"] for r in rows) == sorted(COUNTS)
    for row in rows:
        name = row["product"]
        ids = [HOST] + (NEAR if name in ["Astrometry", "Photometry"] else [])
        path = raw / f"gaia669_{name}.parquet"
        if not path.exists():
            listing(row)
            a = read_group(row)
            pq.write_table(
                a.filter(pc.is_in(a["source_id"], value_set=pa.array(ids))), path
            )
        d = pd.read_parquet(path)
        assert len(d) == COUNTS[name][1] and set(d.source_id) == set(ids)
        print(name, len(d), "rows", flush=True)


if __name__ == "__main__":
    load()
