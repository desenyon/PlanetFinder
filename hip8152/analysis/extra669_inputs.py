"""Public ExoFOP, LCO and IRSA products. No signed links in the manifest."""

import csv
import hashlib
import io
import tarfile
from concurrent.futures import ThreadPoolExecutor

import requests
from astropy.io import fits
from toi669_inputs import check, raw

LCO = "https://archive-api.lco.global/frames/"
REF = "ADP.2019-12-04T08:33:03.779.fits"


def manifest():
    with open("extra669.tsv") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def digest(name, data):
    if name.startswith("toi"):
        # Ignore retrieval timestamps, server file paths and row ordering.
        data = b"\n".join(
            sorted(
                l.rstrip() for l in data.splitlines() if l and not l.startswith(b"\\")
            )
        )
    return hashlib.sha256(data).hexdigest()


def fetch(row):
    name = row["file"]
    path = raw / name
    if path.exists():
        data = path.read_bytes()
    else:
        url = row["url"]
        if name.startswith("nres"):
            num = int(name[4:])
            assert url == f"{LCO}{num}/"
            r = requests.get(url, auth=lambda req: req, timeout=80)
            r.raise_for_status()
            meta = r.json()
            assert (
                meta["target_name"] == "TIC124573851" and meta["reduction_level"] == 91
            )
            assert meta["id"] == num and "nrs" in meta["filename"]
            url = meta["url"]
        try:
            r = requests.get(url, auth=lambda req: req, timeout=150)
            r.raise_for_status()
        except requests.RequestException:
            raise RuntimeError("Failed anonymous download for " + name) from None
        data = r.content
    if digest(name, data) != row["sha256"]:
        raise ValueError("Review changed data for " + name)
    if not path.exists():
        path.write_bytes(data)


def extract(path):
    with tarfile.open(path, "r:gz") as tar:
        files = [
            m for m in tar.getmembers() if m.isfile() and m.name.endswith(".fits.fz")
        ]
        assert len(files) == 1 and files[0].size < 100000000
        return fits.open(io.BytesIO(tar.extractfile(files[0]).read()))


def download():
    raw.mkdir(exist_ok=True)
    with open("toi669.tsv") as f:
        check(next(q for q in csv.DictReader(f, delimiter="\t") if q["file"] == REF))
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(fetch, manifest()))


if __name__ == "__main__":
    download()
