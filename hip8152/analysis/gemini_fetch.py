"""Anonymous downloads of public Gemini and ExoFOP products for cycle 6."""

import csv
from concurrent.futures import ThreadPoolExecutor
from hashlib import md5, sha256

import requests
from retrieve import raw, retrieve


def rows(file):
    with open(file) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def cube(row):
    path = raw / row["file"]
    if not path.exists():
        url = "https://archive.gemini.edu/file/" + path.name
        with requests.get(url, auth=lambda req: req, timeout=150) as r:
            r.raise_for_status()
            if md5(r.content).hexdigest() != row["md5"]:
                raise ValueError(path)
            path.write_bytes(r.content)
    if md5(path.read_bytes()).hexdigest() != row["md5"]:
        raise ValueError(path)


if __name__ == "__main__":
    raw.mkdir(exist_ok=True)
    for row in rows("speckle.tsv") + [
        r for r in rows("sources.tsv") if r["file"] in ("79274.fits", "79275.dat")
    ]:
        retrieve(row)
        if sha256((raw / row["file"]).read_bytes()).hexdigest() != row["sha256"]:
            raise ValueError(row["file"])
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(cube, rows("alopeke.tsv")))
