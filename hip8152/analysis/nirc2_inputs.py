"""Public level-zero NIRC2 frames. Resolve current file handles by archive ID."""

import csv
import hashlib
import io
import time
from concurrent.futures import ThreadPoolExecutor

import requests
from toi669_inputs import raw

KOA = "https://koa.ipac.caltech.edu/"
QUERY = "select koaid,filehand from koa_nirc2 where ra between 158.79 and 159.01 and dec between -5.29 and -5.07 and koaimtyp='object'"


def request(path, params):
    for delay in (1, 2, 0):
        r = requests.get(KOA + path, params=params, timeout=120, auth=lambda req: req)
        if r.status_code in (502, 503, 504) and delay:
            time.sleep(delay)
            continue
        r.raise_for_status()
        return r.content


def frames(controls=False):
    with open("nirc2_controls.tsv" if controls else "nirc2.tsv") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load(controls=False):
    raw.mkdir(exist_ok=True)
    rows = frames(controls)
    assert len({r["koaid"] for r in rows}) == len(rows) == (54 if controls else 31)
    handles = {}
    if any(not (raw / r["koaid"]).exists() for r in rows):
        query = QUERY
        if controls:
            query = "select koaid,filehand from koa_nirc2 where koaimtyp='object' and (koaid like 'N2.20190609.%' or koaid like 'N2.20190611.%')"
        data = request(
            "TAP/sync",
            {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query},
        )
        handles = {
            r["koaid"]: r["filehand"]
            for r in csv.DictReader(io.StringIO(data.decode()))
        }

    def read(row):
        path = raw / row["koaid"]
        if path.exists():
            b = path.read_bytes()
        else:
            b = request(
                "cgi-bin/getKOA/nph-getKOA",
                {"return_mode": "json", "filehand": handles[path.name]},
            )
        if (
            not b.startswith(b"SIMPLE")
            or hashlib.sha256(b).hexdigest() != row["sha256"]
        ):
            raise ValueError("Review frame " + path.name)
        if not path.exists():
            path.write_bytes(b)

    with ThreadPoolExecutor(3) as pool:
        list(pool.map(read, rows))


if __name__ == "__main__":
    load()
    load(True)
