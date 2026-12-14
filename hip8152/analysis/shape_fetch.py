"""Retrieve the blue and red HIRES MAKEE flux orders of TOI-669 from KOA."""

import hashlib
import json
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from hires_fetch import API
from spacecraft_fetch import get
from survey_inputs import load
from toi669_inputs import raw
from toi669_rv import data


def inventory():
    get(
        {
            "activity669": (
                "https://koa.ipac.caltech.edu/TAP/sync",
                {
                    "query": "select top 500 * from koa_hires where targname='T000669'",
                    "lang": "ADQL",
                    "request": "doQuery",
                    "format": "csv",
                },
            )
        }
    )
    d = pd.read_csv(raw / "activity669")
    d = d.query("targname=='T000669' and iodin=='T'").reset_index(drop=True)
    assert len(d) == 63 and d.koaid.is_unique
    rv = data()
    time = pd.to_datetime(
        d.koaid.str.slice(3, 11), format="%Y%m%d", utc=True
    ) + pd.to_timedelta(d.koaid.str.slice(12, 17).astype(int), unit="s")
    stamp = pd.to_datetime(rv.Date, format="mixed")
    diff = (
        abs(time.astype("int64").to_numpy()[:, None] - stamp.astype("int64").to_numpy())
        / 1e9
    )
    idx = diff.argmin(axis=0)
    assert len(set(idx)) == 62 and np.all(diff.min(axis=0) < 10)
    d = d.iloc[idx].copy()
    d["t"] = rv.t.to_numpy()
    d["night"] = rv.night.to_numpy()
    d["block"] = np.r_[0, np.cumsum(np.diff(d.t) > 50)]
    assert d.koaid.is_unique and set(d.deckname) == {"B5", "C2"}
    return d.reset_index(drop=True)


def path(row, ccd):
    return raw / (row.koaid[:-5] + f"_{ccd}_Flux.fits.gz")


def exposure(row):
    dest = raw / ("visit_" + row.koaid)
    q = "?instrument=HIRES&koaid=" + row.koaid + "&filehand="
    if not dest.exists():
        r = requests.get(
            API + "nph-getL1list" + q + row.filehand, auth=lambda x: x, timeout=90
        )
        r.raise_for_status()
        assert r.json()["input"]["koaid"] == row.koaid
        dest.write_bytes(r.content)
    rec = json.loads(dest.read_bytes())
    assert rec["input"]["koaid"] == row.koaid
    data = rec["result"]
    for sub in data["data"]:
        for ccd in (1, 3):
            if sub["subdir"] != f"makee/ccd{ccd}/fits":
                continue
            out = path(row, ccd)
            if out.name not in sub["lev1files"] or out.exists():
                continue
            url = (
                API
                + "nph-dnloadL1data"
                + q
                + data["lev1subdir_prefix"]
                + "/"
                + sub["subdir"]
                + "/"
                + out.name
            )
            r = requests.get(url, timeout=90, auth=lambda x: x)
            r.raise_for_status()
            assert r.content[:2] == b"\x1f\x8b" or r.content.startswith(b"SIMPLE")
            out.write_bytes(r.content)


def retry(row):
    for i in range(4):
        try:
            exposure(row)
            return
        except requests.RequestException:
            if i == 3:
                raise
            time.sleep(4 * 2**i)


def check(d):
    digest = hashlib.sha256()
    n = 0
    for row in d.sort_values("koaid").itertuples():
        for ccd in [1, 3]:
            file = path(row, ccd)
            if not file.exists():
                continue
            hdr = fits.getheader(file)
            assert hdr["KOAID"] == row.koaid and hdr["TARGNAME"] == "T000669"
            assert (
                hdr["DECKNAME"] == row.deckname
                and abs(float(hdr["MJD"]) - row.mjd) < 1 / 86400
            )
            digest.update(file.name.encode())
            digest.update(file.read_bytes())
            n += 1
    assert (
        n == 120
        and digest.hexdigest()
        == "39aaa554a0498e02d94fc41f701e9fd140a1319af18c62782cce71b775948af1"
    )
    print("Verified 120 MAKEE products for 60 C2 visits")


if __name__ == "__main__":
    load()
    visits = inventory().query("deckname=='C2'")
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(retry, visits.itertuples()))
    check(visits)
