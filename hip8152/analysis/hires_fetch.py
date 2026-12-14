"""Retrieve HIP 8152 C2-slit HIRES blue MAKEE products anonymously from KOA."""

import csv
import hashlib
import json
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import EarthLocation
from astropy.io import fits
from astropy.time import Time
from independent_flux import E, H, P, hip, phase, raw, star
from retrieve import retrieve

API = "https://koa.ipac.caltech.edu/cgi-bin/KoaAPI/"


def inventory():
    d = (
        pd.read_csv(raw / "koa_hires2")
        .query("targname=='HIP8152' and iodin=='T' and exptime>10")
        .sort_values("mjd")
        .copy()
    )
    assert d.koaid.str.slice(3, 11).nunique() == len(d) == 94
    d = d[d.deckname == "C2"].reset_index(drop=True)
    assert len(d) == 85 and (d.binning == "3,1").all()
    return d


def products(row):
    item = raw / ("l1_" + row.koaid[3:11])
    query = "?instrument=HIRES&koaid=" + row.koaid + "&filehand="
    if not item.exists():
        r = requests.get(
            API + "nph-getL1list" + query + row.filehand, auth=lambda x: x, timeout=100
        )
        r.raise_for_status()
        assert r.json()["input"]["koaid"] == row.koaid
        item.write_bytes(r.content)
    a = json.loads(item.read_text())
    assert a["input"]["koaid"] == row.koaid
    out = {}
    for sub in a["result"]["data"]:
        if sub["subdir"] != "makee/ccd1/fits":
            continue
        for name in sub["lev1files"]:
            if not name.endswith(("_Flux.fits.gz", "_Err.fits.gz")):
                continue
            assert name.startswith(row.koaid[:-5] + "_1_") and "/" not in name
            filehand = (
                a["result"]["lev1subdir_prefix"] + "/" + sub["subdir"] + "/" + name
            )
            url = API + "nph-dnloadL1data" + query + filehand
            path = raw / name
            if not path.exists():
                r = requests.get(url, auth=lambda x: x, timeout=100)
                r.raise_for_status()
                assert r.content[:2] == b"\x1f\x8b" or r.content.startswith(b"SIMPLE")
                path.write_bytes(r.content)
            out[name.split("_")[-1].split(".")[0]] = path
    return out


def job(row):
    for i in range(3):
        try:
            return products(row)
        except (requests.RequestException, ValueError):
            if i == 2:
                raise
            time.sleep(2**i)


def fetch():
    raw.mkdir(exist_ok=True)
    with open("followup.tsv") as f:
        retrieve(
            next(
                r
                for r in csv.DictReader(f, delimiter="\t")
                if r["file"] == "koa_hires2"
            )
        )
    with ThreadPoolExecutor(3) as pool:
        files = list(pool.map(job, inventory().itertuples()))
    digest = hashlib.sha256()
    for p in sorted(p for item in files for p in item.values()):
        digest.update(p.name.encode())
        digest.update(p.read_bytes())
    assert sum(map(len, files)) == 169
    if (
        digest.hexdigest()
        != "d7005405917e20d3cff6f5b396487bf53ca4330982e5506e6323bf7f100b75c8"
    ):
        raise ValueError("KOA spectra changed since analysis")
    print("Verified 169 blue spectral products")


def visits():
    d = inventory()
    for row in d.itertuples():
        path = raw / (row.koaid[:-5] + "_1_Flux.fits.gz")
        d.loc[row.Index, "available"] = (
            path.exists() and (raw / (row.koaid[:-5] + "_1_Err.fits.gz")).exists()
        )
        if not path.exists():
            continue
        h = fits.getheader(path)
        assert (
            h["KOAID"] == row.koaid
            and h["TARGNAME"] == "HIP8152"
            and h["DECKNAME"] == "C2"
        )
        assert (
            abs(float(h["MJD"]) - row.mjd) * 86400 < 1
            and abs(float(h["EXPTIME"]) - row.exptime) < 0.1
        )
    site = EarthLocation.from_geodetic(-155.4783, 19.8283, 4160)
    t = Time(
        (d.mjd + d.exptime / 172800).to_numpy(),
        format="mjd",
        scale="utc",
        location=site,
    )
    bt = (t.tdb + t.light_travel_time(star)).jd - 2457000
    d["berv"] = star.radial_velocity_correction(obstime=t).to_value("km/s")
    d["year"] = d.koaid.str[3:7].astype(int)
    d["dt"] = phase(bt, P, E)
    d["epoch"] = np.rint((bt - E) / P).astype(int)
    half = d.exptime / 7200
    d["hit"] = abs(d.dt) + half < H / 2
    d["other"] = False
    for p, e, h in [hip["b"], hip["c"]]:
        d["other"] |= abs(phase(bt, p, e)) < h / 2 + 0.25 + half
    d["control"] = ~d.other & (abs(d.dt) > H / 2 + 0.25 + half)
    return d


if __name__ == "__main__":
    fetch()
