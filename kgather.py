"""Kepler long-cadence sample. Keep Q14-Q17 out of the discovery data."""

import os
import re
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

from kcatalog import D, R

if os.getenv("KEPLER_SAMPLE") == "single":
    R = R.parent / "k5"
    R.mkdir(exist_ok=True)
elif os.getenv("KEPLER_SAMPLE") == "extended":
    R = R.parent / "k6"
    R.mkdir(exist_ok=True)
(D / "lc").mkdir(exist_ok=True)
(R / "ready").mkdir(exist_ok=True)
local = threading.local()


def targets():
    if (R / "targets.csv").exists():
        return pd.read_csv(R / "targets.csv")
    if R.name == "k6":
        initial = R.parent / "k4"
        a = pd.read_csv(initial / "targets.csv")
        mask = [
            not (initial / f"ready/{k}-hold.txt").exists()
            and not any((D / f"lc/{k}-{q}.fits").exists() for q in range(14, 18))
            for k in a.kepid
        ]
        a = a[mask].copy()
        for k in a.kepid:
            path = f"ready/{k}.txt"
            (R / path).write_bytes((initial / path).read_bytes())
        a.to_csv(R / "targets.csv", index=False)
        return a
    f = pd.read_csv(D / "koi.csv").query('koi_disposition!="FALSE POSITIVE"')
    a = (
        f.groupby("kepid")
        .agg(
            n=("koi_period", "size"),
            mag=("koi_kepmag", "median"),
            rad=("koi_srad", "median"),
            mass=("koi_smass", "median"),
            mini=("koi_prad", "min"),
            maxi=("koi_prad", "max"),
            short=("koi_period", "min"),
            long=("koi_period", "max"),
        )
        .reset_index()
        .query("n>=2")
        .copy()
    )
    if R.name == "k5":
        eligible = f.query(
            "koi_period>0.45 and koi_period<45 and koi_srad<1.4 and koi_prad<4.5 and koi_model_snr>=10"
        )
        a = (
            f.groupby("kepid")
            .agg(
                n=("koi_period", "size"),
                mag=("koi_kepmag", "median"),
                rad=("koi_srad", "median"),
                mass=("koi_smass", "median"),
                mini=("koi_prad", "min"),
                maxi=("koi_prad", "max"),
                short=("koi_period", "min"),
                long=("koi_period", "max"),
            )
            .reset_index()
            .query("n==1")
            .copy()
        )
        a = a[a.kepid.isin(eligible.kepid)].copy()
    a["score"] = (
        1.0 * (a.n - 2).clip(0, 2)
        + 0.5 * (14.3 - a.mag).clip(-2, 2)
        + 2 * (1 - a.rad).clip(-0.8, 0.7)
        + 0.45 * (2 - a.mini).clip(-2, 1)
        + 0.7 * (a.short > 1)
        + 0.6 * (a.maxi < 5)
    )
    a = a.sort_values("score", ascending=False).reset_index(drop=True)
    a.to_csv(R / "targets.csv", index=False)
    return a


def client():
    if not hasattr(local, "session"):
        local.session = requests.Session()
    return local.session


base = "https://stpubdata.s3.amazonaws.com/"


def listing(k):
    key = D / "lc" / f"{k}.txt"
    if key.exists():
        return key.read_text().splitlines()
    name = f"{k:09d}"
    root = f"kepler/public/lightcurves/{name[:4]}/{name}/"
    r = client().get(
        base, params={"list-type": 2, "prefix": root, "max-keys": 500}, timeout=25
    )
    r.raise_for_status()
    names = re.findall(r"<Key>([^<]+_llc.fits)</Key>", r.text)
    if not names:
        raise ValueError(f"No archive files for {k}")
    key.write_text("\n".join(names) + "\n")
    return names


def year(name):
    stamp = int(name.split("-")[-1][:7])
    ends = [
        2009144,
        2009167,
        2009260,
        2009351,
        2010079,
        2010175,
        2010266,
        2010356,
        2011074,
        2011178,
        2011272,
        2012005,
        2012089,
        2012180,
        2012278,
        2013012,
        2013099,
        2013132,
    ]
    return int(np.searchsorted(ends, stamp))


def part(k, q, path):
    file = D / "lc" / f"{k}-{q}.fits"
    if file.exists():
        return
    r = client().get(base + path, timeout=40)
    r.raise_for_status()
    hd = fits.Header.fromstring(r.content[:28800].decode("ascii", errors="replace"))
    if hd["QUARTER"] != q or hd["KEPLERID"] != k:
        raise ValueError(f"quarter {hd['QUARTER']} != {q} {k} {path}")
    tmp = file.with_suffix(".part")
    tmp.write_bytes(r.content)
    tmp.replace(file)


def download(k, hold=False):
    mark = R / "ready" / f"{k}{'-hold' if hold else ''}.txt"
    if mark.exists():
        return True
    for trial in range(3):
        try:
            files = listing(k)
            jobs = [
                (year(s), s) for s in files if year(s) > 0 and (year(s) >= 14) == hold
            ]
            for q, s in jobs:
                part(k, q, s)
            mark.write_text(" ".join(str(q) for q, s in jobs) + "\n")
            return True
        except Exception as exc:
            if trial == 2:
                print(k, str(exc)[:180], flush=True)
            else:
                time.sleep(2)
    return False


if __name__ == "__main__":
    f = targets()
    lo, hi = map(int, sys.argv[1:3])
    print(len(f), lo, hi, flush=True)
    with ThreadPoolExecutor(10) as pool:
        for n, ok in enumerate(pool.map(download, f.iloc[lo:hi].kepid)):
            if n % 10 == 0:
                print(n, time.strftime("%H:%M:%S"), flush=True)
