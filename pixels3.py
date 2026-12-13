"""Localize the stronger predictions on the original detector stamps."""

import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from scipy.ndimage import shift

from gather3 import D, R
from hunt3 import cats, plan
from pixels import difference


def acquire(row):
    _, s, tid, _, _ = row.name.split("-")
    key = "/".join(tid[i : i + 4] for i in range(0, 16, 4))
    path = D / f"{row.tic}-{row.s}-tp.fits"
    if path.exists():
        return
    url = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/{s}/{key}/{row.name}_tp.fits"
    resp = requests.get(url, timeout=140)
    resp.raise_for_status()
    with fits.HDUList.fromstring(resp.content) as hd:
        assert hd[0].header["TICID"] == row.tic
    path.write_bytes(resp.content)


def localize(r, suffix=""):
    tic = r.tic
    rows = plan().query("tic==@tic")
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(acquire, rows.itertuples()))
    east, north = np.meshgrid(np.arange(-40, 41, 2), np.arange(-40, 41, 2))
    scores = []
    sectors = []
    for row in rows.itertuples():
        s = row.s
        img = difference(s, r.p, r.epoch, r.h, tic, cats()[tic], D)
        if img is None:
            continue
        diff, err, ref, w = img
        hdr = fits.getheader(D / f"{tic}-{s}-tp.fits")
        ra, dec = hdr["RA_OBJ"], hdr["DEC_OBJ"]
        sky = np.c_[
            ra + east.ravel() / 3600 / np.cos(np.deg2rad(dec)),
            dec + north.ravel() / 3600,
        ]
        xy = w.all_world2pix(sky, 0)
        center = xy[len(xy) // 2]
        y, x = np.indices(ref.shape)
        rad = np.hypot(x - center[0], y - center[1])
        m = (rad < 4) & np.isfinite(diff + err) & (err > 0)
        template = np.nan_to_num(ref - np.nanmedian(ref[rad > 3])) * np.clip(
            3.1 - rad, 0, 1
        )
        tests = (
            np.stack([shift(template, (dy, dx), order=1)[m] for dx, dy in xy - center])
            / err[m]
        )
        score = (
            tests
            @ (diff[m] / err[m])
            / np.maximum(np.linalg.norm(tests, axis=1), 1.0e-8)
        )
        scores.append(score)
        sectors.append(s)
    scores = np.maximum(0, np.array(scores)) ** 2
    np.savez(
        R / f"{tic}{suffix}-pixels.npz",
        east=east,
        north=north,
        score=scores,
        sectors=sectors,
    )
    results = []
    for i in [-1, *range(len(scores))]:
        v = (scores if i < 0 else np.delete(scores, i, axis=0)).sum(axis=0)
        j = v.argmax()
        results.append(
            [
                tic,
                "all" if i == -1 else sectors[i],
                east.flat[j],
                north.flat[j],
                v[len(v) // 2],
                v.max(),
            ]
        )
    df = pd.DataFrame(results, columns="tic omit east north target best".split())
    df.to_csv(R / f"{tic}{suffix}-pixels.csv", index=False)
    print(df.round(1).to_string(index=False), flush=True)


if __name__ == "__main__":
    held = pd.concat([pd.read_csv(p) for p in R.glob("held_*.csv")])
    for i in sys.argv[1:]:
        tic = int(i)
        try:
            localize(
                held.query("tic==@tic").sort_values("test_snr", ascending=False).iloc[0]
            )
        except Exception as ex:
            print(tic, ex, flush=True)
