"""Kepler transit search. Each training curve is a separate quarter, Q14+ kept apart."""

import ctypes
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d

from inspect_lc import mad, phase
from kgather import D, R, targets


@lru_cache
def refs():
    known = defaultdict(list)
    k = pd.read_csv(D / "koi.csv")
    for r in k.itertuples():
        known[r.kepid].append(("koi", r.koi_period, r.koi_time0bk, r.koi_duration))
    for r in pd.read_csv(D / "rowe.csv", low_memory=False).itertuples():
        if r.Period > 0:
            known[r.KIC].append(("arch", r.Period, r.Epoch + 67, r.tdur))
    for name in ("dr24", "dr25"):
        for r in pd.read_csv(D / f"{name}.csv").itertuples():
            known[r.kepid].append((name, r.tce_period, r.tce_time0bk, r.tce_duration))
    # Crosslink confirmed names to IDs, including extra planets with no KOI designation.
    ps = pd.read_csv(D / "ps.csv")
    mapping = {
        r.kepler_name.split()[0]: r.kepid
        for r in k.dropna(subset=["kepler_name"]).itertuples()
    }
    for r in ps.itertuples():
        if r.hostname in mapping:
            known[mapping[r.hostname]].append(
                ("ps", r.pl_orbper, r.pl_tranmid - 2454833, r.pl_trandur)
            )
    return known


def load(k, q, col="PDCSAP_FLUX", scale=1.0, smooth=13, additional=()):
    with fits.open(D / f"lc/{k}-{q}.fits") as hd:
        a = hd[1].data
        t = a["TIME"].astype(float)
        y = a[col].astype(float)
        ok = (a["SAP_QUALITY"] == 0) & np.isfinite(t + y) & (y > 0)
    if ok.sum() < 150:
        return
    for name, p, e, h in [*refs()[k], *additional]:
        if name.startswith("dr") or not (p > 0 and np.isfinite(e)):
            continue
        duration = min(18.0, h) if h > 0 else min(9.0, 1.9 * p ** (1 / 3))
        ok &= abs(phase(t, p, e)) > scale * (0.7 * duration + 0.5) / 24
    if ok.sum() < 100:
        return
    # Gaussian smoothing on the original cadence grid, with gaps and strong outliers masked.
    y = y / np.nanmedian(y[ok])
    keep = ok.copy()
    for i in range(2):
        weights = gaussian_filter1d(keep.astype(float), smooth, mode="constant")
        trend = gaussian_filter1d(
            np.where(keep, y, 0), smooth, mode="constant"
        ) / np.maximum(weights, 0.01)
        z = 1e6 * (y / np.maximum(trend, 0.01) - 1)
        sig = mad(z[ok])
        keep = ok & (abs(z) < 3.5 * sig)
    m = ok & (weights > 0.32)
    if m.sum() < 100 or not sig > 0:
        return
    return q, t[m], z[m], sig


def curves(k, hold=False, **kw):
    if R.name == "k6":
        kw.setdefault("smooth", 26)
    path = R / "ready" / f"{k}{'-hold' if hold else ''}.txt"
    return [
        o
        for q in map(int, path.read_text().split())
        if (o := load(k, q, **kw)) is not None
    ]


@lru_cache
def native():
    fun = ctypes.CDLL(str((R / "fold.dylib").resolve())).fold
    ptr = np.ctypeslib.ndpointer(dtype="float64", flags="C_CONTIGUOUS")
    fun.argtypes = [
        ctypes.c_int,
        ptr,
        ptr,
        ptr,
        ctypes.c_int,
        ptr,
        ctypes.c_double,
        ptr,
    ]
    fun.restype = None
    return fun


def fold(t, y, w, periods, duration):
    out = np.zeros((len(periods), 4))
    native()(len(t), t, y, w, len(periods), periods, duration, out)
    return out.T


bands = [
    (0.38, 1.2, 1.1),
    (1.2, 3.5, 1.6),
    (3.5, 10, 2.35),
    (10, 25, 3.4),
    (25, 55, 4.6),
]


if R.name == "k6":
    bands = [(55, 90, 5.55), (90, 135, 6.35), (135, 200, 9.1)]


def search(k, obs):
    data = []
    for _, t, y, sig in obs:
        ok = abs(y) < 5 * sig
        z = y[ok]
        data.append(
            np.array([t[ok], (z - z.mean()) / sig**2, np.full(len(z), 1 / sig**2)])
        )
    peaks = []
    if len(data) < 4:
        return []
    t, y, w = np.ascontiguousarray(np.hstack(data))
    for lo, hi, h in bands:
        width = h / 24
        grid = np.exp(np.arange(np.log(lo), np.log(hi), 0.38 * width / np.ptp(t)))
        score, x, dt, bri = fold(t - t.min(), y, w, grid, width)
        for j in range(10):
            i = score.argmax()
            if score[i] < 5.6:
                break
            p = grid[i]
            peaks.append(
                [
                    k,
                    lo,
                    p,
                    t.min() + x[i],
                    dt[i] * 24,
                    score[i],
                    bri[i],
                    bri.max(),
                    len(obs),
                    len(t),
                ]
            )
            score[abs(grid / p - 1) < 2 * width / np.ptp(t)] = 0
    return peaks


def run(k):
    start = time.time()
    obs = curves(k)
    peak = search(k, obs)
    df = pd.DataFrame(
        peak, columns="kic lo p e h box bright maxbright nq npts".split()
    ).sort_values("box", ascending=False)
    df.to_csv(R / f"peaks/{k}.csv", index=False)
    print(
        k,
        len(obs),
        len(df),
        round(df.box.max(), 2),
        round(time.time() - start, 2),
        flush=True,
    )


if __name__ == "__main__":
    lo, hi = map(int, sys.argv[1:3])
    (R / "peaks").mkdir(exist_ok=True)
    ids = targets().iloc[lo:hi].kepid
    with ProcessPoolExecutor(2 if R.name == "k6" else 4) as pool:
        todo = {k for k in ids if not (R / f"peaks/{k}.csv").exists()}
        pending = []
        for _ in range(600):
            ready = {k for k in todo if (R / f"ready/{k}.txt").exists()}
            for k in sorted(ready):
                pending.append(pool.submit(run, k))
            todo -= ready
            for job in pending:
                if job.done():
                    job.result()
            if not todo:
                break
            time.sleep(3)
        for job in pending:
            job.result()
