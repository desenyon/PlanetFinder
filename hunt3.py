"""Coherent period search across separated sectors, latest sector excluded."""

import ctypes
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache

import numpy as np
import pandas as pd
from astropy.io import fits

from gather3 import D, R
from inspect_lc import mad, phase
from survey import catalog


@lru_cache
def cats():
    return catalog()


@lru_cache
def plan():
    return pd.read_csv(R / "plan.csv")


def load3(tic, s, flux="PDCSAP_FLUX", smooth=18, mask=1.0, more=()):
    with fits.open(D / f"{tic}-{s}.fits") as f:
        a = f[1].data
        t, y = a["TIME"].astype(float), a[flux].astype(float)
        m = (a["QUALITY"] == 0) & np.isfinite(t + y)
        t, y = t[m], y[m]
    for p, e, h in [*cats().get(tic, []), *more]:
        if p > 0 and e > 2450000:
            m = abs(phase(t, p, e - 2457000)) > mask * max(
                0.045, h / 30 if h > 0 else 0.13
            )
            t, y = t[m], y[m]
    if len(t) < 500:
        return
    v = pd.Series(y, index=pd.to_timedelta(t, unit="D"))
    base = v.rolling(f"{smooth}h", center=True, min_periods=70).median().values
    y = 1e6 * (y / base - 1)
    k = np.isfinite(y)
    if k.sum() < 500:
        return
    t, y = t[k], y[k]
    sigma = mad(y)
    return s, t, y, sigma


def observations(tic, reserve=False, **kw):
    a = plan()
    rows = a[(a.tic == tic) & (a.reserve == reserve)]
    return [o for s in rows.s if (o := load3(tic, s, **kw)) is not None]


def binned(obs, dt):
    chunks = []
    for s, t, y, sig in obs:
        k = abs(y) < 5 * sig
        b = np.floor((t[k] - t[0]) / dt).astype(int)
        n = np.bincount(b)
        good = n > 0
        x = np.bincount(b, t[k])[good] / n[good]
        z = np.bincount(b, y[k])[good] / n[good]
        w = n[good] / sig**2
        chunks.append(np.array([x, (z - np.average(z, weights=w)) * w, w]))
    return np.ascontiguousarray(np.hstack(chunks))


def fold(t, y, w, periods, duration):
    fun = ctypes.CDLL(str((R / "fast.dylib").resolve())).fold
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
    out = np.zeros((len(periods), 4))
    fun(len(t), t, y, w, len(periods), periods, duration, out)
    return out.T


def scan(tic):
    start = time.time()
    obs = observations(tic)
    if len(obs) < 2:
        return
    rows = []
    for low, high, hours, minutes in [
        (0.235, 0.63, 0.82, 10),
        (0.63, 1.6, 1.12, 12),
        (1.6, 4, 1.52, 15),
        (4, 10, 2.08, 18),
        (10, 22, 2.65, 20),
    ]:
        t, y, w = binned(obs, minutes / 1440)
        width = hours / 24
        periods = np.exp(np.arange(np.log(low), np.log(high), 0.41 * width / np.ptp(t)))
        q, epoch, d, bri = fold(t - t.min(), y, w, periods, width)
        for i in range(10):
            j = q.argmax()
            if q[j] < 5.2:
                break
            p = periods[j]
            rows.append(
                [
                    tic,
                    len(obs),
                    low,
                    p,
                    t.min() + epoch[j],
                    d[j] * 24,
                    q[j],
                    bri[j],
                    bri.max(),
                ]
            )
            q[abs(periods / p - 1) < 2 * width / np.ptp(t)] = 0
    df = pd.DataFrame(
        rows, columns="tic sectors band p epoch h box bright maxbright".split()
    ).sort_values("box", ascending=False)
    df.to_csv(R / f"fastpeaks/{tic}.csv", index=False)
    print(tic, len(obs), round(time.time() - start, 2), df.box.max(), flush=True)


if __name__ == "__main__":
    (R / "fastpeaks").mkdir(exist_ok=True)
    first = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    count = int(sys.argv[1]) if len(sys.argv) > 1 else 240
    a = plan()
    a = a[(a["rank"] >= first) & (a["rank"] < count) & (~a.reserve)]
    with ProcessPoolExecutor(5) as pool:
        pending = {}
        wait = 0
        while True:
            for tic, g in a.groupby("tic"):
                if tic in pending or (R / f"fastpeaks/{tic}.csv").exists():
                    continue
                if all((D / f"{tic}-{s}.fits").exists() for s in g.s):
                    pending[tic] = pool.submit(scan, tic)
            missing = (
                a.tic.nunique()
                - len(pending)
                - sum(
                    (R / f"fastpeaks/{i}.csv").exists()
                    for i in set(a.tic) - set(pending)
                )
            )
            if not missing or wait > 360:
                break
            time.sleep(4)
            wait += 1
        for f in pending.values():
            f.result()
