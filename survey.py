"""Screen hypotheses with time-based trends, untrimmed eclipse and cycle-depth checks."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from expand import R
from inspect_lc import mad, phase
from vet import combine, events, regress


def catalog():
    f = pd.read_csv("data/exofop.csv", low_memory=False)
    c = pd.read_csv("data/ctoi.csv", low_memory=False).rename(
        columns={
            "Transit Epoch (BJD)": "Epoch (BJD)",
            "Duration (hrs)": "Duration (hours)",
        }
    )
    a = pd.concat([f, c], ignore_index=True)
    return {
        int(k): v[["Period (days)", "Epoch (BJD)", "Duration (hours)"]].values.astype(
            float
        )
        for k, v in a.groupby("TIC ID")
    }


def load(tic, sec, cats, flux="PDCSAP_FLUX"):
    with fits.open(f"data/lc/{tic}-{sec}.fits") as hd:
        a = hd[1].data
        t = a["TIME"].astype(float)
        y = a[flux].astype(float)
        good = (a["QUALITY"] == 0) & np.isfinite(t + y)
        t, y = t[good], y[good]
        metadata = [hd[0].header[k] for k in ["RA_OBJ", "DEC_OBJ", "TESSMAG"]]
    if len(t) < 500:
        return None
    ss = pd.Series(y, index=pd.to_timedelta(t, unit="D"))
    flat = 1e6 * (ss / ss.rolling("30h", center=True, min_periods=80).median() - 1)
    roll = flat.rolling("40min", center=True, min_periods=15).median()
    deep = -roll.min()
    valid = np.isfinite(flat.values)
    for p, e, h in cats.get(tic, []):
        if p > 0 and e > 2450000:
            valid &= abs(phase(t, p, e - 2457000)) > max(
                0.06, h / 30 if h > 0 else 0.15
            )
    t, y = t[valid], flat.values[valid]
    if len(y) < 500:
        return None
    sig = mad(y)
    # Retain negative outliers for the deep eclipse test, drop only positive flares.
    k = y < 6 * sig
    return (sec, t[k], y[k], sig), [deep, *metadata]


def measure_each(obs, p, e, h, shift=0):
    rows = []
    for s, n, x, y, sig in events(obs, p, e, h, shift):
        if np.sum(x < -h / 2) < 5 or np.sum(x > h / 2) < 5:
            continue
        d, err, _, _ = regress(x, y, sig, h)
        if np.isfinite(d + err) and err > 0:
            rows.append((s, n, d, err))
    return pd.DataFrame(rows, columns=["sector", "cycle", "depth", "err"])


def stats(a):
    if not len(a):
        return (np.nan,) * 2
    return combine(a.depth, a.err)


def summarize(r, cats):
    obs = []
    raw = []
    for path in sorted(Path("data/lc").glob(f"{r.ticid}-*.fits")):
        sec = int(path.stem.split("-")[1])
        item = load(r.ticid, sec, cats)
        if item is None:
            continue
        o, m = item
        obs.append(o)
        raw.append(m)
    if not obs:
        return None
    p, e, h = r.period, r.time0bt, r.duration
    a = measure_each(obs, p, e, h)
    if len(a) < 2:
        return None
    d, err = stats(a)
    sec, serr = stats(measure_each(obs, p, e, h, p / 2))
    odd, oe = stats(a[a.cycle % 2 == 1])
    even, ee = stats(a[a.cycle % 2 == 0])
    ix = a.sector.between(r.first, r.last)
    ad, ae = stats(a[ix])
    xd, xe = stats(a[~ix])
    group = a.groupby("sector")
    sector_snr = [np.divide(*stats(g)) for _, g in group]
    return dict(
        tic=r.ticid,
        p=p,
        h=h,
        known=r.known,
        R=r.prad,
        obs=len(obs),
        events=len(a),
        deep=max(m[0] for m in raw),
        depth=d,
        snr=d / err,
        odd_diff=abs(odd - even) / np.hypot(oe, ee),
        secondary=sec / serr,
        chi=np.sum(((a.depth - d) / a.err) ** 2) / (len(a) - 1),
        original=ad / ae,
        later=xd / xe,
        positive=sum(x > 2 for x in sector_snr),
        ra=raw[0][1],
        dec=raw[0][2],
        mag=raw[0][3],
    )


if __name__ == "__main__":
    cats = catalog()
    rows = []
    for r in pd.read_csv(R / "targets.csv").itertuples():
        row = summarize(r, cats)
        if row:
            rows.append(row)
    df = pd.DataFrame(rows).sort_values("snr", ascending=False)
    df.to_csv(R / "checks.csv", index=False)
    print(len(df))
    print(
        df.query("snr>5 and positive>=2 and chi<5")
        .iloc[:30, :16]
        .round(2)
        .to_string(index=False)
    )
