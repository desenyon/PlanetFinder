"""Independent difference photometry on Kepler target pixels, calibrated on the catalogued transits."""

import sys

import numpy as np
import pandas as pd
from astropy.io import fits

from khunt import D, R, phase
from kvets import kernel

K = 10130039
sub = R


def signals():
    if K==11259686:
        f=pd.read_csv(R/"frozen/single6.csv").query("kic==@K and 18<p<19")
        r=f.iloc[0]
        return {"test":(r.p,r.e,r.h),"b":(34.4359387,193.038,5.82)}
    if K==9412623:
        f=pd.read_csv(R/"frozen/single4.csv").query("kic==@K")
        sig={}
        for key,p in [("test",11.15866),("outer",18.61668)]:
            r=f[abs(f.p-p)<.0001].iloc[0]
            sig[key]=(r.p,r.e,r.h)
        sig["b"]=(6.1082945,131.8756,3.493)
        return sig
    f = pd.read_csv(R / ("frozen/A.csv" if K == 10130039 else "frozen/G.csv"))
    r = f.query("kic==@K").iloc[0]
    sig = {"test": (r.p, r.e, r.h)}
    for x in pd.read_csv(D / "koi.csv").query("kepid==@K").itertuples():
        sig[x.kepler_name[-1]] = (x.koi_period, x.koi_time0bk, x.koi_duration)
    return sig


def quarter(q):
    with fits.open(D / f"pixels/{K}-{q}.fits.gz") as f:
        m = f[2].data
        hd = f[2].header
        a = f[1].data
        t = a["TIME"].astype(float)
        y = a["FLUX"][:, m > 0].astype(float)
        ok = (a["QUALITY"] == 0) & np.isfinite(t + y.sum(axis=1))
        ap = (m[m > 0] & 2) > 0
        t, y = t[ok], y[ok]
        row, col = np.where(m > 0)
        x, yoff = col + 1 - hd["CRPIX1"], row + 1 - hd["CRPIX2"]
        east, north = [
            (hd[f"PC{i}_1"] * x + hd[f"PC{i}_2"] * yoff) * hd[f"CDELT{i}"] * 3600
            for i in (1, 2)
        ]
    median = np.median(y, axis=0)
    y = 1e6 * y / median[ap].sum()
    center = np.array([east, north]) @ np.where(ap, median, 0) / median[ap].sum()
    s = signals()
    out = []
    images = []
    for name, (p, e, h) in s.items():
        use = np.ones(len(t), bool)
        for other, (po, eo, ho) in s.items():
            if other != name:
                use &= abs(phase(t, po, eo)) * 24 > 0.8 * ho + 0.55
        dx = phase(t, p, e) * 24
        n = np.rint((t - e) / p).astype(int)
        ix = np.flatnonzero(use & (abs(dx) < max(2.6, 1.85 * h)))
        if len(ix) == 0:
            continue
        for i in np.split(ix, np.flatnonzero(np.diff(n[ix])) + 1):
            d = dx[i]
            templ = kernel(d, h)
            if (
                (d < -0.65 * h).sum() < 2
                or (d > 0.65 * h).sum() < 2
                or templ.sum() < 0.43 * max(1, h / 0.4904)
            ):
                continue
            v = d - d.mean()
            z = templ - templ.mean() - v * (v @ templ) / (v @ v)
            w = z @ z
            if w < 0.03:
                continue
            diff = -(z @ y[i]) / w
            amp = diff[ap].sum()
            # Broad cut on aperture outliers. Keep identical events for every pixel.
            if abs(amp) * np.sqrt(w) > 1100:
                continue
            ex, ny = (np.array([east, north]).T - center).T[:, ap] @ diff[ap]
            out.append([q, name, n[i[0]], w, amp, ex, ny, diff.sum()])
            if name == "test":
                images.append([w, *diff])
    if images:
        ar = np.array(images)
        di = np.average(ar[:, 1:], axis=0, weights=ar[:, 0])
        pd.DataFrame(
            dict(row=row, col=col, east=east, north=north, ap=ap, mean=median, diff=di)
        ).to_csv(sub / f"pix-{q}.csv", index=False)
    return out


def summarize(v):
    w = v.w.values
    a = v[["amp", "ex", "ny", "full"]].values
    b = np.average(a, weights=w, axis=0)
    x = np.r_[b[0], b[1:3] / b[0], b[3]]
    res = a - b
    res[:, 1:3] = (a[:, 1:3] - a[:, [0]] * x[1:3]) / b[0]
    unc = np.sqrt(np.sum((res * w[:, None]) ** 2, axis=0)) / w.sum()
    return [len(w), *x, *unc]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        K = int(sys.argv[1])
        sub = R / str(K)
        sub.mkdir(exist_ok=True)
    rows = []
    for q in range(1, 18):
        if (D / f"pixels/{K}-{q}.fits.gz").exists():
            rows.extend(quarter(q))
    f = pd.DataFrame(rows, columns="q name n w amp ex ny full".split())
    f.to_csv(sub / "pixel_events.csv", index=False)
    rows = [[key, *summarize(v)] for key, v in f.groupby("name")]
    rows.extend(
        [
            ["rotation" + str(k), *summarize(v)]
            for k, v in f[f.name == "test"].groupby(f.q % 4)
        ]
    )
    tab = pd.DataFrame(
        rows,
        columns="signal count amp east north full err east_err north_err full_err".split(),
    )
    tab.to_csv(sub / "location.csv", index=False)
    print(tab.round(3).to_string(index=False))
