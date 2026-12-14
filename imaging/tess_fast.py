"""Use the fastest TESS light curves once per sector for TIC 271546110."""

import re
from pathlib import Path

import batman
import numpy as np
import pandas as pd
import requests
from astropy.io import fits

from imaging.reserved import delta
from imaging.windows import WORK
from qlp import fetch

TIC = 271546110
MODELS = pd.read_csv(WORK.parents[1] / "results/k5/9412623/fits.csv").query("rs==1.65")
URL = "https://stpubdata.s3.amazonaws.com/"


def light(s):
    if s < 74:
        fetch((TIC, s))
        path = Path(f"data/qlp/{TIC}-{s}.fits")
        col = "KSPSAP_FLUX"
    else:
        path = WORK / f"raw/fast_{s}.fits"
        col = "PDCSAP_FLUX"
        if not path.exists():
            prefix = f"tess/public/tid/s{s:04}/0000/0002/7154/6110/"
            listing = requests.get(
                URL, params={"list-type": 2, "prefix": prefix}, timeout=40
            )
            listing.raise_for_status()
            (key,) = re.findall(r"<Key>([^<]*fast-lc.fits)</Key>", listing.text)
            result = requests.get(URL + key, timeout=100)
            result.raise_for_status()
            path.write_bytes(result.content)
    with fits.open(path) as hd:
        assert hd[0].header["TICID"] == TIC and hd[0].header["SECTOR"] == s
        a = hd[1].data
        t = a["TIME"].astype(float) + 2167
        y = a[col].astype(float)
        good = (a["QUALITY"] == 0) & np.isfinite(t + y) & (y > 0)
        flux = None
        if s >= 74:
            h = hd[1].header
            flux = np.median(a["SAP_FLUX"][good]) * h["CROWDSAP"] / h["FLFRCSAP"]
        t, y = t[good], y[good]
        y = (y / np.median(y) - 1) * 1e6
        cad = np.median(np.diff(t)) * 24
        assert s < 74 or abs(cad * 3600 - 20) < 0.01
        return t, y, cad, mad(np.diff(y)) / np.sqrt(2), flux


def mad(x):
    return 1.4826 * np.median(abs(x - np.median(x)))


def template(r, cad):
    z = batman.TransitParams()
    z.t0 = 0.0
    z.per = r.p
    z.ecc = 0.0
    z.w = 90.0
    z.a = 4.2083 * 1.41 ** (1 / 3) * r.p ** (2 / 3) / r.rs
    z.limb_dark = "quadratic"
    z.u = [0.32, 0.28]
    z.rp = r.k
    z.inc = np.degrees(np.arccos(r.b / z.a))
    x = np.arange(0, 5, 0.001)
    m = batman.TransitModel(z, x / 24, exp_time=cad / 24, supersample_factor=21)
    y = 1 - m.light_curve(z)
    return lambda hours: np.interp(abs(hours), x, y / y[0], right=0)


def measure(data, r):
    # Optimistic Poisson benchmark with perfect background, no dilution and
    # the highest inferred full-PSF count rate applied to every sector.
    peak = max(v[-1] for v in data.values() if v[-1] is not None)
    seconds = 0.0
    events = []
    for s, (t, y, cad, sig, _) in data.items():
        shape = template(r, cad)
        seconds += cad * 3600 * np.sum(shape(24 * delta(t, r.p, r.epoch)) ** 2)
        mask = np.ones(len(t), bool)
        for other in MODELS.itertuples():
            if other.key != r.key:
                mask &= abs(delta(t, other.p, other.epoch)) * 24 > other.h / 2 + 1
        off = mask & (abs(delta(t, r.p, r.epoch)) * 24 > r.h / 2 + 1)
        for j, shift in enumerate(
            np.r_[0.0, np.linspace(1.5 * r.h, 24 * r.p - 1.5 * r.h, 301)]
        ):
            e = r.epoch + shift / 24
            mids = e + r.p * np.arange(
                np.ceil((t[0] - e) / r.p), 1 + np.floor((t[-1] - e) / r.p)
            )
            for mid, (i, k) in zip(
                mids, np.searchsorted(t, mids[:, None] + np.array([-10, 10]) / 24)
            ):
                valid = (off if j else mask)[i:k]
                x = 24 * (t[i:k][valid] - mid)
                z = y[i:k][valid]
                if len(x) < 7:
                    continue
                use = abs(z - np.median(z)) < 6 * max(sig, mad(z))
                x, z = x[use], z[use]
                if (
                    cad * min(sum(x < -0.6 * r.h), sum(x > 0.6 * r.h)) < 0.35 * r.h
                    or cad * sum(abs(x) < 0.5 * r.h) < 0.6 * r.h
                ):
                    continue
                model = shape(x)
                a = np.column_stack((np.ones(len(x)), x))
                v = model - a @ np.linalg.lstsq(a, model, rcond=None)[0]
                events.append((j, s, -v @ z / sig**2, v @ v / sig**2))
    d = pd.DataFrame(events, columns=["trial", "sector", "score", "info"])
    g = d.groupby("trial")[["score", "info"]].sum()
    dep = g.score[0] / g["info"][0]
    se = g["info"][0] ** -0.5
    z = g.score / g["info"] ** 0.5
    scale = z.drop(0).std()
    b = d[d.trial == 0].groupby("sector")[["score", "info"]].sum()
    cluster = (
        np.linalg.norm(b.score - b["info"] * dep)
        * np.sqrt(len(b) / (len(b) - 1))
        * se**2
    )
    return {
        "key": r.key,
        "depth": dep,
        "error": max(se, se * scale, cluster),
        "shifts": len(z) - 1,
        "rate": peak,
        "hours": seconds / 3600,
        "shot_ppm": 1e6 / np.sqrt(peak * seconds),
    }


if __name__ == "__main__":
    (WORK / "raw").mkdir(parents=True, exist_ok=True)
    data = {s: light(s) for s in [14, 15, 40, 41, 74, 75, 81, 82]}
    results = pd.DataFrame([measure(data, r) for r in MODELS.itertuples()])
    print(results.round(3).to_string(index=False))
    results.to_csv(WORK / "fast.csv", index=False)
