"""Test candidate timing in separate TESS sectors and compare alternate photometry."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from alternate_check import ephemeris, local
from expand import R
from inspect_lc import mad, phase
from survey import catalog, load
from vet import fit, predictions


def mask(t, y, tic, cats):
    k = np.isfinite(t + y)
    for p, e, h in cats.get(tic, []):
        if p > 0 and e > 2450000:
            k &= abs(phase(t, p, e - 2457000)) > max(0.06, h / 30 if h > 0 else 0.15)
    return t[k], y[k]


def quick(tic, cats):
    if tic == 437259912:
        files = Path("data/alternate").glob("*qlp*fits")
    else:
        files = Path("data/qlp").glob(f"{tic}-*.fits")
    for path in sorted(files):
        with fits.open(path) as hd:
            a = hd[1].data
            s = int(hd[0].header["SECTOR"])
            y = a["DET_FLUX" if "DET_FLUX" in a.names else "KSPSAP_FLUX"].astype(float)
            t = a["TIME"].astype(float)
            k = a["QUALITY"] == 0
            t, y = mask(t[k], y[k], tic, cats)
            if len(t) > 100:
                y = (y / np.median(y) - 1) * 1e6
                yield s, t, y, mad(y)


def obs_for(tic, cats, flux="PDCSAP_FLUX"):
    obs = []
    for path in sorted(Path("data/lc").glob(f"{tic}-*.fits")):
        s = int(path.stem.split("-")[1])
        result = load(tic, s, cats, flux)
        if result:
            obs.append(result[0])
    return sorted(obs, key=lambda item: item[0])


def depths(obs, p, e, h, shift=0):
    rows = []
    for s, t, y, sig in obs:
        for n, d, err in local(t, y, p, e, h, shift):
            rows.append([s, n, e + n * p + shift, d, err])
    return np.array(rows).reshape(-1, 5)


def summary(rows):
    if not len(rows):
        return np.nan, np.nan
    w = 1 / rows[:, -1] ** 2
    return np.average(rows[:, -2], weights=w), 1 / np.sqrt(w.sum())


def run(tic, cats):
    obs = obs_for(tic, cats)
    if tic == 437259912:
        p, e, h = ephemeris()
        first, last = 1, 96
    else:
        r = pd.read_csv(R / "targets.csv").query("ticid==@tic").iloc[0]
        p, e, h = r.period, r.time0bt, r.duration
        first, last = r["first"], r["last"]
    base = [o for o in obs if first <= o[0] <= last]
    test = [o for o in obs if not first <= o[0] <= last]
    qlp = list(quick(tic, cats))
    unseen = [o for o in qlp if o[0] not in {j[0] for j in obs}]
    print("TIC", tic, "fixed", p, e, h, flush=True)
    out = []
    for name, sub in [
        ("original", base),
        ("outside", test),
        ("QLP", qlp),
        ("QLP extra", unseen),
        ("SAP", obs_for(tic, cats, "SAP_FLUX")),
    ]:
        a = depths(sub, p, e, h)
        if not len(a):
            continue
        print(
            name,
            len(a),
            np.round(summary(a), 1),
            sorted(set(a[:, 0].astype(int).tolist())),
        )
        out.extend([[name, *q] for q in a])
    pd.DataFrame(
        out,
        columns=["source", "sector", "cycle", "expected_btjd", "ppm", "white_error"],
    ).to_csv(R / f"{tic}_timing.csv", index=False)
    combined = obs + unseen
    (pf, ef, hf, d), cov = fit(combined, p, e, h)
    if tic in (437259912, 306990399, 317597583, 298070500):
        g = pd.read_csv(f"data/{tic}-gaia.csv").iloc[0]
        predictions(pf, ef, hf, cov, g.ra, g.dec, f"round2/{tic}_")
    allrows = depths(combined, pf, ef, hf)
    d0, err = summary(allrows)
    odd = summary(allrows[allrows[:, 1] % 2 == 1])
    even = summary(allrows[allrows[:, 1] % 2 == 0])
    second = summary(depths(combined, pf, ef, hf, pf / 2))
    print(
        "odd/even",
        np.round([*odd, *even], 1),
        "half-phase",
        np.round(second, 1),
        flush=True,
    )
    return dict(
        tic=tic,
        P=pf,
        E=ef,
        hours=hf,
        ppm=d,
        perr=np.sqrt(cov[0, 0]),
        derr=np.sqrt(cov[3, 3]),
        odd=odd[0],
        even=even[0],
        half=second[0],
        half_err=second[1],
        N=len(allrows),
        formal_depth=d0,
        formal_err=err,
    )


if __name__ == "__main__":
    cats = catalog()
    rows = [
        run(i, cats)
        for i in [
            437259912,
            306990399,
            63898957,
            298070500,
            317597583,
            18018496,
            21745087,
            359271092,
        ]
    ]
    pd.DataFrame(rows).to_csv(R / "fits.csv", index=False)
