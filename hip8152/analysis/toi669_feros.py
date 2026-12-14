"""Pairwise independent FEROS comparisons and injection sensitivity in m/s."""

import csv
from itertools import combinations

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from feros import C, chunk
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from toi669_inputs import CLOCK, raw

iers.conf.auto_download = False
TARGET = SkyCoord(158.90066, -5.18168, unit="deg")


def read(name):
    h = fits.getheader(raw / name)
    assert h["SPECSYS"] == "BARYCENT" and h["SPEC_RES"] == 48000
    assert h["ESO OBS TARG NAME"] == "TOI-669" and h["PROG_ID"] == "0103.A-9008(A)"
    assert (
        abs(h["ESO TEL TARG ALPHA"] - 103536.152) < 0.1
        and abs(h["ESO TEL TARG DELTA"] + 51054) < 1
    )
    site = EarthLocation.from_geodetic(
        *[h["ESO TEL GEO" + k] for k in ["LON", "LAT", "ELEV"]]
    )
    mid = Time(
        h["MJD-OBS"] + h["EXPTIME"] / 172800, scale="utc", format="mjd", location=site
    )
    t = (mid.tdb + mid.light_travel_time(TARGET)).jd - 2457000
    shift = C * (
        np.log1p(TARGET.radial_velocity_correction(obstime=mid).value / C)
        - np.log1p(h["ESO DRS BARYCORR"] * 1000 / C)
    )
    d = fits.getdata(raw / name, 1)[0]
    x = C * np.log(d["WAVE"].astype(float)) + shift
    y = d["FLUX"].astype(float)
    assert np.all(np.isfinite(x + y)) and np.min(np.diff(x)) > 0
    b, c = [
        -v * np.sin(2 * np.pi * (t - e) / p)
        for v, (p, e, _) in zip([4.26, 2.711], CLOCK.values())
    ]
    # Reject large excursions (cosmic rays and extraction spikes) symmetrically.
    from scipy.ndimage import median_filter

    middle = median_filter(y, 41)
    ok = (y > 0) & (y < 1.8 * middle)
    y = np.interp(x, x[ok], y[ok])
    return (
        x,
        y,
        {
            "id": name,
            "obs_correction": C
            * np.log1p(TARGET.radial_velocity_correction(obstime=mid).value / C),
            "progenitor": h["PROV1"],
            "btjd": t,
            "snr": h["SNR"],
            "bary_update_ms": shift,
            "b_ms": b,
            "c_ms": c,
        },
    )


def compare(a, b, sky=False):
    x, y, _ = a
    u, v, _ = b
    if sky:
        x = x - a[2]["obs_correction"]
        u = u - b[2]["obs_correction"]
    ref = CubicSpline(x, gaussian_filter1d(y, 0.65))
    obs = CubicSpline(u, v)
    wave = np.exp(u / C)
    values = []
    segments = [6865, 6890, 7590, 7615, 7640, 7665] if sky else range(4200, 5700, 25)
    for start in segments:
        m = (wave >= start) & (wave < start + 25)
        if np.mean(v[m] <= 0) > 0.03:
            continue
        dx = u[m]
        # Interpolate the observation, independently of the template.
        center, err, _ = chunk(dx, v[m], ref)
        up, down = [chunk(dx, obs(dx - j), ref)[0] for j in [100, -100]]
        values.append((start, center, err, (up - down) / 200))
    return pd.DataFrame(values, columns=["wave", "rv", "err", "gain"])


def run():
    with open("toi669.tsv") as f:
        rawdata = [
            read(r["file"])
            for r in csv.DictReader(f, delimiter="\t")
            if r["file"].startswith("ADP.")
        ]
    visits = pd.DataFrame([s[-1] for s in rawdata])
    assert (
        len(visits) == visits.progenitor.nunique() == 3
        and visits.btjd.is_monotonic_increasing
    )
    rows = []
    rng = np.random.default_rng(6692019)
    for i, j in combinations(range(3), 2):
        for sky in [False, True]:
            forward = compare(rawdata[i], rawdata[j], sky)
            reverse = compare(rawdata[j], rawdata[i], sky)
            pair = forward.merge(reverse, on="wave", suffixes=["_f", "_r"])
            for band, q in (
                [("observer_frame", pair)]
                if sky
                else [
                    ("all", pair),
                    ("blue", pair[pair.wave < 5000]),
                    ("green", pair[pair.wave >= 5000]),
                ]
            ):
                vel = ((q.rv_f - q.rv_r) / 2).to_numpy()
                gain = ((q.gain_f + q.gain_r) / 2).to_numpy()
                wt = (2 / (q.err_f**2 + q.err_r**2)).to_numpy()
                # Resample adjacent 50 Angstrom pairs of chunks together.
                g = np.unique(np.floor((q.wave - 4200) / 50), return_inverse=True)[1]
                n = g.max() + 1
                boot = rng.integers(n, size=(5000, n))
                res = np.bincount(g, weights=wt * vel)[boot].sum(axis=1) / np.bincount(
                    g, weights=wt * gain
                )[boot].sum(axis=1)
                b = visits.b_ms[j] - visits.b_ms[i]
                c = visits.c_ms[j] - visits.c_ms[i]
                rows.append(
                    {
                        "first": i,
                        "second": j,
                        "band": band,
                        "chunks": len(q),
                        "rv_ms": wt @ vel / (wt @ gain),
                        "block_ms": res.std(ddof=1),
                        "formal_ms": 1 / np.sqrt(wt.sum()),
                        "gain": np.average(gain, weights=wt),
                        "b_ms": b,
                        "c_ms": c,
                    }
                )
    for name, frame in [("feros", visits), ("pairs", pd.DataFrame(rows))]:
        print(frame.round(4).to_string(index=False))
        frame.to_csv("toi669_" + name + ".csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
