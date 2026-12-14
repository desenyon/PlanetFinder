"""Differential CHIRON velocities for the two TOI-707 nights, with terrestrial controls."""

import itertools

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time, TimeDelta
from astropy.utils import iers
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar
from scipy.signal.windows import tukey
from toi707_gaia import CENTER
from toi707_inputs import CLOCK
from toi707_other import inputs, raw

iers.conf.auto_download = False
C = 299792458.0
SITE = EarthLocation.from_geodetic(-70.815, -30.165, 2215)
IDS = [1040966, 1040967, 1040996, 1040997]
# Use terrestrial O2 bands in two disjoint wavelength intervals.
OXYGEN = [(6869, 6903), (7592, 7675)]


def exposure(key):
    v, h = fits.getdata(raw / f"x{key}.fits", header=True)
    assert v.shape == (59, 3200, 2) and (np.diff(v[:, :, 0]) > 0).all()
    assert (
        h["OBJECT"] == "T0167342439"
        and h["IODCELL"] == "OUT"
        and h["OBSERVAT"] == "CTIO"
    )
    t = Time(h["DATE-OBS"], scale="utc", location=SITE) + TimeDelta(
        h["EXPTIME"] / 2, format="sec"
    )
    bc = CENTER.radial_velocity_correction(obstime=t).value
    pc = SkyCoord(h["RA"], h["DEC"], unit=("hourangle", "deg"))
    differences = [
        CENTER.radial_velocity_correction(
            obstime=Time(h[k], scale="utc", location=SITE)
        ).value
        - bc
        for k in ["EMMNWB", "EMMNWOB"]
    ]
    btjd = (t.tdb + t.light_travel_time(CENTER)).jd - 2457000
    meta = {
        "key": key,
        "btjd": btjd,
        "bc": bc,
        "offset_as": CENTER.separation(pc).arcsec,
        "meter_ms": max(abs(np.array(differences))),
    }
    return v.astype(float), meta


def segments(data):
    for i in range(59):
        w = data[:, i, :, 0]
        f = data[:, i, :, 1]
        w0 = np.median(w, axis=0)
        masks = [
            ("blue" if np.median(w0) < 5300 else "green", (w0 > 4650) & (w0 < 5850)),
            ("red", (w0 > 6000) & (w0 < 6500) & ((w0 < 6270) | (w0 > 6330))),
        ]
        masks.extend(("oxygen", (w0 > lo) & (w0 < hi)) for lo, hi in OXYGEN)
        for band, mask in masks:
            mask[:85] = False
            mask[-85:] = False
            for piece in np.split(
                np.where(mask)[0], np.where(np.diff(np.where(mask)[0]) != 1)[0] + 1
            ):
                if len(piece) < 500:
                    continue
                x = C * np.log(w[:, piece])
                y = np.nan_to_num(f[:, piece])
                y = y / np.median(y, axis=1)[:, None]
                y = np.clip(y, -0.2, 1.8)
                y = gaussian_filter1d(y, 1.25, axis=1) - gaussian_filter1d(
                    y, 22, axis=1
                )
                yield i, band, x, y


def difference(x, y, j, k, inject=0):
    # Quadratic-order accuracy is important here. Use cubic interpolation on a
    # common grid and move the two traces in opposite directions.
    a = CubicSpline(x[j], y[j])
    b = CubicSpline(x[k] + inject, y[k])
    grid = np.arange(
        max(x[j, 0], x[k, 0]) + 16000, min(x[j, -1], x[k, -1]) - 16000, 700.0
    )
    weight = tukey(len(grid), 0.15)

    def corr(s):
        v = a(grid - 0.5 * s) * weight
        u = b(grid + 0.5 * s) * weight
        return -(v @ u) / np.sqrt((v @ v) * (u @ u))

    z = np.arange(-20000, 20001, 2000)
    peak = z[np.argmin([corr(i) for i in z])]
    r = minimize_scalar(
        corr,
        method="bounded",
        bounds=(peak - 2100, peak + 2100),
        options={"xatol": 0.05},
    )
    return r.x, -r.fun


def run():
    data, meta = zip(*(exposure(k) for k in IDS))
    data = np.stack(data)
    info = pd.DataFrame(meta)
    rows = []
    for order, band, x, y in segments(data):
        for j, k in itertools.combinations(range(4), 2):
            v, cc = difference(x, y, j, k)
            test = difference(x, y, j, k, 500)[0] - v
            rows.append(
                {
                    "order": order,
                    "band": band,
                    "first": j,
                    "second": k,
                    "unadjusted": v,
                    "bary": v
                    + C
                    * (np.log1p(info.bc.iloc[k] / C) - np.log1p(info.bc.iloc[j] / C)),
                    "similarity": cc,
                    "inject_500": test,
                }
            )
    d = pd.DataFrame(rows)
    results = []
    for key in ["blue", "green", "red", "stellar", "oxygen"]:
        sub = d[d.band != "oxygen"] if key == "stellar" else d[d.band == key]
        val = "unadjusted" if key == "oxygen" else "bary"
        a = sub.pivot(index="order", columns=["first", "second"], values=val)
        assert a.notna().all().all()
        # Use the order as a block, keeping repeated exposures together.
        gap = a[[(0, 2), (0, 3), (1, 2), (1, 3)]].mean(axis=1)
        rng = np.random.default_rng(4121)
        boot = np.median(rng.choice(gap.to_numpy(), size=(4000, len(gap))), axis=1)
        first = a[(0, 1)].median()
        second = a[(2, 3)].median()
        results.append(
            {
                "band": key,
                "orders": len(a),
                "delta_ms": np.median(gap),
                "bootstrap_ms": np.std(boot),
                "pair1_ms": first,
                "pair2_ms": second,
                "pair_scale_ms": np.hypot(first, second) / 2,
                "median_corr": sub.similarity.median(),
                "median_inject": sub.inject_500.median(),
                "worst_injection_error": max(abs(sub.inject_500 - 500)),
            }
        )
    summary = pd.DataFrame(results)
    time = info.btjd.to_numpy()
    clocks = []
    for name, (p, e, _) in CLOCK.items():
        z = -np.sin(2 * np.pi * (time - e) / p)
        dv = z[2:].mean() - z[:2].mean()
        all_orders = summary[summary.band == "stellar"].iloc[0]
        floor = max(all_orders.bootstrap_ms, all_orders.pair_scale_ms)
        clocks.append(
            {
                "body": name,
                "projection": dv,
                "delta_1ms": dv,
                "noise_scale_ms": floor,
                "one_orbit_scale_ms": floor / abs(dv),
            }
        )
    for name, table in [
        ("visits", info),
        ("orders", d),
        ("delta", summary),
        ("power", pd.DataFrame(clocks)),
    ]:
        table.to_csv(f"toi707_chiron_{name}.csv", index=False, float_format="%.12g")
        if name != "orders":
            print(table.round(3).to_string(index=False))


if __name__ == "__main__":
    inputs()
    run()
