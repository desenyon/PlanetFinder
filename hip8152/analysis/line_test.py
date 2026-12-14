"""Relative CHIRON order shifts and TRES report values. Diagnostic only."""

from pathlib import Path
from astropy.units import day

from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import EarthLocation
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar
from scipy.interpolate import CubicSpline
import re, numpy as np, pandas as pd
from uves import spectrum
from independent_flux import star, P, E

raw = Path("raw")
C = 299792458.0
ctio = EarthLocation.from_geodetic(-70.8065, -30.169, 2215)
tres = EarthLocation.from_geodetic(-110.878, -31.681, 2344)


def read(f, site):
    hdr = fits.getheader(f)
    t = (
        Time(hdr["DATE-OBS"], scale="utc", location=site)
        + hdr["EXPTIME"] / 172800.0 * day
    )
    bt = (t.tdb + t.light_travel_time(star)).jd - 2457000
    bc = star.radial_velocity_correction(obstime=t).to_value("m/s")
    return bt, bc


def order_shifts(ref, data, correction):
    shifts = []
    w, f = ref
    model = CubicSpline(w, gaussian_filter1d(f, 1.2))
    for second in data:
        x, y = second[350:-350].T.astype(float)
        if not (4760 < x.min() and x.max() < 5720 and np.median(y) > 30):
            continue
        b = y / gaussian_filter1d(y, 50)

        def loss(dv):
            z = model(x * np.exp((correction - dv) / C)) - b
            return np.mean(np.log1p((z / 0.25) ** 2))

        result = minimize_scalar(loss, bounds=(-4000, 4000), method="bounded")
        shifts.append(result.x)
    return np.array(shifts)


def run():
    records = []
    for f in sorted(raw.glob("104*.fits")):
        t, bc = read(f, ctio)
        records.append((t, bc, f))
    _, bc0, w0, f0, _ = spectrum(sorted(raw.glob("ADP.2025*.fits"))[0])
    data = w0, f0
    rows = []
    for t, bc, f in sorted(records):
        shifts = order_shifts(data, fits.getdata(f), bc - bc0)
        print(f, t, bc, len(shifts), np.percentile(shifts, [5, 50, 95]))
        rows.append(
            dict(
                instrument="CHIRON",
                night=fits.getheader(f)["DATE-OBS"][:10],
                rv=np.median(shifts),
                orders=len(shifts),
                order_scatter=np.median(abs(shifts - np.median(shifts))) * 1.4826,
                t=t,
            )
        )
    for fid, pid in [(6034, 6033), (235009, 234991)]:
        f = raw / f"{fid}.fits"
        t, bc = read(f, tres)
        assert abs(fits.getheader(f)["BCV"] * 1000 - bc) < 100
        v = (
            np.array(
                [
                    float(x)
                    for x in re.findall(
                        rb"RV +[=] +([0-9.]+) km/s", (raw / f"{pid}.ps").read_bytes()
                    )
                ]
            )
            * 1000
        )
        print(f, v)
        rows.append(
            dict(
                instrument="TRES",
                night=fits.getheader(f)["DATE-OBS"][:10],
                rv=np.median(v),
                t=t,
            )
        )
    d = pd.DataFrame(rows)
    d["phase_model"] = -0.803 * np.sin(2 * np.pi * (d.t - E) / P)
    g = (
        d.groupby(["instrument", "night"])
        .agg(
            exposures=("t", "size"),
            median_ms=("rv", "median"),
            within_night_range_ms=("rv", lambda v: np.ptp(v) if len(v) > 1 else np.nan),
            order_scatter_ms=("order_scatter", "median"),
            candidate_ms=("phase_model", "median"),
        )
        .reset_index()
    )
    for k in ["median_ms", "candidate_ms"]:
        g[k] -= g.groupby("instrument")[k].transform("first")
    print(g.round(3).to_string(index=False))
    g.to_csv("line_test.csv", index=False, float_format="%.4f")


if __name__ == "__main__":
    run()
