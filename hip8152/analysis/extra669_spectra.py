"""Register CHIRON, NRES and TRES to the same FEROS reference, in m/s."""

import re

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time, TimeDelta
from extra669_inputs import REF, extract, manifest, raw
from feros import C, mad
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.signal import correlate
from toi669_feros import CLOCK, TARGET, read

SITES = {
    "ctio": (-70.815, -30.165, 2215),
    "flwo": (-110.8783, 31.681, 2320),
    "cpt": (20.8107, -32.3794, 1798),
    "tlv": (34.763, 30.596, 875),
    "lsc": (-70.806, -30.167, 2200),
}


def multispec(h):
    fields = "".join(h[k].ljust(68) for k in h if k.startswith("WAT2_"))
    w = []
    for s in re.findall(r'spec\d+ = "([^"]+)"', fields):
        a = np.fromstring(s, sep=" ")
        assert len(a) == 20 and list(a[5:15]) == [2304, 0, 0, 0, 1, 0, 2, 5, 1, 2304]
        w.append(np.polynomial.legendre.legval(np.linspace(-1, 1, 2304), a[15:]))
    return np.array(w)


def observation(name):
    if name.startswith("nres"):
        with extract(raw / name) as f:
            h = f[0].header
            assert h["OBJECT"] == "TIC124573851"
            site = h["SITEID"]
            w = f["WAVESPEC"].data * 10
            d = f["SPECFLAT"].data.astype(float)
            counts = np.median(f["SPECRAW"].data)
            pointing = SkyCoord(h["RA"] * 15, h["DEC"], unit="deg")
            assert w.shape == d.shape == (67, 4096)
    else:
        h = fits.getheader(raw / name)
        assert h["OBJECT"] == "T0124573851"
        d = fits.getdata(raw / name).astype(float)
        pointing = SkyCoord(h["RA"], h["DEC"], unit=("hourangle", "deg"))
        if name.startswith("ex104"):
            assert h["OBSERVAT"] == "CTIO" and h["IODCELL"] == "OUT"
            site = "ctio"
            w, d = d[:, :, 0], d[:, :, 1]
            assert w.shape == (59, 3200)
        else:
            assert name == "ex16976"
            site = "flwo"
            w = multispec(h)
            assert d.shape == w.shape == (51, 2304)
        counts = np.nanmedian(d)
    assert np.min(np.diff(w)) > 0
    loc = EarthLocation.from_geodetic(*SITES[site])
    start = Time(h["DATE-OBS"], scale="utc", location=loc)
    t = start + TimeDelta(h["EXPTIME"] / 2, format="sec")
    bjd = (t.tdb + t.light_travel_time(TARGET)).jd
    correction = TARGET.radial_velocity_correction(obstime=t).value
    stamp = h.get("BJD", h.get("WS_BJD", np.nan))
    if site == "flwo":
        assert abs(correction - h["BCV"] * 1000) < 15
    delta = 0.0
    if site == "ctio":
        meters = [
            Time(h[key], scale="utc", location=loc) for key in ("EMMNWB", "EMMNWOB")
        ]
        delta = max(
            abs(TARGET.radial_velocity_correction(obstime=e).value - correction)
            for e in meters
        )
    meta = {
        "id": name,
        "site": site,
        "date": h["DATE-OBS"][:10],
        "btjd": bjd - 2457000,
        "separation_as": pointing.separation(TARGET).arcsec,
        "median_counts": counts,
        "bary_ms": correction,
        "meter_span_ms": delta,
        "stamp_delta_s": (stamp - bjd) * 86400,
        "pipeline_kms": h.get("RVCC", np.nan),
    }
    # Ciddor (1996) standard air dispersion, wavelength in microns.
    if name.startswith("nres"):
        s = (1.0e4 / w) ** 2
        w = w / (1.0 + 1.0e-8 * (5792105.0 / (238.0185 - s) + 167917.0 / (57.362 - s)))
    x = C * (np.log(w) + np.log1p(correction / C))
    return meta, x, d


def prepare(y):
    y = np.nan_to_num(y)
    scale = max(np.median(y), mad(y), 1.0e-6)
    v = np.clip(y / scale, -0.5, 1.6)
    return np.clip(v - gaussian_filter1d(v, 24), -0.7, 0.28)


def register(x, y, ref):
    # Wide blind search. A shared peak across orders is a prerequisite
    # for attempting a small shift about the target velocity.
    groups = []
    for z, b in zip(x, y):
        if not 4700 < np.exp(np.median(z) / C) < 6500:
            continue
        u = np.arange(z[0] + 150000, z[-1] - 150000, 1200.0)
        m = prepare(np.interp(u, z, b))
        v = prepare(ref(u))
        r = correlate(m, v, "same") / (np.linalg.norm(m) * np.linalg.norm(v))
        groups.append(r[len(u) // 2 - 180 : len(u) // 2 + 181])
    groups = np.array(groups)
    r = np.median(groups, axis=0)
    j = r.argmax()
    good = sum(abs(groups.argmax(axis=1) - 180) <= 4)
    return {
        "peak_kms": 1.2 * (j - 180),
        "cc": r[j],
        "cc_far": max(r[np.abs(np.arange(len(r)) - 180) > 16]),
        "aligned": good,
        "n_orders": len(groups),
        "usable": (abs(j - 180) <= 3 and good > 0.7 * len(groups)),
    }


def shift(x, y, ref, inject=0.0):
    # Local background plus quadratic response times a shifted stellar template.
    # Keep a fixed order mask for the symmetric calibration shifts.
    v = 0.0
    q = (x - x.mean()) / np.ptp(x)
    poly = np.column_stack([np.ones(len(x)), q, q * q])
    if inject:
        # Shift observations on the log grid, including interpolation noise.
        y = CubicSpline(x, y)(x - inject)
    mask = (y > 0) & (y < 2.5 * np.median(y))
    for _ in range(6):
        r = ref(x - v)
        a = np.column_stack([poly * r[:, None], poly])
        b = np.linalg.lstsq(a[mask], y[mask], rcond=None)[0]
        resid = y - a @ b
        jac = -ref(x - v, 1) * (poly @ b[:3])
        deriv = jac - a @ np.linalg.lstsq(a[mask], jac[mask], rcond=None)[0]
        v += (resid[mask] @ deriv[mask]) / (deriv[mask] @ deriv[mask])
        mask = abs(resid) < 5 * mad(resid[mask])
    err = np.std(resid[mask], ddof=7) / np.linalg.norm(deriv[mask])
    return v, err


def orders(x, y, ref):
    out = []
    centers = np.median(x, axis=1)
    for j in np.argsort(centers):
        z, d = x[j], y[j]
        center = np.exp(centers[j] / C)
        if not 4700 < center < 6500:
            continue
        # Halfway between order centers to avoid double-counting overlaps.
        lo = 0.5 * (centers[j] + max(centers[centers < centers[j]]))
        hi = 0.5 * (centers[j] + min(centers[centers > centers[j]]))
        use = (z > lo) & (z < hi) & np.isfinite(d) & (abs(d) > 0.2)
        use[:100] = use[-100:] = False
        z, d = z[use], d[use]
        assert len(z) > 750
        d = np.minimum(d, 3 * np.median(d))
        v, e = shift(z, d, ref)
        plus = shift(z, d, ref, 100)[0]
        minus = shift(z, d, ref, -100)[0]
        out.append(
            {
                "order": j,
                "center": center,
                "v": v,
                "err": e,
                "gain": (plus - minus) / 200,
            }
        )
    return pd.DataFrame(out)


def predicted(t):
    return np.array(
        [
            -k * np.sin(2 * np.pi * (t - e) / p)
            for k, (p, e, _) in zip([4.26, 2.711], CLOCK.values())
        ]
    )


def reduce():
    x, y, _ = read(REF)
    ref = CubicSpline(x, y / np.median(y))
    info = []
    tables = []
    for row in manifest():
        name = row["file"]
        if not name.startswith(("nres", "ex104", "ex16976")):
            continue
        meta, z, d = observation(name)
        meta.update(register(z, d, ref))
        info.append(meta)
        print(
            name,
            meta["site"],
            round(meta["peak_kms"], 2),
            meta["aligned"],
            meta["usable"],
            flush=True,
        )
        if meta["usable"]:
            fit = orders(z, d, ref)
            fit["id"] = name
            tables.append(fit)
    catalog = pd.DataFrame(info)
    catalog["b_ms"], catalog["c_ms"] = predicted(catalog.btjd.to_numpy())
    catalog.to_csv("extra669_spectra.csv", index=False, float_format="%.10g")
    pd.concat(tables).to_csv(raw / "extra669_orders.csv", index=False)


if __name__ == "__main__":
    reduce()
