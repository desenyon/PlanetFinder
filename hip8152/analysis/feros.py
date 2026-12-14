"""Velocity difference at two FEROS visits. All velocities in m/s."""

import io
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from independent_flux import E, P, phase
from rv import orbits
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.signal import correlate, correlation_lags

from feros_fetch import IDS, raw

C = 299792458.0
R = 48000.0
BANDS = {"blue": (4200, 5000), "green": (5000, 5700), "all": (4200, 5700)}
STAR = SkyCoord(26.209202194235456, -18.401445887520197, unit="deg")


def observation(f):
    h = fits.getheader(raw / (f + ".fits"))
    parent = h["PROV1"]
    src = subprocess.check_output(["gzip", "-dc", str(raw / (parent + ".Z"))])
    orig = fits.getheader(io.BytesIO(src))
    for k in [
        "MJD-OBS",
        "ESO TEL TARG ALPHA",
        "ESO TEL TARG DELTA",
        "ESO OBS TARG NAME",
    ]:
        assert h[k] == orig[k]
    assert h["ESO OBS TARG NAME"].replace(" ", "") == "BD-19302"
    assert abs(h["ESO TEL TARG ALPHA"] - 14450.32) < 0.1
    assert abs(h["ESO TEL TARG DELTA"] + 182403.3) < 0.2
    assert (
        h["SPECSYS"] == "BARYCENT"
        and h["SPEC_RES"] == R
        and h["PROG_ID"] == "114.27SJ.001"
    )
    assert h["ESO INS LAMP3 ST"] and h["ESO INS LAMP3 NAME"] == "ThAr+Ne"
    site = EarthLocation.from_geodetic(
        *[h["ESO TEL GEO" + k] for k in ["LON", "LAT", "ELEV"]]
    )
    mid = Time(
        h["MJD-OBS"] + h["EXPTIME"] / 172800, scale="utc", format="mjd", location=site
    )
    t = (mid.tdb + mid.light_travel_time(STAR)).jd - 2457000
    v = STAR.radial_velocity_correction(obstime=mid).value
    pipeline = h["ESO DRS BARYCORR"] * 1000
    # Replace the pipeline correction in log wavelength, once only.
    change = C * (np.log1p(v / C) - np.log1p(pipeline / C))
    return {
        "id": f,
        "progenitor": parent,
        "snr": h["SNR"],
        "selected_lines": h["ESO PRO REC1 WLC QC FIB1 NLINSEL"],
        "rms_A": h["ESO PRO REC1 WLC QC FIB1 LINE RESIDRMS"],
        "btjd": t,
        "phase_hr": phase(t, P, E),
        "header_mps": pipeline,
        "astropy_mps": v,
        "change_mps": change,
    }


def predict():
    d = pd.DataFrame([observation(f) for f in IDS])
    path = Path(__file__).resolve().parents[1] / "measurements/velocity_controls.csv"
    model = pd.read_csv(path).query("reduction=='ESO' and model=='baseline'").iloc[0]
    for k, (p, e) in zip(["b", "c", "K"], orbits):
        d[k if k != "K" else "d"] = -model[k] * np.sin(2 * np.pi * (d.btjd - e) / p)
    return d


def reference(f):
    path = raw / (f + ".s1d.fits")
    h = fits.getheader(path)
    assert h["SPECSYS"] == "BARYCENT" and h["SPEC_RES"] == 140000
    a = fits.getdata(path, 1)
    w = a["WAVE_AIR"].ravel()
    y = a["FLUX"].ravel().astype(float)
    ok = (w > 4150) & (w < 5750) & np.isfinite(y) & (a["QUAL"].ravel() == 0)
    x = C * np.log(w[ok])
    dv = np.median(np.diff(x))
    assert 490 < dv < 510
    # Gaussian instrumental profiles, nearly constant spacing in log wavelength.
    grid = np.arange(x[0], x[-1], dv)
    width = C * np.sqrt(R**-2 - h["SPEC_RES"] ** -2) / 2.35482
    y = gaussian_filter1d(np.interp(grid, x, y[ok]), width / dv)
    return CubicSpline(grid, y / np.median(y), extrapolate=False)


def spectrum(row):
    path = raw / (row.id + ".fits")
    h = fits.getheader(path, 1)
    assert h["TUCD1"] == "em.wl;obs.atmos" and h["TUNIT1"] == "angstrom"
    d = fits.getdata(path, 1)
    w = d["WAVE"].ravel()
    y = d["FLUX"].ravel().astype(float)
    assert not np.isfinite(d["ERR"]).any()
    ok = (w > 4150) & (w < 5750) & np.isfinite(y)
    return C * np.log(w[ok]) + row.change_mps, y[ok] / np.median(y[ok])


def scan(data, ref):
    x, y = data
    u = np.arange(C * np.log(4200), C * np.log(5700), 1000.0)

    def filt(a):
        v = np.clip(a, 0, 2)
        return v - gaussian_filter1d(v, 25)

    a = filt(np.interp(u, x, y))
    b = filt(ref(u))
    z = correlate(a, b) / np.linalg.norm(a) / np.linalg.norm(b)
    lag = correlation_lags(a.size, b.size)
    ok = abs(lag) <= 120
    i = np.argmax(np.where(ok, z, -np.inf))
    return lag[i] * 1000, z[i], max(z[ok & (abs(lag - lag[i]) > 20)])


def mad(a):
    return 1.4826 * np.median(abs(a - np.median(a)))


def chunk(x, y, ref):
    # Each chunk fits a quadratic continuum, additive background and velocity.
    # Refit after rejecting large outliers. The error column in FEROS is dummy.
    q = (x - x.mean()) / np.ptp(x)
    poly = np.column_stack([np.ones(len(x)), q, q * q])

    def model(v, use):
        r = ref(x - v)
        X = np.column_stack([poly * r[:, None], np.ones(len(x))])
        p = np.linalg.lstsq(X[use], y[use], rcond=None)[0]
        resid = y - X @ p
        # Derivative of model with respect to redshift, projected off continuum.
        deriv = -ref(x - v, 1) * (poly @ p[:3])
        proj = deriv - X @ np.linalg.lstsq(X[use], deriv[use], rcond=None)[0]
        return resid, proj, poly @ p[:3]

    v = 0.0
    good = (y > 0) & (y < 3 * np.median(y))
    for _ in range(7):
        resid, deriv, scale = model(v, good)
        sigma = max(mad(resid[good]), 1e-10)
        v += (resid[good] @ deriv[good]) / (deriv[good] @ deriv[good])
        good = abs(resid) < 5 * sigma
    resid, deriv, scale = model(v, good)
    assert good.mean() > 0.80 and abs(v) < 5000
    return v, np.std(resid[good], ddof=5) / np.linalg.norm(deriv[good]), scale
