"""Local trapezoid fit, event tests and fixed-ephemeris phase controls."""

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import least_squares

from inspect_lc import load, mad

iers.conf.auto_download = False

tic = 322705950
sectors = [40, 54, 74, 80]
p0 = 10.8665
e0 = 2400.80


def windows(flux="PDCSAP_FLUX", tic=tic, sectors=sectors):
    obs = []
    for s in sectors:
        t, y, _ = load(tic, s, flux, window=1.5)
        ok = np.isfinite(y) & (abs(y) < 5 * mad(y))
        obs.append((s, t[ok], y[ok], mad(y)))
    return obs


def model(dx, h):
    # Fixed 15% ingress/egress, total duration h in hours
    return np.clip((h / 2 - abs(dx)) / (0.15 * h), 0, 1)


def events(obs, p, e, h, shift=0):
    for s, t, y, sigma in obs:
        tmid = e + shift
        for n in range(
            int(np.ceil((t[0] - tmid - 0.3) / p)),
            int(np.floor((t[-1] - tmid + 0.3) / p)) + 1,
        ):
            x = (t - tmid - n * p) * 24
            k = abs(x) < 7
            cad = np.median(np.diff(t)) * 24
            if (abs(x) < h / 2).sum() * cad < 0.45 * h or (
                k & (abs(x) > h / 2)
            ).sum() * cad < 2:
                continue
            yield s, n, x[k], y[k], sigma


def regress(x, y, sigma, h):
    a = np.stack([np.ones_like(x), x, -model(x, h)], axis=1)
    cov = np.linalg.inv(a.T @ a)
    c = cov @ a.T @ y
    residual = y - a @ c
    return c[2], np.sqrt(cov[2, 2]) * sigma, y - a[:, :2] @ c[:2], residual


def combine(d, err):
    wt = 1 / np.square(err)
    return np.average(d, weights=wt), 1 / np.sqrt(wt.sum())


def fit(obs, p0=p0, e0=e0, width=2.8):
    chunks = list(events(obs, p0, e0, width))

    def residual(params):
        period, epoch, h, depth = params
        errs = []
        for s, n, x, y, sig in chunks:
            z = y + depth * model(x - 24 * (epoch - e0 + n * (period - p0)), h)
            a = np.stack([np.ones_like(x), x], axis=1)
            errs.append((z - a @ np.linalg.lstsq(a, z, rcond=None)[0]) / sig)
        return np.hstack(errs)

    r = least_squares(
        residual,
        [p0, e0, width, 1050],
        bounds=([p0 - 0.0007, e0 - 0.04, 1, 0], [p0 + 0.0007, e0 + 0.04, 5, 3000]),
        x_scale="jac",
        loss="soft_l1",
        f_scale=2,
    )
    cov = np.linalg.inv(r.jac.T @ r.jac)
    print("P, epoch (BTJD), hours, ppm", r.x, "formal errors", np.sqrt(cov.diagonal()))
    return r.x, cov


def measure(obs, p, e, h, shift=0, save=False, prefix=""):
    depths = []
    traces = []
    for s, n, x, y, sig in events(obs, p, e, h, shift):
        d, err, f, _res = regress(x, y, sig, h)
        depths.append([s, n, e + n * p + shift, len(x[abs(x) < h / 2]), d, err])
        if save:
            traces.extend(zip([s] * len(x), [n] * len(x), x, f))
    df = pd.DataFrame(
        depths, columns="sector cycle btjd in_points depth_ppm formal_error".split()
    )
    if save:
        df.to_csv(f"results/{prefix}transits.csv", index=False)
        pd.DataFrame(traces, columns="sector cycle hours flux_ppm".split()).to_csv(
            f"results/{prefix}photometry.csv", index=False
        )
        print(df.round(4).to_string(index=False))
        for label, g in [
            ("odd", df[df.cycle % 2 == 1]),
            ("even", df[df.cycle % 2 == 0]),
            *df.groupby("sector"),
        ]:
            print(label, combine(g.depth_ppm, g.formal_error))
        print(
            "minimum leave-one-out SNR",
            min(
                np.divide(*combine(df.depth_ppm.drop(i), df.formal_error.drop(i)))
                for i in df.index
            ),
        )
    return combine(df.depth_ppm, df.formal_error)


def predictions(p, e, h, cov, ra=279.19188, dec=25.39887, prefix=""):
    sky = SkyCoord(ra, dec, unit="deg")
    start = int((4397 - e) / p) - 2
    cycles = np.arange(start, start + 43)
    bjd = 2457000 + e + p * cycles
    t = Time(
        bjd,
        format="jd",
        scale="tdb",
        location=EarthLocation.from_geocentric(0, 0, 0, unit=u.m),
    )
    utc = (t - t.light_travel_time(sky)).utc
    err = np.sqrt(cov[0, 0] * cycles**2 + 2 * cov[0, 1] * cycles + cov[1, 1]) * 1440
    df = pd.DataFrame(
        {"cycle": cycles, "bjd_tdb": bjd, "mid_utc": utc.isot, "formal_minutes": err}
    )
    df = df[df.mid_utc >= "2026-12-14"]
    print(df.head(3))
    df.to_csv(f"results/{prefix}predictions.csv", index=False)


if __name__ == "__main__":
    obs = windows()
    (p, e, h, d), cov = fit(obs)
    np.savez("results/fit.npz", p=p, e=e, h=h, d=d, cov=cov)
    print("all", measure(obs, p, e, h, save=True))
    print("SAP", measure(windows("SAP_FLUX"), p, e, h))
    print("opposite", measure(obs, p, e, h, p / 2))
    stats = []
    for shift in np.linspace(0.45, p - 0.45, 240):
        a, b = measure(obs, p, e, h, shift)
        stats.append([shift, a, b, a / b])
    ctrl = pd.DataFrame(stats, columns=["shift_days", "ppm", "formal_error", "ratio"])
    print("control ratios", ctrl.ratio.describe(), mad(ctrl.ratio))
    ctrl.to_csv("results/phase_controls.csv", index=False)
    predictions(p, e, h, cov)
