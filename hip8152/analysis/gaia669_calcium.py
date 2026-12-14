"""Test Keck blend predictions with independently observed Gaia calcium lines."""

import numpy as np
import pandas as pd
from astropy.io import fits
from density_likelihood import BASE
from epoch_spectra import WAVE
from gaia669_orbit import observations
from gaia_tracks import CALCIUM, groups
from moving669_orders import project, raw
from moving669_recovery import ratio
from moving669_scan import tracks
from rave_lines import C, air
from scipy.interpolate import CubicSpline
from scipy.ndimage import convolve1d, gaussian_filter1d
from scipy.optimize import minimize_scalar


def spectral_model(name, line, rot):
    fn = raw / (name + "feros.fits")
    h = fits.getheader(fn)
    assert (
        h["INSTRUME"] == "FEROS"
        and h["SPEC_RES"] == 48000
        and h["SPECSYS"] == "BARYCENT"
    )
    assert h["OBJECT"] == {"gj887": "HD-217987", "hd85512": "HD85512"}[name]
    d = fits.getdata(fn, 1)[0]
    v = C * np.log(d["WAVE"].astype(float) / line)
    x = np.arange(-460.0, 461.0)
    y = np.interp(x, v, d["FLUX"].astype(float))
    assert np.isfinite(y).all() and np.min(y) > 0.05 * np.median(y)
    # Estimate the local center from the unbroadened comparison spectrum.
    blurred = gaussian_filter1d(y, 5)
    spline = CubicSpline(x, blurred)
    center = minimize_scalar(spline, bounds=(-25.0, 25.0), method="bounded").x
    assert abs(center - {"gj887": 9.0, "hd85512": -9.0}[name]) < 5
    outer = abs(x) > 220
    y = y / np.polyval(np.polyfit(x[outer], y[outer], 1), x) - 1
    y = gaussian_filter1d(y, C / 2.35482 * np.sqrt(11500.0**-2 - 48000.0**-2))
    speed = np.arange(-rot, rot + 1)
    kernel = np.sqrt(np.maximum(1 - (speed / rot) ** 2, 0))
    return CubicSpline(
        x - center, convolve1d(y, kernel / kernel.sum()), extrapolate=False
    ), center


def fit(d, f, s, name, k, gamma, rot, ppm):
    v = tracks(d.t.to_numpy(), np.array([[1, k, gamma]]))[0]
    u = air(10 * WAVE / (1 + np.median(d.radial_velocity) / C))
    block = groups(d.t.to_numpy())
    noise = np.nanmedian(s, axis=1)
    w = noise**-2
    product = []
    centers = []
    for line in CALCIUM[[0, 2]]:
        model, center = spectral_model(name, line, rot)
        centers.append(center)
        x = C * np.log(u / line)
        take = (abs(x) < 220) & np.all(np.isfinite(f + s) & (s > 0), axis=0)
        assert take.sum() > 38
        x = x[take]
        value = f[:, take]
        primary = np.average(value, weights=w, axis=0)
        typical = np.median(s[:, take] / noise[:, None], axis=0)
        pattern = model(x - v[:, None]) * ratio(line, 3700 if name == "gj887" else 4700)
        assert np.isfinite(pattern).all()
        design = np.column_stack(
            [np.ones_like(x), x, primary, CubicSpline(x, primary)(x, 1)]
        )
        q = np.linalg.qr(design / typical[:, None])[0]

        def scale(z, typical=typical):
            return (z - np.average(z, axis=0, weights=w)) / (typical * noise[:, None])

        def reduce(z, q=q, scale=scale):
            return project(scale(z), q)

        frac = ppm * 1e-6
        # The mean and tangent plane are fixed at the observed spectrum.
        altered = value + frac * (1 + pattern - primary)
        product.append(
            (reduce(value), reduce(pattern), reduce(altered), scale(pattern))
        )
    y, m, plus, optimistic = [np.hstack(a) for a in zip(*product)]
    den = (m * m).sum()
    opt = 1 / np.linalg.norm(optimistic)
    value = (m * y).sum() / den
    gain = ((plus - y) * m).sum() / den / frac
    formal = 1 / np.sqrt(den)
    labels = np.unique(block)
    beta = []
    for g in labels:
        use = block != g
        beta.append((m[use] * y[use]).sum() / (m[use] ** 2).sum())
    empirical = np.std(beta) * np.sqrt(len(labels) - 1)
    return {
        "template": name,
        "K_kms": k,
        "offset_kms": gamma,
        "rotation_kms": rot,
        "center1_kms": centers[0],
        "center2_kms": centers[1],
        "injected_ppm": ppm,
        "gain": gain,
        "light_ppm": value * 1e6 / gain,
        "optimistic_ppm": opt * 1e6,
        "formal_ppm": formal * 1e6,
        "group_jk_ppm": empirical * 1e6,
        "error_ppm": max(formal, empirical) * 1e6 / abs(gain),
    }


def run():
    d, f, s, _, clean = observations()
    tests = [("hd85512", 65, 47.5, 2, 484.0)]
    pred = pd.read_csv(BASE / "moving669_rotating_eclipse.csv").query(
        "line_ok and regime=='expanded' and total_loss<=9"
    )
    assert len(pred) == 4
    for a in pred.itertuples():
        tests.append(("gj887", a.K_kms, a.offset_kms, a.rotation_kms, a.low_ppm))
    rows = []
    for sample, keep in [("all", np.ones(len(d), bool)), ("clean", clean)]:
        for test in tests:
            rows.append(dict(sample=sample, **fit(d[keep], f[keep], s[keep], *test)))
    out = pd.DataFrame(rows)
    out.to_csv("gaia669_calcium.csv", index=False, float_format="%.10g")
    print(out.round(2).to_string(index=False))


if __name__ == "__main__":
    run()
