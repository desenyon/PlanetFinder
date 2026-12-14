"""Test the two preselected cool-star alternatives in a new reduction of the red CCD."""

import numpy as np
import pandas as pd
from astropy.io import fits
from moving669_external import TESTS, broaden
from moving669_orders import (
    CORE,
    DX,
    FULL,
    C,
    air,
    fit_one,
    profile,
    project,
    raw,
    reference,
)
from moving669_raw import MID
from moving669_recovery import ratio
from moving669_scan import seasons, tracks
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d


def reduce(waves, fluxes, guide, mid=MID):
    fits0 = [fit_one(w, y, mid, guide) for w, y in zip(waves, fluxes)]
    assert all(f is not None for f in fits0)
    return np.array([a for a, _ in fits0])


def apply(y, q, mask, weight):
    # Apply the same nuisance fit to the data and the moving model.
    z = project(y, q)
    avg = np.average(z, axis=0, weights=weight)
    z = project(mask * (z - avg), q)
    return z - np.average(z, axis=0, weights=weight)


def analysis(y):
    main = np.median(y, axis=0)
    u = CORE / 1200
    grad = np.gradient(main, DX)
    x = np.column_stack(
        [
            np.ones(len(u)),
            u,
            u * u,
            main,
            u * main,
            main * u * u,
            grad,
            u * grad,
            np.gradient(grad, DX),
        ]
    )
    q = np.linalg.qr(x)[0]
    projected = project(y - main, q)
    sd = 1.4826 * np.median(abs(projected), axis=1)
    mask = abs(projected) < 5 * sd[:, None]
    w = 1 / sd**2
    return q, mask, w


def estimate(y, augmented, pattern, block, fraction):
    q, mask, w = analysis(y)
    z = apply(y, q, mask, w)
    a = apply(augmented, q, mask, w)
    m = apply(pattern, q, mask, w)
    return summarize(z, a, m, w, block, fraction)


def summarize(z, a, m, w, block, fraction, *, cross=None):
    # Unnormalized prediction includes the 800 nm to red-order flux ratio.
    den = np.sum(m**2 * w[:, None])
    data = z * w[:, None]
    value = np.sum(m * data) / den
    gain = np.sum((a - z) * m * w[:, None]) / den / fraction
    matrix = (data @ m.T if cross is None else cross) / den
    np.testing.assert_allclose(np.trace(matrix), value, atol=1e-10)
    rng = np.random.default_rng(3291)
    idx = np.tile(np.arange(len(z)), (1999, 1))
    for group in seasons(block):
        idx[:, group] = rng.permuted(idx[:, group], axis=1)
    null = matrix[np.arange(len(z)), idx].sum(axis=1)
    # Influence of nights and observing seasons, conditional on registration.
    influence = np.sum((z - value * m) * m, axis=1) * w / den
    groups = seasons(block)
    nightly = np.linalg.norm(influence) * np.sqrt(len(z) / (len(z) - 1))
    seasonal = np.linalg.norm([sum(influence[j]) for j in groups]) * np.sqrt(
        len(groups) / (len(groups) - 1)
    )
    formal = 1 / np.sqrt(den)
    sigma = max(formal, np.std(null, ddof=1), nightly, seasonal)
    return {
        "nights": len(z),
        "gain": gain,
        "formal_ppm": formal * 1e6,
        "permutation_ppm": np.std(null, ddof=1) * 1e6,
        "night_ppm": nightly * 1e6,
        "season_ppm": seasonal * 1e6,
        "light_ppm": value / gain * 1e6,
        "error_ppm": sigma / abs(gain) * 1e6,
        "model_difference": (gain * fraction - value) / sigma,
        "noise_tail": (1 + sum(null >= value)) / 2000,
    }


def template(name, rot, mid=MID):
    d = fits.getdata(raw / (name + ".fits"), 1)[0]
    w, y = d["WAVE"].astype(float), d["FLUX"].astype(float)
    if not name.endswith("_harps"):
        w = air(w)
        y[d["QUAL"] != 0] = np.nan
    lag = pd.read_csv("moving669_library.csv").set_index("name").loc[name, "lag_kms"]
    star = profile(C * np.log(w), y, mid, shift=lag, blur=2.1)
    return CubicSpline(FULL, broaden(star, rot))


def inject(w, y, guide, lag, v, spec, color, f, mid=MID):
    # Add the secondary to the 1-D detector extraction before
    # continuum estimation, interpolation and registration.
    x = C * np.log(w / mid) - lag[:, None] - v[:, None]
    x = np.clip(x, min(FULL), max(FULL))
    clean = np.where(np.isfinite(y), y, 0)
    cont = gaussian_filter1d(clean, 56, axis=1)
    added = y * (1 - f * color) + cont * (1 + spec(x)) * f * color
    return reduce(w, added, guide, mid)


def run():
    tab = pd.read_csv("moving669_raw.csv")
    assert tab.ok.all() and len(tab) == 60
    with np.load(raw / "moving669_raw.npz") as data:
        w, y, t, block = [data[k] for k in ["wave", "flux", "t", "block"]]
    guide = profile(*reference(), MID, blur=0.9)
    baseline = reduce(w, y, guide)
    rows = []
    for name, temp, k, gamma, ppm in TESTS[1:]:
        v = tracks(t, np.array([[1, k, gamma]]))[0]
        f = ppm / 1.0e6
        color = ratio(MID, temp)
        for rot in [0, 2, 5]:
            spec = template(name, rot)
            model = spec(CORE - v[:, None]) * color
            augmented = inject(w, y, guide, tab.lag_kms.values, v, spec, color, f)
            for sample, keep in [
                ("all", np.ones(len(t), bool)),
                ("own_wave", ~tab.fallback.to_numpy()),
            ]:
                result = estimate(
                    baseline[keep], augmented[keep], model[keep], block[keep], f
                )
                rows.append(
                    dict(
                        K_kms=k,
                        offset_kms=gamma,
                        rotation_kms=rot,
                        model_ppm=ppm,
                        sample=sample,
                        **result,
                    )
                )
    table = pd.DataFrame(rows)
    print(table.round(3).to_string(index=False))
    table.to_csv("moving669_red.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    run()
