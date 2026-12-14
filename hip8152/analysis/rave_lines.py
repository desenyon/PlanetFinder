"""Compare Gaia RVS with RAVE. Search for a shifted, similar secondary spectrum."""

import numpy as np
import pandas as pd
from astropy.io import fits
from independent_flux import gaia
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares

from rave_fetch import OBS, raw

C = 299792.458
GRID = np.r_[np.arange(-180, -59, 5), np.arange(60, 181, 5)]
INJECT = np.r_[np.arange(-180, -59, 30), np.arange(60, 181, 30)]
LEVELS = [0.000187, 0.01, 0.03, 0.05, 0.10, 0.20, 0.30]


def air(vac):
    # Standard dry air refractive index, wavelengths in Angstroms (Morton 1991).
    q = (1e4 / vac) ** 2
    return vac / (1 + 6.4328e-5 + 0.0294981 / (146 - q) + 0.0002554 / (41 - q))


def observed():
    with fits.open(raw / "rave.fits") as f:
        assert f[0].header["ROI"] == OBS
        h = f["SPECTRUM"].header
        assert h["CUNIT1"] == "Angstrom" and h["CTYPE1"] == "LINEAR"
        y, e = [f[k].data.astype(float) for k in ["SPECTRUM", "ERROR"]]
    w = h["CRVAL1"] + h["CDELT1"] * (np.arange(len(y)) + 1 - h["CRPIX1"])
    # Avoid the boundaries of the Gaia grid under all tested shifts.
    use = (w > 8466) & (w < 8688) & np.isfinite(y + e) & (e > 0)
    return w[use], y[use], e[use]


def reference(split):
    a = gaia("rvs").sort_values("transit_id")
    b = gaia("rv").sort_values("transit_id")
    assert np.array_equal(a.transit_id, b.transit_id) and len(b) == 20
    f = np.stack(a.flux).astype(float)
    if split == "odd":
        f = f[::2]
    if split == "even":
        f = f[1::2]
    z = np.nanmedian(f, axis=0)
    assert np.isfinite(z).all()
    vac = 8460 + 0.25 * np.arange(len(z))
    # Gaia wavelengths are barycentric. The RAVE FITS grid is close to the
    # air rest wavelengths. Test that inference against the line centers.
    grid = air(vac / (1 + np.median(b.radial_velocity) / C))
    sigma = (
        np.sqrt(7500**-2 - 11500**-2)
        * np.mean(grid)
        / 2.35482
        / np.median(np.diff(grid))
    )
    return CubicSpline(grid, gaussian_filter1d(z, sigma), extrapolate=False)


def measure(w, y, e, ref, diagnostic=False):
    x = (w - np.mean(w)) / np.ptp(w)

    def model(p):
        offset, slope, bend, scale, dv = p
        return offset + slope * x + bend * x * x + scale * ref(w / (1 + dv / C))

    p = least_squares(
        lambda p: (model(p) - y) / e,
        [0, 0, 0, 1, 0],
        bounds=([-1, -1, -1, 0.1, -50], [1, 1, 1, 2, 50]),
    )
    assert p.success and abs(p.x[-1]) < 20
    v = p.x[-1]
    wave = w / (1 + v / C)
    line = ref(wave)
    # Include derivatives for a residual velocity error and a small change
    # in Gaussian width. Project out all single-star nuisance components.
    X = np.column_stack(
        [np.ones_like(x), x, x * x, line, ref(wave, 1) * wave / C, ref(wave, 2)]
    )
    Q = np.linalg.qr(X / e[:, None], mode="reduced")[0]

    def project(M):
        return M - (M @ Q) @ Q.T

    res = project((y - model(p.x)) / e)
    secondary = (
        p.x[3] * (ref(wave[None, :] / (1 + GRID[:, None] / C)) - line[None, :]) / e
    )
    basis = project(secondary)
    norm = np.linalg.norm(basis, axis=1)
    op = basis / norm[:, None]
    scores = op @ res
    peak = np.argmax(scores)
    if diagnostic:
        return GRID[peak], scores[peak], scores[peak] / norm[peak]
    # Same residual signs for neighboring pixels, exactly the same
    # displacement search on each resample. Keep local mismatches intact.
    rng = np.random.default_rng(8152)
    groups = ((w - w[0]) / 8).astype(int)
    blocks = np.eye(groups.max() + 1)[groups]
    terms = (op * res) @ blocks
    trials = rng.choice([-1.0, 1.0], (10000, terms.shape[1])) @ terms.T
    maxima = trials.max(axis=1)
    cut = np.quantile(maxima, 0.99)
    tail = (1 + np.sum(maxima >= scores[peak])) / (1 + len(maxima))
    # Numerical survival under noise with the same blocks, not a general
    # completeness estimate for another star of unknown spectral type.
    recovery = []
    inj = np.searchsorted(GRID, INJECT)
    response = basis[inj] @ op.T
    for ratio in LEVELS:
        ok = []
        for i, vel in enumerate(INJECT):
            s = trials[:2000] + ratio * response[i]
            ok.append(
                np.mean(
                    (s.max(axis=1) > cut) & (abs(GRID[s.argmax(axis=1)] - vel) <= 15)
                )
            )
        recovery.append(
            {
                "fraction": ratio,
                "mean_recovery": np.mean(ok),
                "worst_recovery": np.min(ok),
                "best_recovery": np.max(ok),
            }
        )
    # Check the linearized operator on its own injected signals and a noise-free null.
    np.testing.assert_allclose(np.diag(response[:, inj]) / norm[inj], 1.0, atol=1e-9)
    assert np.linalg.norm(project(model(p.x) / e)) < 1e-5
    row = {
        "pixels": len(x),
        "relative_kms": v,
        "template_scale": p.x[3],
        "residual_rms": np.std(y - model(p.x)),
        "white_rms": np.std(res),
        "peak_kms": GRID[peak],
        "peak_fraction": scores[peak] / norm[peak],
        "peak_score": scores[peak],
        "cut99": cut,
        "tail": tail,
    }
    return row, recovery


def run():
    w, y, e = observed()
    rows = []
    losses = []
    for split in ["all", "odd", "even"]:
        ref = reference(split)
        for center in [8498.02, 8542.09, 8662.14]:
            use = abs(w - center) < 5
            for flux in [y, ref(w)]:
                assert abs(w[use][np.argmin(flux[use])] - center) < 0.45
        row, recovery = measure(w, y, e, ref)
        wave = w / (1 + row["relative_kms"] / C)
        for item in recovery:
            strength = item["fraction"]
            found = []
            for vel in INJECT:
                # Add a second spectrum and decrease the primary's contribution.
                # Re-estimate the free primary velocity and nuisance basis each time.
                mock = y + strength * row["template_scale"] * (
                    ref(wave / (1 + vel / C)) - ref(wave)
                )
                k, score, _ = measure(w, mock, e, ref, diagnostic=True)
                found.append(abs(k - vel) <= 15 and score > row["cut99"])
            item["prefit_successes"] = sum(found)
            item["prefit_trials"] = len(found)
        rows.append({"template": split} | row)
        losses.extend({"template": split} | v for v in recovery)
    return pd.DataFrame(rows), pd.DataFrame(losses)


if __name__ == "__main__":
    a, b = run()
    print(a.round(4).to_string(index=False))
    print(b[b.template == "all"].round(4).to_string(index=False))
    a.to_csv("rave_lines.csv", index=False, float_format="%.9g")
    b.to_csv("rave_recovery.csv", index=False, float_format="%.9g")
