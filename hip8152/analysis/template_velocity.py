"""Estimate shifts of common stellar lines. No CCF or orbital inputs in extraction."""

from pathlib import Path
from astropy.io import fits
import numpy as np
import pandas as pd
from scipy.ndimage import shift
from scipy.signal import savgol_filter

BANDS = {
    "primary": (4200, 5700),
    "blue": (4200, 5000),
    "green": (5000, 5700),
    "red_check": (5700, 6250),
}


def read_spectra():
    dates, fluxes, errors = [], [], []
    wave = None
    for path in sorted(Path("raw").glob("ADP.*.s1d.fits")):
        with fits.open(path) as h:
            assert h[0].header["SPECSYS"] == "BARYCENT"
            dates.append(h[0].header["ESO QC BJD"])
            d = h[1].data[0]
            if wave is None:
                wave = d["WAVE"].copy()
            assert np.array_equal(d["WAVE"], wave)
            fluxes.append(d["FLUX_EL"].copy())
            errors.append(np.where(d["QUAL_EL"] == 0, d["ERR_EL"], np.nan))
    assert len(set(dates)) == 26
    order = np.argsort(dates)
    return (
        wave,
        np.array(dates)[order],
        np.stack(fluxes)[order],
        np.stack(errors)[order],
    )


def estimate(y, e, step, block=512):
    # Each block fits a local scale and slope. The derivative of the mean
    # spectrum supplies the common velocity direction after projecting these out.
    n = len(y)
    usable = (y.shape[1] // block) * block
    y = y[:, :usable].reshape(n, -1, block).copy()
    e = e[:, :usable].reshape(y.shape).copy()
    norm = np.nanmedian(y, axis=-1, keepdims=True)
    y /= norm
    e /= norm
    valid = np.isfinite(y + e) & (e > 0) & (y > 0.01) & (y < 2.0)
    med = np.zeros(y.shape[1:])
    anyvalid = valid.any(axis=0)
    med[anyvalid] = np.nanmedian(
        np.where(valid[:, anyvalid], y[:, anyvalid], np.nan), axis=0
    )
    valid &= abs(y - med) < 6 * e
    ok = valid.sum(axis=0) >= n - 3
    valid &= ok
    y = np.where(valid, y, 0)
    weight = np.where(valid, 1 / np.where(valid, e, 1.0) ** 2, 0.0)
    # Keep the same stellar template for all exposures, hence a common
    # arbitrary velocity zero point. Avoid noise-dependent template weights.
    level = np.median(weight, axis=2, keepdims=True) * valid
    ref = np.sum(level * y, axis=0) / np.maximum(level.sum(axis=0), 1)
    grad = -savgol_filter(ref, 7, 3, deriv=1, delta=step, axis=1)
    ok = np.logical_and.reduce([np.roll(ok, i, axis=1) for i in range(-3, 4)])
    ok[:, :4] = False
    ok[:, -4:] = False
    weight *= ok
    x = np.linspace(-1, 1, block)
    basis = np.stack([ref, ref * x, grad * step], axis=2)
    mat = np.einsum("bpi,nbp,bpj->nbij", basis, weight, basis, optimize=True)
    rhs = np.einsum("bpi,nbp->nbi", basis, weight * (y - ref))
    good = (weight > 0).sum(axis=2) > 0.75 * block
    mat[~good] = np.eye(3)
    cov = np.linalg.inv(mat)
    beta = np.einsum("nbij,nbj->nbi", cov, rhs)
    factor = 1 + beta[:, :, 0]
    vel = step * beta[:, :, 2] / factor
    info = good * factor**2 / (step**2 * cov[:, :, 2, 2])
    # Reject isolated bad blocks at fixed standardized residual, never by phase.
    average = np.average(vel, axis=1, weights=info)
    use = (abs(vel - average[:, None]) * np.sqrt(info) < 5) & good
    info *= use
    return (
        np.average(vel, axis=1, weights=info),
        info.sum(axis=1) ** -0.5,
        use.sum(axis=1),
    )


def extract(spectra):
    w, t, y, e = spectra
    step = np.diff(np.log(w)) * 299792458.0
    assert np.ptp(step) < 0.00001
    step = np.mean(step)
    # Symmetric ±3 m/s test independent of observation times and ephemeris.
    rng = np.random.default_rng(8152)
    injected = rng.permutation(np.tile([-3.0, 3.0], len(t) // 2))
    results = []
    for name, (left, right) in BANDS.items():
        m = (w >= left) & (w < right)
        f = y[:, m]
        s = e[:, m]
        v, err, used = estimate(f, s, step)
        fake = np.array(
            [
                shift(np.nan_to_num(z), dv / step, order=3, mode="nearest")
                for z, dv in zip(f, injected)
            ]
        )
        trial, _, _ = estimate(fake, s, step)
        recovered = trial - v
        gain = np.polyfit(injected, recovered, 1)[0]
        scatter = np.std(recovered - injected)
        print(
            name,
            "gain",
            gain,
            "recovery scatter",
            scatter,
            "median error",
            np.median(err),
            "blocks",
            min(used),
            max(used),
        )
        assert 0.92 < gain < 1.08 and scatter < 0.25
        results.append(
            pd.DataFrame(
                dict(
                    band=name,
                    BJD=t,
                    RVel=v,
                    e_RVel=err,
                    blocks=used,
                    injected=injected,
                    recovered=recovered,
                    Inst="ESPRESSO",
                )
            )
        )
    return pd.concat(results, ignore_index=True)


if __name__ == "__main__":
    extract(read_spectra()).to_csv("raw/template_rv.csv", index=False)
