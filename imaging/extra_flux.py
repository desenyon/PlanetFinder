"""Fixed-clock Kepler test using previously excluded samples and aperture wings."""

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.linalg import cholesky, solve_triangular
from scipy.ndimage import median_filter

from imaging.reserved import corr, delta, keys, load, root, src

# Lightkurve KeplerQualityFlags.DEFAULT_BITMASK. Allow extra flagged cadences
# for a sensitivity test only. The original search required a zero quality word.
BAD = 1 | 2 | 4 | 8 | 32 | 256 | 16384 | 65536 | 1048576
DEST = root / "data/imaging"


def wing_series(pixels, errors):
    """Unit response to a fractional change in the median image, with a
    regularized covariance estimated from successive pixel differences."""
    base = np.median(pixels, axis=0)
    noise = np.median(errors, axis=0)
    # Estimate the spatial covariance on the transit time scale from
    # neighboring four-hour means. Normalize for white noise.
    cs = np.vstack([np.zeros(len(base)), np.cumsum(pixels, axis=0)])
    avg = (cs[8:] - cs[:-8]) / 8
    diff = (avg[16:] - 2 * avg[8:-8] + avg[:-16]) * np.sqrt(8 / 6)
    clip = 6 * 1.4826 * np.median(abs(diff), axis=0)
    cov = np.cov(np.clip(diff, -clip, clip), rowvar=False)
    cov = 0.85 * cov + 0.15 * np.diag(noise**2)
    w = np.linalg.solve(cov, base)
    w = w / (w @ base)
    return (pixels - base) @ w * 1e6, np.sqrt(w @ cov @ w) * 1e6


def quarter(q):
    a = fits.getdata(src / f"9412623-{q}.fits")
    with fits.open(src.parent / "pixels" / f"9412623-{q}.fits.gz") as hd:
        b = hd[1].data
        assert np.array_equal(a["CADENCENO"], b["CADENCENO"])
        assert np.array_equal(a["SAP_QUALITY"], b["QUALITY"])
        m = hd[2].data
        wing = (m > 0) & ((m & 2) == 0)
        pix = b["FLUX"][:, wing].astype(float)
        err = b["FLUX_ERR"][:, wing].astype(float)
    t = a["TIME"].astype(float)
    z = a["PDCSAP_FLUX"].astype(float)
    quality = a["SAP_QUALITY"]
    use = (
        (quality & BAD == 0)
        & np.isfinite(t + z + pix.sum(axis=1) + err.sum(axis=1))
        & (z > 0)
    )
    t, z, quality = t[use], z[use], quality[use]
    flags = quality != 0
    ap_noise = load(q)[2]
    ap = (z / np.median(z) - 1) * 1e6
    y, noise = wing_series(pix[use], err[use])
    # Apply the same clock-independent impulse filter to all trials.
    good = (abs(ap - median_filter(ap, 13)) < 7 * ap_noise[2]) & (
        abs(y - median_filter(y, 13)) < 7 * noise
    )
    t, ap, y, flags = t[good], ap[good], y[good], flags[good]
    clear = np.array(
        [abs(delta(t, p, e)) * 24 > 0.8 * h + 1 for p, e, h in keys.values()]
    )
    return t, ap, ap_noise, y, noise, flags, clear


def fit(x, y, shape, noise):
    # Remove a separate straight line in each window.
    u = x - x.mean()
    v = shape - shape.mean() - u * (u @ shape) / (u @ u)
    return -v @ y / noise**2, (v @ v) / noise**2


def gp(x, y, shape, par):
    if not shape.any():
        return 0.0, 0.0
    L = cholesky(corr(x[:, None] - x, *par), lower=True, check_finite=False)
    basis = np.stack([np.ones_like(x), x, shape, y], axis=1)
    z = solve_triangular(L, basis, lower=True, check_finite=False)
    b = z[:, :2]
    v = z[:, 2] - b @ np.linalg.solve(b.T @ b, b.T @ z[:, 2])
    return -v @ z[:, 3], v @ v


def component(obs, key, offset=0, by_quarter=False):
    p, e, h = keys[key]
    e += offset
    result = []
    quarters = []
    for q, (t, ap, ap_noise, y, noise, flags, clear) in enumerate(obs, 1):
        ok = (
            clear.all(axis=0)
            if offset
            else np.delete(clear, list(keys).index(key), axis=0).all(axis=0)
        )
        mids = e + p * np.arange(np.ceil((t[0] - e) / p), 1 + np.floor((t[-1] - e) / p))
        for mid, (i, j) in zip(
            mids, np.searchsorted(t, mids[:, None] + np.array([-0.65, 0.65]))
        ):
            mask = ok[i:j]
            x = (t[i:j][mask] - mid) * 24
            flank = abs(x) > 0.8 * h + 1
            shape = np.clip(0.5 + (0.5 * h - abs(x)) / np.hypot(0.17 * h, 0.4904), 0, 1)
            if min(sum(x < -(0.8 * h + 1)), sum(x > 0.8 * h + 1)) < 6 or not np.any(
                shape > 0.5
            ):
                continue
            extra = flags[i:j][mask]
            wing = fit(x, y[i:j][mask], shape, noise)
            # Zero-quality aperture points can anchor the baseline, never
            # the dip, in the flagged-cadence test.
            take = flank | extra
            flagged = gp(x[take], ap[i:j][mask][take], shape[take], ap_noise)
            reserved = gp(x, ap[i:j][mask], shape, ap_noise) if q >= 14 else (0, 0)
            result.append([wing, flagged, reserved])
            quarters.append(q)
    a = np.array(result)
    values = np.stack(
        [
            a[:, 0],
            a[:, 1],
            a[:, 0] + a[:, 1],
            a[:, 2],
            a[:, 0] + np.where(a[:, 2, 1:] > 0, a[:, 2], a[:, 1]),
        ],
        axis=1,
    )
    if by_quarter:
        return values, np.array(quarters)
    return values


def test(obs, key, n=401):
    p, _e, _h = keys[key]
    events, quarters = component(obs, key, by_quarter=True)
    signal, info = events.sum(axis=0).T
    depth = signal / info
    leverage = events[:, :, 1] / info
    cluster = (
        np.linalg.norm(
            (events[:, :, 0] - depth * events[:, :, 1]) / np.sqrt(1 - leverage), axis=0
        )
        / info
    )
    # Check for results driven by a single quarter. Only use quarters with
    # nonzero weight for that specific measurement.
    blocks = np.stack([events[quarters == q].sum(axis=0) for q in np.unique(quarters)])
    b, w = blocks.transpose(2, 0, 1)
    quarter_error = (
        np.linalg.norm((b - depth * w) / np.sqrt(1 - w / info), axis=0) / info
    )
    leave = np.where(w > 0, (signal - b) / (info - w), np.nan)
    trials = np.stack(
        [component(obs, key, off).sum(axis=0) for off in np.linspace(1, p - 1, n)]
    )
    if np.any(trials[:, :, 1] <= 0):
        raise ValueError("No control information for one or more offsets")
    score = trials[:, :, 0] / np.sqrt(trials[:, :, 1])
    scale = np.std(score, axis=0, ddof=1)
    error = np.maximum.reduce(
        [cluster, quarter_error, np.maximum(1, scale) / np.sqrt(info)]
    )
    return pd.DataFrame(
        {
            "key": key,
            "mode": ["wings", "flagged", "extras", "reserved", "extended"],
            "windows": (events[:, :, 1] > 0).sum(axis=0),
            "depth": depth,
            "formal": info**-0.5,
            "scatter": cluster,
            "quarter_error": quarter_error,
            "scale": scale,
            "error": error,
            "snr": depth / error,
            "leave_min": np.nanmin(leave, axis=0),
            "leave_max": np.nanmax(leave, axis=0),
            "higher": (score >= depth * np.sqrt(info)).sum(axis=0),
            "trials": n,
        }
    )


if __name__ == "__main__":
    DEST.mkdir(parents=True, exist_ok=True)
    obs = [quarter(q) for q in range(1, 18)]
    print(sum(o[5].sum() for o in obs), "flagged cadences", flush=True)
    rows = []
    for name in keys:
        rows.append(test(obs, name))
        print(rows[-1].round(3).to_string(index=False), flush=True)
    pd.concat(rows).to_csv(DEST / "extra_flux.csv", index=False)
