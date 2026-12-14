"""Search Gaia's RVS calcium triplet for a second spectrum at the TESS period."""

import numpy as np
import pandas as pd
from epoch_spectra import WAVE
from independent_flux import E, P, btjd, gaia
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d

from rave_lines import C, air

CALCIUM = np.array([8498.02, 8542.09, 8662.14])  # air, Angstrom
SPEED = np.arange(-230, 231, 2)  # km/s, nearest template
K, G = np.meshgrid(
    np.r_[np.arange(-150, -19, 10), np.arange(20, 151, 10)], np.arange(-80, 81, 10)
)
K, G = K.ravel(), G.ravel()


def read():
    a = gaia("rvs").sort_values("transit_id")
    b = gaia("rv").sort_values("transit_id")
    assert np.array_equal(a.transit_id, b.transit_id) and a.transit_id.is_unique
    assert len(a) == 20 and b.rv_validity_flag.all()
    assert max(abs(a.obs_time_rv.to_numpy() - b.obs_time_rv.to_numpy())) * 86400 < 0.001
    t = btjd(a.obs_time_rv, "TCB")
    f = np.stack(a.flux).astype(float)
    s = np.stack(a.flux_error).astype(float)
    rest = air(10 * WAVE / (1 + np.median(b.radial_velocity) / C))
    centers = np.interp(CALCIUM, rest, WAVE)
    assert np.all(np.diff(t) > 0)
    return t, f, s, centers, a.deblended_ccds.to_numpy() == 0


def nuisance(y, e, centers):
    # Use separable noise weights so spectral and time projections commute.
    # Keep the empirical calibration distinct from formal independent-pixel noise.
    noise = np.nanmedian(e, axis=1)
    weight = noise**-2
    w = weight / weight.sum()
    valid = np.isfinite(y + e) & (e > 0)
    common = valid.all(axis=0)
    mean = np.average(y[:, common], axis=0, weights=w)
    shape = gaussian_filter1d(np.interp(WAVE, WAVE[common], mean), 0.5)
    primary = CubicSpline(WAVE, shape, extrapolate=False)
    lines = []
    for center in centers:
        keep = common & (abs(WAVE - center) < 1.2)
        x = WAVE[keep]
        p = primary(x)
        assert abs(x[p.argmin()] - center) < 0.05
        sigma = np.median(e[:, keep] / noise[:, None], axis=0)
        # Allow a local continuum, line depth, wavelength shift and width per visit.
        design = np.column_stack(
            [np.ones_like(x), x - center, p, primary(x, 1), primary(x, 2)]
        )
        q = np.linalg.qr(design / sigma[:, None])[0]
        proj = (np.eye(len(x)) - q @ q.T) / sigma[:, None]
        residual = (y[:, keep] - w @ y[:, keep]) @ proj
        trial = primary(x[None, :] / (1 + SPEED[:, None] / C)) @ proj
        lines.append((weight[:, None] * (residual @ trial.T), trial @ trial.T))
    return lines, primary, weight


def tracks(angle):
    # One row per trial, one column per exposure.
    v = G[:, None] - K[:, None] * np.sin(angle[..., None, :])
    return np.rint((v - SPEED[0]) / 2).astype(np.int16)


def measure(index, products, weight):
    dot, gram = products
    # Subtract the time mean from the trial as well as from the data.
    # Its weighted squared norm is the sum of pairwise distances below.
    diagonal = np.diag(gram)
    distance = diagonal[:, None] + diagonal[None, :] - 2 * gram
    norm = np.zeros(index.shape[:-1])
    for i in range(len(weight)):
        for j in range(i):
            norm += weight[i] * weight[j] * distance[index[..., i], index[..., j]]
    norm /= weight.sum()
    matched = dot[np.arange(len(weight)), index].sum(axis=-1)
    assert np.all(norm > 0)
    return matched / np.sqrt(norm), matched / norm, 1 / np.sqrt(norm)


def combined(lines):
    return tuple(sum(item) for item in zip(*lines))


def groups(t):
    return np.r_[0, np.cumsum(np.diff(t) > 1)]


def search(t, y, e, centers, label, draws):
    lines, primary, weight = nuisance(y, e, centers)
    products = combined(lines)
    angle = 2 * np.pi * (t - E) / P
    grid = tracks(angle)
    z, flux, err = measure(grid, products, weight)
    j = z.argmax()
    g = groups(t)
    ng = g.max() + 1
    rng = np.random.default_rng(51852)
    phase = angle % (2 * np.pi) / (2 * np.pi)
    offset = rng.uniform(-np.pi, np.pi, size=(draws, ng))
    maxima = []
    for batch in np.array_split(offset, draws // 100):
        null = tracks(angle + batch[:, g])
        maxima.extend(measure(null, products, weight)[0].max(axis=1))
    crit = np.quantile(maxima, 0.99, method="higher")
    line_scores = [measure(grid[j], line, weight)[0] for line in lines]
    leave = []
    for i in range(ng):
        keep = g != i
        sub, _, w = nuisance(y[keep], e[keep], centers)
        leave.append(measure(grid[j, keep], combined(sub), w)[0])
    out = {
        "sample": label,
        "visits": len(t),
        "groups": ng,
        "largest_phase_gap": np.diff(np.r_[np.sort(phase), phase.min() + 1]).max(),
        "tracks": len(K),
        "draws": draws,
        "K_kms": K[j],
        "gamma_kms": G[j],
        "score": z[j],
        "formal_flux": flux[j],
        "formal_error": err[j],
        "critical": crit,
        "tail": (1 + np.sum(maxima >= z[j])) / (draws + 1),
        "line8498": line_scores[0],
        "line8542": line_scores[1],
        "line8662": line_scores[2],
        "min_leave_group": min(leave),
        "max_leave_group": max(leave),
    }
    return out, primary, crit


def sensitivity(t, y, e, centers, primary, crit):
    angle = 2 * np.pi * (t - E) / P
    grid = tracks(angle)
    rows = []
    for amp in [20, 45, 85, 125, 150]:
        for sign in [-1, 1]:
            for offset in [-67, -32, 0, 32, 67]:
                k = sign * amp
                v = offset - k * np.sin(angle)
                change = primary(WAVE[None, :] / (1 + v[:, None] / C)) - primary(WAVE)
                change = np.nan_to_num(change)
                for frac in [
                    0.000187,
                    0.002,
                    0.005,
                    0.01,
                    0.02,
                    0.03,
                    0.05,
                    0.10,
                    0.20,
                ]:
                    # Preserve noise. Rebuild the mean, derivatives and template after mixing.
                    lines, _, w = nuisance(y + frac * change, e, centers)
                    z, f, _ = measure(grid, combined(lines), w)
                    j = z.argmax()
                    hit = abs(K[j] - k) <= 10 and abs(G[j] - offset) <= 10
                    rows.append(
                        {
                            "amplitude": amp,
                            "light_fraction": frac,
                            "above": z[j] >= crit,
                            "located": hit and z[j] >= crit,
                            "best_flux": f[j],
                        }
                    )
    return (
        pd.DataFrame(rows)
        .groupby(["amplitude", "light_fraction"], as_index=False)
        .agg(
            trials=("above", "size"),
            above=("above", "sum"),
            located=("located", "sum"),
            median_peak_flux=("best_flux", "median"),
        )
    )


if __name__ == "__main__":
    t, f, s, centers, clean = read()
    full, primary, crit = search(t, f, s, centers, "all", 4000)
    check = search(t[clean], f[clean], s[clean], centers, "exclude_deblended", 2000)[0]
    result = pd.DataFrame([full, check])
    print(result.to_string(index=False), flush=True)
    result.to_csv("gaia_tracks.csv", index=False, float_format="%.9g")
    recovery = sensitivity(t, f, s, centers, primary, crit)
    print(recovery.pivot(index="light_fraction", columns="amplitude", values="located"))
    recovery.to_csv("gaia_track_recovery.csv", index=False, float_format="%.9g")
