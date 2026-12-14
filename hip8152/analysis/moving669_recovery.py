"""Shift distinct stellar spectra through the measured Keck residuals."""

import itertools

import numpy as np
import pandas as pd
from moving669_orders import BANDS, CORE, FULL, INJECT, SEARCH, project, raw
from moving669_scan import bank, centered, data, grid, operator, tracks
from scipy.interpolate import CubicSpline

TEMP = [5400, 4900, 3500, 3200]
LEVELS = [484, 968, 3000, 6000, 10000, 30000]


def ratio(w, temp):
    # Approximate continuum light ratio relative to its value at 800 nm.
    def color(angstrom):
        x = 1.438777e8 / np.asarray(angstrom)
        return np.expm1(x / 5600) / np.expm1(x / temp)

    return color(w) / color(8000.0)


def sample():
    return np.array(
        list(
            itertools.product(
                [1, 2], [-85, -60, -30, -10, 10, 30, 60, 85], [-35, 0, 35]
            )
        )
    )


def shifted(spec, vel):
    return CubicSpline(FULL, spec)(CORE - vel[..., None])


def sensitivity(d, g, spec, k, selected, sd, op, *, temp=None):
    n = len(selected)
    v = tracks(d.t.to_numpy(), selected)
    out = np.zeros((2, n, len(SEARCH), len(d), 241))
    for j, idx, _, err, q, mask in g:
        # A pure shifted secondary sampled independently of the trial
        # templates. Linear projection and the primary subtraction both
        # respond to the injected spectrum, including template leakage.
        a = shifted(spec[len(SEARCH) + k, j], v[:, idx])
        z = project(a, q)
        z = project(np.where(mask, z, np.median(z, axis=1, keepdims=True)), q)
        z = (z - z.mean(axis=1, keepdims=True)) * len(idx) / (len(idx) - 1)
        z = z / err[None, :, None] ** 2
        for h in range(len(SEARCH)):
            result = z @ bank(spec[h, j]).T
            out[0, :, h][:, idx] += result
            out[1, :, h][:, idx] += (
                ratio(BANDS[j], TEMP[k] if temp is None else temp) * result
            )
    resp = centered(out, d.block.to_numpy()).reshape(2 * n * len(SEARCH), -1)
    slopes = (op @ resp.T).T.reshape(2, n, len(SEARCH), -1) / sd
    return slopes


def recover(response, base, cutoff, models, truth):
    rows = []
    for ppm in LEVELS:
        # First-order faint-source approximation. The primary's unshifted
        # stationary spectrum cancels, leaving the weighted moving signal.
        z = base[None, :, :] + ppm * 1.0e-6 * response
        best = z.max(axis=1)
        j = best.argmax(axis=1)
        delta = abs(models[j] - truth)
        distance = (delta[:, 0] == 0) & (delta[:, 1] <= 5) & (delta[:, 2] <= 2.5)
        significant = best.max(axis=1) > cutoff
        near = (
            abs(models[None, :, :] - truth[:, None, :]) <= np.array([0, 5, 2.5])
        ).all(axis=2)
        local = np.where(near, best, -np.inf).max(axis=1) > cutoff
        for p in [1, 2]:
            m = truth[:, 0] == p
            rows.append(
                {
                    "ppm": ppm,
                    "multiplier": p,
                    "trials": sum(m),
                    "global_recovery": sum((distance & significant)[m]),
                    "local_pass": sum(local[m]),
                    "median_max": np.median(best.max(axis=1)[m]),
                }
            )
    return rows


def run():
    d, g, spec = data()
    m = grid()
    with np.load(raw / "moving669_scan.npz") as z:
        np.testing.assert_array_equal(m, z["models"])
        np.testing.assert_array_equal(d.t, z["t"])
        base, sd, cutoff = z["scores"], z["sd"], float(z["cutoff"])
    op = operator(tracks(d.t.to_numpy(), m))
    truth = sample()
    results = []
    all_slopes = []
    for k, name in enumerate(INJECT):
        response = sensitivity(d, g, spec, k, truth, sd, op)
        all_slopes.append(response)
        for label, slopes in zip(["flat", "color"], response):
            for r in recover(slopes, base, cutoff, m, truth):
                results.append(dict(template=name, assumption=label, **r))
        print("Injected", name, flush=True)
    table = pd.DataFrame(results)
    table.to_csv("moving669_recovery.csv", index=False, float_format="%.9g")
    print(
        table.groupby(["assumption", "ppm"])[
            ["trials", "global_recovery", "local_pass"]
        ].sum()
    )
    np.savez(raw / "moving669_response.npz", slopes=all_slopes, truth=truth)


if __name__ == "__main__":
    run()
