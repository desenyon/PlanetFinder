"""Check the density restriction and distinguishability of diluted eclipses."""

from functools import partial
from multiprocessing import Pool

import numpy as np
import pandas as pd
from density_likelihood import CASES, CLOCK, CLOCK2, GRID, axis, duration, flux, normal
from scipy.optimize import minimize
from scipy.stats import qmc

EXTERNAL = 0.90 / 0.99**3


def model(z, mode, fixed):
    if fixed == "external":
        return [EXTERNAL, EXTERNAL, *z]
    if fixed == "shared":
        return [z[0], *z]
    return list(z)


def evaluate(z, *, mode, fixed, systems):
    rb, rc, kb, kc, ib, ic, s, q = model(z, mode, fixed)
    clocks = CLOCK2 if mode == "alternate" else CLOCK
    score = 0
    for j, label in enumerate(["b", "c"]):
        rho, k, impact = [(rb, kb, ib), (rc, kc, ic)][j]
        p = clocks[label][0]
        w, y = systems[j]
        n = min(len(GRID), int(np.ceil(duration(p, rho, k, impact * (1 + k)) * 60)) + 3)
        v = flux(GRID[:n], p, rho, k, impact * (1 + k), s * s, q)
        score += v @ (w[:n, :n] @ v - 2 * y[:n])
    return score


def compare(mode):
    systems = [normal(label, mode) for label in ["b", "c"]]
    limits = [
        (0.08, 6),
        (0.08, 6),
        (0.005, 0.15),
        (0.005, 0.15),
        (0, 0.999),
        (0, 0.999),
        (0, 1),
        (0, 1),
    ]
    best = None
    rows = []
    for fixed, num in [("external", 2), ("shared", 1), ("separate", 0)]:
        loss = partial(evaluate, mode=mode, fixed=fixed, systems=systems)
        starts = []
        for rho in [0.25, 0.58, 0.9]:
            for ld in [0.25, 0.7]:
                starts.append(
                    [
                        rho,
                        rho,
                        0.026,
                        0.022,
                        np.sqrt(1 - rho / 1.05),
                        np.sqrt(1 - rho / 2.35),
                        ld,
                        0.4,
                    ]
                )
        if best is not None:
            starts.append(best)
        fits = [
            minimize(
                loss,
                start[num:],
                bounds=limits[num:],
                method="L-BFGS-B",
                options={"maxiter": 500, "ftol": 1.0e-11, "maxls": 40},
            )
            for start in starts
        ]
        result = min(fits, key=lambda r: r.fun)
        best = model(result.x, mode, fixed)
        rb, rc, kb, kc, ib, ic, s, q = best
        rows.append(
            {
                "series": mode,
                "density": fixed,
                "rho_b": rb,
                "rho_c": rc,
                "radius_b": kb,
                "radius_c": kc,
                "impact_b": ib * (1 + kb),
                "impact_c": ic * (1 + kc),
                "q1": s**2,
                "q2": q,
                "gain": -result.fun,
                "near_best": sum(r.fun < result.fun + 0.1 for r in fits),
            }
        )
    for row in rows:
        row["penalty"] = rows[-1]["gain"] - row["gain"]
    return rows


def bank(k, seed):
    # Vary duration and fractional impact parameter with broad limb darkening.
    # Reject intersecting orbits and very low effective densities.
    u = qmc.Sobol(4, seed=seed).random_base2(12)
    p = CLOCK["c"][0]
    h = 1.8 + 2.7 * u[:, 0]
    b = u[:, 1] * (1 + k)
    a2 = b * b + ((1 + k) ** 2 - b * b) / np.sin(np.pi * h / (24 * p)) ** 2
    rho = (np.sqrt(a2) / axis(p)) ** 3
    keep = (rho >= 0.08) & (rho <= 15) & (a2 > (1 + k) ** 2)
    params = np.column_stack([rho, np.full(len(u), k), b, u[:, 2], u[:, 3]])[keep]
    profiles = np.array([flux(GRID[:280], p, *row) for row in params])
    assert np.isfinite(profiles).all() and np.max(abs(profiles[:, -1])) < 1.0e-5
    return params, profiles


def blends():
    # Profile out the fractional flux contribution. Compare in the noise
    # metric of the actual seven events, with baseline regressions included.
    w, y = normal("c")
    w = w[:280, :280]
    y = y[:280]
    rows = []
    rng = np.random.default_rng(28120)
    for k in [0.022, 0.10, 0.30, 0.60, 1.0]:
        params, m = bank(k, 2873)
        norm = np.sqrt(np.sum((m @ w) * m, axis=1))
        f = np.clip(m @ y / norm**2, 0, 1)
        gain = 2 * f * (m @ y) - (f * norm) ** 2
        j = gain.argmax()
        row = {
            "k": k,
            "n": len(m),
            "effective_rho": params[j, 0],
            "impact": params[j, 2],
            "source_fraction": f[j],
            "gain": gain[j],
        }
        if k == 0.022:
            # Store all small-occultor profiles, unit norm after detrending.
            small = (m / norm[:, None]) @ w
            small_norm = norm
            small_gain = gain[j]
        # Inject 484 ppm at midtransit, then optimize radius-fixed small
        # templates in the noiseless observations. A fractional amplitude
        # cannot exceed unity. Measure the separation in expected sigma.
        good = np.flatnonzero(m[:, 0] >= 484)
        select = rng.choice(good, 512, replace=False)
        injected = m[select] * (484 / m[select, 0])[:, None]
        projection = injected @ small.T
        amp = np.clip(projection, 0, small_norm)
        injected_power = np.sum((injected @ w) * injected, axis=1)
        distance = np.sqrt(
            np.maximum(
                injected_power - np.max(2 * amp * projection - amp**2, axis=1), 0
            )
        )
        row.update(
            small_minus_gain=small_gain - gain[j],
            injections=len(select),
            median_sigma=np.median(distance),
            p95_sigma=np.quantile(distance, 0.95),
            below_three=sum(distance < 3),
        )
        rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    with Pool(3) as pool:
        rows = [row for block in pool.map(compare, CASES) for row in block]
    joint = pd.DataFrame(rows)
    print(joint.round(5).to_string(index=False), flush=True)
    joint.to_csv("density_common.csv", index=False, float_format="%.9g")
    simulated = blends()
    print(simulated.round(4).to_string(index=False))
    simulated.to_csv("density_blends.csv", index=False, float_format="%.9g")
