"""Conditional dark-occultor test with a dynamical mass and a joint light fraction."""

from functools import lru_cache
from multiprocessing import Pool
from types import SimpleNamespace

import numpy as np
import pandas as pd
from astropy.constants import GM_sun
from density_likelihood import BASE, GRID, axis, duration, flux, normal
from moving669_orders import INJECT, raw
from scipy.optimize import differential_evolution
from toi669_inputs import P

# Representative, deliberately approximate masses and radii, not catalog fits.
STARS = dict(zip(INJECT, [(0.90, 0.90), (0.77, 0.73), (0.31, 0.30), (0.16, 0.20)]))
STARS["GJ887"] = (0.49, 0.47)
A = axis(P)
SPEED = (2 * np.pi * GM_sun.value / (86400 * P)) ** (1 / 3) / 1000


@lru_cache(maxsize=1)
def basis():
    ref = pd.read_csv(BASE / "density_blends.csv").iloc[0].gain
    return *normal("c"), ref


def physical(z, row, wide):
    r2scale, impact, q1, q2 = z[:4]
    m, r = STARS[row.template]
    if wide:
        m *= z[4]
        r *= z[5]
    f = row.K_kms / SPEED
    m2 = f * m ** (2 / 3)
    for _ in range(9):
        limit = max(0.2, 1.5 * m2) if wide else max(0.13, 1.2 * m2)
        k = r2scale * limit / r
        b = impact * (1 + k)
        a = A * (m + m2) ** (1 / 3) / r
        m2 = f * (m + m2) ** (2 / 3) / np.sqrt(1 - (b / a) ** 2)
    return m, r, m2, k * r, b, q1, q2


def score(z, row, wide, detail=False):
    m, r, m2, r2, b, q1, q2 = physical(z, row, wide)
    rho = (m + m2) / r**3
    k = r2 / r
    hours = duration(P, rho, k, b)
    n = int(np.ceil(hours * 60)) + 3
    curve = flux(GRID[:n], P, rho, k, b, q1, q2)
    w, y, ref = basis()
    t = curve @ y[:n]
    u = curve @ w[:n, :n] @ curve
    # Profile the common flux fraction analytically. If the line screen
    # already fails at every allowed brightness, keep the RV-only range
    # for diagnostic fits and explicitly flag those cases.
    hi = min(row.high, row.line_max) if row.line_compatible else row.high
    f = np.clip(
        (t + row.curvature * row.unconstrained) / (u + row.curvature), row.low, hi
    )
    phot = ref - 2 * f * t + f * f * u
    rv = row.floor + row.curvature * (f - row.unconstrained) ** 2
    if not detail:
        return phot + rv
    return {
        "template": row.template,
        "K_kms": row.K_kms,
        "offset_kms": row.offset_kms,
        "regime": "expanded" if wide else "nominal",
        "line_ok": row.line_compatible,
        "m1": m,
        "r1": r,
        "m2": m2,
        "r2": r2,
        "b": b,
        "q1": q1,
        "q2": q2,
        "ppm": f * 1e6,
        "mid_ppm": f * curve[0],
        "hours": hours,
        "phot_loss": phot,
        "rv_loss": rv,
        "total_loss": phot + rv,
        "k_mag": -2.5 * np.log10(f * row.infrared_ratio / (1 - f)),
    }


def optimize(task):
    obs, wide = task
    row = SimpleNamespace(**obs)
    bounds = [(0.1, 1), (0, 0.998), (0, 1), (0, 1)]
    if wide:
        bounds += [(0.85, 1.15), (0.8, 1.2)]
    fits = [
        differential_evolution(
            score,
            bounds,
            args=(row, wide),
            seed=seed,
            popsize=6,
            maxiter=55,
            tol=2.0e-5,
            polish=True,
        )
        for seed in [321, 322]
    ]
    fit = min(fits, key=lambda x: x.fun)
    return dict(
        **score(fit.x, row, wide, True), repeat_gap=abs(fits[0].fun - fits[1].fun)
    )


def run():
    df = pd.read_csv(raw / "moving669_positive.csv")
    assert len(df) == 39 and np.all(df.K_kms > 0) and df.multiplier.eq(1).all()
    tasks = [(row, wide) for row in df.to_dict("records") for wide in (False, True)]
    with Pool(3) as pool:
        table = pd.DataFrame(pool.map(optimize, tasks))
    print(
        table.groupby(["regime", "template", "line_ok"])
        .total_loss.agg(["size", "min", "max"])
        .round(2)
    )
    print("Repeats", np.percentile(table.repeat_gap, [50, 90, 100]))
    print(
        table[table.line_ok]
        .sort_values("total_loss")
        .head(5)
        .round(4)
        .to_string(index=False)
    )
    table.to_csv("moving669_eclipse.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    run()
