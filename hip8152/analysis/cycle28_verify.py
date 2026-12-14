"""Check 120 s integration, profiled likelihood and the numerical replay."""

import batman
import numpy as np
import pandas as pd
from density_likelihood import (
    BASE,
    CLOCK,
    GRID,
    axis,
    events,
    exposure,
    flux,
    noise,
    normal,
)


def integration():
    for label, k, b in [("b", 0.026, 0.38), ("c", 0.022, 0.79), ("c", 0.3, 1.18)]:
        p = CLOCK[label][0]
        pars = batman.TransitParams()
        pars.t0, pars.per, pars.rp = 0.0, p, k
        pars.a = axis(p) * 0.928 ** (1 / 3)
        pars.inc = np.degrees(np.arccos(b / pars.a))
        pars.ecc, pars.w = 0.0, 90.0
        pars.limb_dark, pars.u = "quadratic", [0.36, 0.24]
        t = np.linspace(-180, 180, 435)
        high = batman.TransitModel(
            pars, t / 1440, exp_time=2 / 1440, supersample_factor=101
        )
        exact = (1 - high.light_curve(pars)) * 1e6
        m = flux(GRID, p, 0.928, k, b, 0.36, 0.30)
        approx = exposure(t) @ m
        error = max(abs(exact - approx))
        print("Integration maximum error (ppm)", k, error)
        assert error < 0.002 * max(exact)
        if label == "b":
            continue
        gain = 0
        for row, x, y, *_ in events():
            if row.label != label:
                continue
            w, r = noise(x, y[:, 0])
            cov = np.eye(len(x)) * w * w + r * r * np.exp(
                -np.abs(np.subtract.outer(x, x)) / 20
            )
            a = np.column_stack([np.ones(len(x)), x])
            obs = np.stack([y[:, 0], y[:, 0] - exposure(x) @ m], axis=1)
            v = np.linalg.solve(cov, a)
            resid = obs - a @ np.linalg.solve(v.T @ a, v.T @ obs)
            chi = np.sum(resid * np.linalg.solve(cov, resid), axis=0)
            gain += chi[0] - chi[1]
        w, r = normal(label)
        np.testing.assert_allclose(gain, m @ (2 * r - w @ m), rtol=1e-9)


def replay():
    centers = sorted(
        CLOCK[r.label][1] + r.epoch * CLOCK[r.label][0] for r, *_ in events()
    )
    assert min(np.diff(centers)) > 0.7
    for name in ["windows", "fits", "common", "blends"]:
        file = "density_" + name + ".csv"
        orig, now = pd.read_csv(BASE / file), pd.read_csv(file)
        assert np.isfinite(now.select_dtypes("number")).all().all()
        if name == "common":
            # At the physical boundaries fitted parameters are less stable
            # than the statistic being tested.
            cols = ["series", "density", "gain", "penalty"]
            pd.testing.assert_frame_equal(orig[cols], now[cols], atol=0.025, rtol=0)
            assert now.penalty.min() > -0.01 and now.near_best.min() >= 1
        else:
            pd.testing.assert_frame_equal(orig, now, atol=1.0e-5, rtol=1.0e-5)
        if name == "fits":
            assert min(now.effective) > 1000 and max(now.median_span) < 0.1
    print("Cycle 28 integration, GLS, sampling and summary checks passed.")


if __name__ == "__main__":
    integration()
    replay()
