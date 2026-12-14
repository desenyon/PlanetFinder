"""Reproduce the historical survey, its two follow-ups and their negative tests."""

import numpy as np
import pandas as pd
from legacy_eccentric import GIANT, kepler
from legacy_survey import BASE
from legacy_transit import LEVEL, TIC, TRIAL
from scipy.optimize import brentq


def orbit_check():
    # Independent scalar root solve and direct true-anomaly conversion.
    p, t0, e, w = GIANT
    ecc0 = 2 * np.arctan(np.tan((np.pi / 2 - w) / 2) * np.sqrt((1 - e) / (1 + e)))
    t = np.linspace(t0 - 2 * p, t0 + 2 * p, 121)
    m0 = ecc0 - e * np.sin(ecc0)
    mean = m0 + 2 * np.pi * (t - t0) / p

    def root(m):
        return brentq(lambda u: u - e * np.sin(u) - m, m - 1, m + 1)

    u = np.array([root(m) for m in mean])
    nu = 2 * np.arctan(np.tan(u / 2) * np.sqrt((1 + e) / (1 - e)))
    np.testing.assert_allclose(
        kepler(t, GIANT), np.cos(nu + w) + e * np.cos(w), atol=2e-11
    )
    np.testing.assert_allclose(
        kepler(t, [p, t0, 0, w]), -np.sin(2 * np.pi * (t - t0) / p), atol=1e-12
    )


def run():
    tables = {}
    for name in [
        "hosts",
        "screen",
        "controls",
        "events",
        "transit",
        "phase",
        "coverage",
        "cheops",
        "joint",
        "velocity",
        "physical",
        "balance",
        "eccentric",
    ]:
        path = "legacy34_" + name + ".csv"
        d = tables[name] = pd.read_csv(path)
        pd.testing.assert_frame_equal(d, pd.read_csv(BASE / path), atol=1e-5, rtol=1e-6)
    orbit_check()
    a = tables["screen"].query("primary")
    assert len(a) == 4 and a.family.eq(66).all()
    assert a.loc[a.flag, "tic"].tolist() == [TIC]
    assert set(tables["balance"].query("flag").tic) == {124573851, 408618999}
    v = tables["velocity"].set_index("sample")
    assert v.loc["SOPHIE", "visits"] == 33 and v.loc["SOPHIE", "nights"] == 22
    assert 190 < v.loc["SOPHIE", "b_amplitude"] < 210
    assert v.loc["SOPHIE", "K_ms"] < 0 and v.loc["CLS_late_no_dense", "tail"] > 0.01
    events = tables["events"]
    assert len(events) == 21 and abs(events.gain - 1).max() < 0.01
    assert (abs(events.mid - TRIAL[1] - TRIAL[0] * events.cycle) < 1e-6).all()
    z = tables["coverage"]
    assert len(z) == 17 and z.obs.is_unique and sum(z.retained > 0) == 4
    data = tables["cheops"]
    assert abs(data.gain - 1).max() < 0.01
    good = data[
        (data["mode"] == "fixed") & data.obs.isin(z.query("known_window==0").obs)
    ]
    assert len(good) == 3 and good.in_samples.sum() == 599
    weights = good[["error_ppm", "control_sd"]].max(axis=1) ** -2
    actual = tables["joint"].iloc[0]
    np.testing.assert_allclose(
        np.average(good.depth_ppm, weights=weights), actual.depth_ppm, atol=1e-5
    )
    assert abs(actual.depth_ppm - LEVEL) < 2 * actual.error_ppm
    for label in ["TKS", "SOPHIE"]:
        models = (
            tables["eccentric"]
            .query("series==@label and not balanced")
            .set_index("model")
        )
        local = models.loc["local"]
        assert 190 < local.giant_first_ms < 210 and 3 < local.b_ms < 5
        assert (
            abs(local.K_ms) < local.night_ms
            and models.loc["circular", "rms_ms"] > 6 * local.rms_ms
        )
    print(
        "Cycle 34 counts, controls, injection gains, depth combination and orbital models passed."
    )


if __name__ == "__main__":
    run()
