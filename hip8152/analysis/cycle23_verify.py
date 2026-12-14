"""Replay checks that preserve the matched seasons and reference test."""

from pathlib import Path

import numpy as np
import pandas as pd


def verify():
    measurements = Path(__file__).resolve().parents[1] / "measurements"

    def read(key):
        return pd.read_csv("keck669_" + key + ".csv")

    reference = read("common").iloc[0]
    assert reference.nights == 61 and reference.minimum >= 3
    assert abs(reference.injected_gain - 1) < 0.1
    modes = read("corrections").set_index("mode")
    np.testing.assert_allclose(modes.injection_ms, 2.711)
    np.testing.assert_allclose(
        modes.loc["none", "Kc_ms"] - modes.loc["subtract", "Kc_ms"],
        reference.shift_K_ms,
    )
    check = pd.read_csv(measurements / "toi669_seasons.csv")
    seasons = read("season")
    raw = seasons.query("series=='uncorrected'")
    np.testing.assert_allclose(raw.Kc_ms, check.K_ms)
    np.testing.assert_allclose(
        raw.delta_predictive_loglike, check.delta_predictive_loglike
    )
    assert (raw["first"] == check["first"]).all() and raw.nights.sum() == 61
    calcium = read("calcium")
    np.testing.assert_allclose(calcium.adjusted, np.minimum(4 * calcium["tail"], 1))
    assert set(calcium.clock) == {"b", "c", "3c", "4c"}
    paths = list(measurements.glob("keck669_*.csv"))
    assert len(paths) == 5
    for path in paths:
        pd.testing.assert_frame_equal(
            pd.read_csv(path.name), pd.read_csv(path), rtol=1e-5, atol=2e-6
        )
    print(
        "Verified reference injections, uncorrected seasons, four calcium clocks and five tables."
    )


if __name__ == "__main__":
    verify()
