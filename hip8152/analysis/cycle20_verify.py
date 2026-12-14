"""Independent timing calculation with explicit nuisance columns in the regression."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.constants import GM_sun
from ground import hip
from timing_orbits import EARTH, STAR, mass


def verify():
    for k in [0.0, 0.803, 1.13]:
        m = mass(k)
        period = hip["short"][0] * 86400
        a = (GM_sun.value * (STAR + m) * (period / (2 * np.pi)) ** 2) ** (1 / 3)
        np.testing.assert_allclose(
            2 * np.pi * a / period * m / (STAR + m), k, atol=1.0e-8
        )
    assert 2 < mass(0.803) / EARTH < 2.02
    a = pd.read_csv("timing_events.csv")
    b = pd.read_csv("timing_power.csv")
    assert not a.duplicated(["planet", "epoch"]).any()
    assert a.groupby("planet").size().tolist() == [12, 7]
    assert (a.source == "CHEOPS").sum() == 2
    assert (a.noise_s >= a.white_s).all() and (a.white_s >= a.ideal_s).all()
    assert abs(a.nominal_s - a.injected_change_s).max() < 0.03
    for model in ["nominal_s", "upper_s"]:
        w = 1 / a.noise_s.to_numpy()
        col = a[model].to_numpy()
        p = (a.planet == "b").astype(float)
        x = np.column_stack([p, p * a.epoch, 1 - p, (1 - p) * a.epoch, col])
        sol = np.linalg.lstsq(
            x * w[:, None], a.linear_residual_s.to_numpy() * w, rcond=None
        )[0]
        fisher = x.T @ np.diag(w * w) @ x
        sigma = np.sqrt(np.linalg.inv(fisher)[-1, -1])
        row = b[
            (b["mode"] == "primary")
            & (b.subset == "both")
            & (b.noise == "noise_s")
            & (b.motion == model)
        ].iloc[0]
        np.testing.assert_allclose(
            [sol[-1], sigma], [row.observed_scale, row.scale_error], rtol=1.0e-7
        )
        assert abs(row.added_scale - 1) < 0.002
    assert b.expected_snr.max() < 0.17
    base = Path(__file__).resolve().parents[1] / "measurements"
    for file in ["timing_events.csv", "timing_power.csv"]:
        pd.testing.assert_frame_equal(
            pd.read_csv(file), pd.read_csv(base / file), rtol=2.0e-5, atol=2.0e-5
        )
    print(
        "Passed mass conversion, event uniqueness, injection and independent timing regression checks."
    )


if __name__ == "__main__":
    verify()
