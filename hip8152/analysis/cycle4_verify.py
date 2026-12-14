"""Check shifts and phase stacking against simple independent calculations."""

from pathlib import Path

import numpy as np
import pandas as pd

from blend import G, K, maximum, phases, scan, scramble, shifted
from blend_input import PAD, SEARCH, STEP, corr
from rotation import broaden


def verify():
    rng = np.random.default_rng(191)
    template = rng.standard_normal(4200 + 2 * PAD)
    lags = np.array([-400, -39, 0, 47, 400])
    f = shifted(template, lags)
    scores = corr(f, template, 400)
    np.testing.assert_array_equal(scores.argmax(axis=1) - 400, lags)
    for j in [0, 7, 383, 695, 800]:
        i = PAD + 400 - j
        np.testing.assert_allclose(scores[:, j], f @ template[i : i + 4200], atol=1e-8)
    np.testing.assert_allclose(broaden(np.ones(300), 10)[20:-20], 1)
    t = np.array(
        [1400.6, 1400.7, 1413.8, 1432.4, 1435.6, 1435.7, 1561.1, 1696.9, 1711.8]
    )
    order = scramble(t, rng)
    np.testing.assert_array_equal(np.sort(order), np.arange(len(t)))
    np.testing.assert_array_equal(
        np.diff(t[order].astype(int)) == 0, np.diff(t.astype(int)) == 0
    )
    ph = phases(t)
    mock = np.zeros((len(t), 2, 3, 801))
    for i, v in enumerate(ph):
        mock[i, :, 1, 400 + round((-40 * v + 50) / STEP)] = 1
    peak, k, star, g = maximum(scan(mock, ph))
    assert (k, star, g) == (-40, SEARCH[1], 50)
    np.testing.assert_allclose(peak, np.sqrt(len(t)))
    mock[:, 0] = 0
    assert scan(mock, ph).max() == 0
    mock = rng.standard_normal(mock.shape)
    matrix = scan(mock, ph)
    for i, j in [(0, -1), (-1, 0), (35, 21), (80, 114)]:
        direct = sum(
            mock[n, :, :, 400 + round((G[j] + K[i] * v) / STEP)]
            for n, v in enumerate(ph)
        )
        np.testing.assert_allclose(
            matrix[i, :, j], direct.min(axis=0) / np.sqrt(len(t))
        )
    base = Path(__file__).resolve().parents[1] / "measurements"
    for label in [
        "blend_alignment",
        "blend_moving_peaks",
        "blend_stationary_peaks",
        "blend_moving_recovery",
        "blend_stationary_recovery",
        "blend_rotation",
        "companion_catalogs",
    ]:
        file = label + ".csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(file), pd.read_csv(base / file), rtol=1e-4, atol=1e-6
        )
    print("Cycle 4 checks passed")


if __name__ == "__main__":
    verify()
