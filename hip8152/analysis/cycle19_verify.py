"""Independent regression and signed orbit checks for the fixed secondary fit."""

from pathlib import Path

import numpy as np
import pandas as pd
from independent_flux import E, P
from track_test import add_lines, products, speeds, sums


def verify():
    t = E + P * np.arange(24) / 12
    np.testing.assert_allclose(
        speeds(t)[::3], np.tile([40.0, 10.0, 40.0, 70.0], 2), atol=1e-9
    )
    # Resolve a positive Doppler shift of an isolated absorption line.
    x = np.arange(-160, 160, 0.25)
    y = np.tile(-0.7 * np.exp(-0.5 * (x / 3) ** 2), (len(t), 1))
    added = add_lines(x, y, t, 0.01, 0)
    np.testing.assert_allclose(
        x[(added - y).argmin(axis=1)][::3], speeds(t)[::3], atol=0.25
    )
    a, b = products(x, added, t, 300, 0)
    count = np.ones((1, len(t)))
    fit = sums(a, count) / sums(b, count)
    assert 0.0098 < fit[0] < 0.0103
    # Reproduce the resampling formula by explicitly duplicating observations.
    rng = np.random.default_rng(194)
    u, v = rng.normal(size=(2, len(t), 600))
    counts = rng.multinomial(len(t), np.ones(len(t)) / len(t), 50)
    exact = []
    for row in counts:
        i = np.repeat(np.arange(len(t)), row)
        exact.append(np.sum((u[i] - u[i].mean(axis=0)) * (v[i] - v[i].mean(axis=0))))
    np.testing.assert_allclose(sums(u @ v.T, counts), exact, atol=1e-9)
    main = pd.read_csv("optical_track.csv")
    trial = pd.read_csv("optical_track_recovery.csv")
    for name, n in [("HIRES", 79), ("ESPRESSO", 23)]:
        run = main[
            (main.instrument == name) & (main.band == "all") & (main.test_phase == 0)
        ].iloc[0]
        assert run.nights == n and run.low < 0 < run.high and run["tail"] > 0.1
        sel = trial[trial.instrument == name]
        ok = sel[sel.inject_phase == sel.test_phase]
        gain = (ok.flux - run.flux) / ok.injected
        assert gain.between(0.97, 1.10).all()
        assert ok.loc[ok.injected >= 0.001, "tail"].max() < 0.01
        assert sel.loc[sel.inject_phase != sel.test_phase, "flux"].max() < 0
    base = Path(__file__).resolve().parents[1] / "measurements"
    for name in ["optical_track.csv", "optical_track_recovery.csv"]:
        pd.testing.assert_frame_equal(
            pd.read_csv(name), pd.read_csv(base / name), rtol=1e-5, atol=1e-9
        )
    print(
        "Verified signed line shifts, direct repeated-night fits, response gains and summaries."
    )


if __name__ == "__main__":
    verify()
