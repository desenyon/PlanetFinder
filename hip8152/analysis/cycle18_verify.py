"""Compare velocity grid with a direct weighted projection at several orbits."""

from pathlib import Path

import numpy as np
import pandas as pd
from epoch_spectra import WAVE
from gaia_tracks import SPEED, C, G, K, combined, measure, nuisance, read, tracks
from independent_flux import E, P


def verify():
    t, y, s, centers, clean = read()
    assert clean.sum() == 19
    lines, primary, w = nuisance(y, s, centers)
    theta = 2 * np.pi * (t - E) / P
    grid = tracks(theta)
    z, flux, err = measure(grid, combined(lines), w)
    assert len(grid) == 476
    # Direct full matrix comparison, including the loss to the time mean.
    for j in [0, z.argmax(), len(grid) - 1]:
        v = G[j] - K[j] * np.sin(theta)
        assert np.max(abs(SPEED[grid[j]] - v)) < 1.0001
        num = den = 0
        for center in centers:
            keep = (abs(WAVE - center) < 1.2) & (np.isfinite(y + s) & (s > 0)).all(
                axis=0
            )
            x = WAVE[keep]
            sigma = np.median(s[:, keep] * np.sqrt(w[:, None]), axis=0)
            data = y[:, keep]
            shifted = primary(x[None, :] / (1 + SPEED[grid[j], None] / C))
            nuisance_cols = (
                np.array(
                    [np.ones_like(x), x, primary(x), primary(x, 1), primary(x, 2)]
                ).T
                / sigma[:, None]
            )

            def remove(u, design=nuisance_cols, sig=sigma):
                a = (u - np.average(u, axis=0, weights=w)) / sig
                return a - np.linalg.lstsq(design, a.T, rcond=None)[0].T @ design.T

            basis = remove(shifted)
            den += np.sum(w[:, None] * basis**2)
            num += np.sum(w[:, None] * remove(data) * basis)
        np.testing.assert_allclose(
            [z[j], flux[j], err[j]],
            [num / np.sqrt(den), num / den, 1 / np.sqrt(den)],
            rtol=1e-7,
        )
    assert (K[z.argmax()], G[z.argmax()]) == (30, 40)
    d = pd.read_csv("gaia_tracks.csv")
    assert (d.score < d.critical).all() and d["tail"].between(0.05, 0.07).all()
    a = pd.read_csv("gaia_track_recovery.csv")
    assert a.trials.sum() == 450 and (a.located <= a.above).all()
    assert a.loc[a.light_fraction == 0.1, "located"].sum() == 40
    assert a.loc[a.light_fraction <= 0.01, "located"].sum() == 0
    obs = pd.read_csv("track_coverage.csv")
    assert obs.visits.tolist() == [76, 1, 15, 5] and obs.overlaps.sum() == 0
    base = Path(__file__).resolve().parents[1] / "measurements"
    for name in ["gaia_tracks.csv", "gaia_track_recovery.csv", "track_coverage.csv"]:
        pd.testing.assert_frame_equal(
            pd.read_csv(name), pd.read_csv(base / name), rtol=1e-5, atol=1e-5
        )
    print(
        "Verified independent projection, velocities, coverage, null tails and recovery summaries."
    )


if __name__ == "__main__":
    verify()
