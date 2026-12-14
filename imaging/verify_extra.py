"""Offline checks for the supplementary Gaia, Kepler and TESS analyses."""

import numpy as np
import pandas as pd
from scipy.ndimage import shift

from imaging.extra_flux import component, fit, gp, keys
from imaging.projected import interp, shifted
from imaging.windows import WORK, observations, profile


def check_flux():
    x = np.linspace(-12, 12, 49)
    box = (abs(x) < 2).astype(float)
    y = 7 + 3 * x - 71 * box
    for score, weight in (fit(x, y, box, 100.0), gp(x, y, box, [200, 12, 100])):
        np.testing.assert_allclose(score / weight, 71)
    # Large fake transits in the original clean discovery aperture should
    # have zero response in both extra channels and the extended test.
    _, epoch, h = keys["outer"]
    t = epoch + x / 24
    flags = np.arange(len(x)) % 4 == 0
    clean = -10000 * ((abs(x) < h / 2) & ~flags).astype(float)
    obs = [
        (
            t,
            clean,
            [200, 12, 100],
            np.zeros_like(x),
            500,
            flags,
            np.ones((3, len(t)), bool),
        )
    ]
    results = component(obs, "outer")
    np.testing.assert_allclose(results[:, :, 0], 0)
    assert results[0, 2, 1] > 0 and results[0, 3, 1] == 0

    a = pd.read_csv(WORK / "extra_flux.csv")
    assert len(a) == 15 and not a.duplicated(["key", "mode"]).any()
    assert (a.error >= a[["formal", "scatter", "quarter_error"]].max(axis=1)).all()
    extended = a.query("mode=='extended'").set_index("key")
    assert (extended.leave_min > 0).all()
    np.testing.assert_allclose(
        extended.loc[["inner", "outer", "known"], "depth"], [36.6, 41.4, 50.1], atol=0.1
    )
    fast = pd.read_csv(WORK / "fast.csv").set_index("key")
    assert (fast.error > fast.shot_ppm).all()
    np.testing.assert_allclose(
        fast.loc["outer", ["depth", "error", "shot_ppm"]],
        [126.65, 490.12, 85.76],
        atol=0.1,
    )


def check_images():
    row, frames, refs = observations()
    assert row.transit_id == 65531625672160445 and len(refs) == 49
    np.testing.assert_allclose(profile(frames), profile(2 * frames), rtol=1e-6)
    rng = np.random.default_rng(42)
    x = rng.random((4, 18))
    centers = np.array([7.1, 8.4, 8.1, 9.2])
    offsets = np.array([-3.4, -2.8, 1.1, 3.5])
    y = np.stack(
        [shift(a, b, order=1, mode="grid-constant") for a, b in zip(x, offsets)]
    )
    for sign in [-1, 1]:
        np.testing.assert_allclose(
            shifted(x, centers, offsets, sign), interp(y, centers + sign * offsets)
        )
    for name in ["windows", "projected"]:
        grid = pd.read_csv(WORK / f"{name}.csv")
        assert grid.hits.between(0, grid.angles).all()
        assert (grid.groupby("mas").hits.diff().dropna() <= 0).all()
    assert (grid.score < grid.threshold).all()
    pairs = pd.read_csv(WORK / "catalog_pairs.csv")
    assert len(pairs) == 20 and sum(pairs.ratio > 1) == 17
    assert pairs.loc[pairs.ratio > 1, "angle_error"].max() < 25


if __name__ == "__main__":
    check_flux()
    check_images()
    print(
        "Gaia images, catalog pairs, Kepler sample separation and TESS checks passed."
    )
