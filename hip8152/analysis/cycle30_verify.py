"""Verify registration, detector selection and injection response on independent replay."""

from pathlib import Path

import numpy as np
import pandas as pd
from nirc2_search import DXY, RADII, filter_stack, prepare
from nirc2_stack import BANDS, WIDTH, raw
from scipy.ndimage import map_coordinates

BASE = Path(__file__).resolve().parents[1] / "measurements"


def verify():
    def check(name):
        path = f"nirc2_{name}.csv"
        d = pd.read_csv(path)
        pd.testing.assert_frame_equal(
            d, pd.read_csv(BASE / path), rtol=1.0e-6, atol=0.0001
        )
        return d

    d = check("frames")
    assert len(d) == 31 and sum(d.used) == 27 and (d.used == (d.frame_sat == 0)).all()
    assert d[d.used].groupby("band").size().eq(9).all()
    assert sum(d[d.used].core_5k == 0) == 1
    peak = check("peak").iloc[0]
    controls = check("comparison")
    assert len(controls) == 8
    expected = controls[controls.star == "target"].set_index("band").score
    np.testing.assert_allclose(
        [peak.k_score, peak.br_score], [expected.Kcont, expected.Brgamma]
    )
    rec = check("recovery")
    assert len(rec) == 50 and (rec.plus_j <= rec.two_nights).all()
    assert all(rec.two_nights.between(0, rec.positions))
    # Compare the fast model injection with an image-space injection at an
    # integer offset. Linear interpolation is exact here on the Cartesian grid.
    for band in BANDS:
        a = np.load(raw / f"nirc2_{band}.npy")
        y, x = np.unravel_index(a.argmax(), a.shape)
        assert abs(y - WIDTH) <= 1 and abs(x - WIDTH) <= 1
        grid, response, core, _ = prepare(band)
        loc = np.array([24, 32])
        weight = 484 / (1e6 - 484)
        y, x = loc + WIDTH
        a[y - 10 : y + 11, x - 10 : x + 11] += weight * core
        direct = filter_stack(a)[0] - grid
        predicted = weight * map_coordinates(
            response, 20 + DXY - loc[:, None, None], order=1, mode="grid-constant"
        )
        np.testing.assert_allclose(direct, predicted, rtol=1.0e-6, atol=1.0e-10)
        assert RADII[np.argmax(np.max(predicted, axis=1))] == 40
    print(
        "Cycle 30 detector, stacks, rotations, control stars and source recovery checks passed."
    )


if __name__ == "__main__":
    verify()
