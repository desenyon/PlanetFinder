"""Check date grouping, masked regions, PSF injection and table reproduction."""

from pathlib import Path

import numpy as np
import pandas as pd
from des_images import BANDS, catalog, images, kernel
from scipy.ndimage import shift


def verify():
    folder = Path(__file__).resolve().parents[1] / "measurements"
    for name in ["survey_coverage.csv", "des_recovery.csv"]:
        pd.testing.assert_frame_equal(
            pd.read_csv(name), pd.read_csv(folder / name), rtol=1e-5, atol=1e-7
        )
    a = pd.read_csv("survey_coverage.csv")
    d = a[a.instrument == "decam"].iloc[0]
    assert d.in_window == 1 and d.distinct_bounds == 74
    t = pd.read_csv("des_recovery.csv")
    assert (t.core_masked == 1).all()
    assert (
        t.loc[t.east == 4, "recovered"].isna().all()
        and (t.loc[t.east == 4, "usable"] == 0).all()
    )
    assert (t.loc[t.east == -4, "usable"] == t.loc[t.east == -4, "grid"]).all()
    ref = catalog()
    for band in BANDS:
        im, valid, e, n, p, mag = images(band, ref)
        assert abs(mag - ref["mags"][band]) < 0.3
        y, x = np.unravel_index(np.argmin(np.hypot(e + 4, n + 24)), e.shape)
        cut = np.s_[y - 8 : y + 9, x - 8 : x + 9]
        assert valid[cut].all()
        y0, x0 = np.indices(p.shape) - 8
        f = kernel(p)
        model = p * 389 + 30 - 2 * x0 + 4 * y0 + 2 * x0 * y0 - y0**2
        np.testing.assert_allclose((model * f).sum(), 389, atol=1e-8)
        image = im[cut]
        star = shift(p, [0.23, -0.33])
        delta = ((image + 500 * star) * f).sum() - (image * f).sum()
        np.testing.assert_allclose(delta, 500 * (star * f).sum(), atol=1e-8)
    print("Cycle 10 checks passed")


if __name__ == "__main__":
    verify()
