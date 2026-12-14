"""Geometry and sensitivity checks plus regression tests against the small tables."""

from pathlib import Path

import numpy as np
import pandas as pd
from gemini_fringe import GRID, SIZE, STARS, X, Y, detector, load, normalize, transform
from gemini_pair import RED, align, frame
from scipy.signal import correlate


def verify():
    table, blue = align()
    assert table.use.sum() == 3 and table.check_894_arcsec.max() < 0.05
    assert np.isclose(abs(blue), abs(RED))
    np.testing.assert_allclose(detector(RED, 832) / SIZE[832], 83 - 13j)
    np.testing.assert_allclose(detector(1 + 2j, 562), 2 + 1j)
    assert set(STARS["HIP_odd"]).isdisjoint(STARS["HIP_even"])
    for band in [562, 832]:
        im, _, _ = frame(266, band)
        y, x = np.unravel_index(im.argmax(), im.shape)
        core = im[y - 6 : y + 7, x - 6 : x + 7]
        k = core - core.mean()
        k /= np.sum(k * k)
        test = np.zeros_like(im)
        test[94:107, 144:157] = core
        np.testing.assert_allclose(
            correlate(test, k, mode="same")[88:113, 138:163],
            correlate(core, k, mode="full"),
            atol=1e-12,
        )
        p = load(STARS["HIP_odd"], band)
        residual, visibility, w = normalize(p)
        # Inject at a known off-axis integer lag. Check both conjugate peaks.
        z = 71 - 34j
        inj = visibility * 2 * np.cos(2 * np.pi * (X * z.real + Y * z.imag) / 256)
        response = transform(inj, w)
        assert abs(GRID.flat[response.argmax()]) == abs(z) and GRID.flat[
            response.argmax()
        ] in (z, -z)
        np.testing.assert_allclose(response[GRID == z], response[GRID == -z])
        np.testing.assert_allclose(
            transform(residual + 0.001 * inj, w) - transform(residual, w),
            0.001 * response,
            atol=1e-12,
        )
    root = Path(__file__).resolve().parents[1] / "measurements"
    for name in (
        "alignment",
        "sky",
        "controls",
        "fit",
        "recovery",
        "fringe",
        "fringe_recovery",
        "efficiency",
        "stress",
        "timing",
    ):
        file = f"gem_{name}.csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(file),
            pd.read_csv(root / file),
            check_exact=False,
            rtol=1e-5,
            atol=1e-6,
        )
    t = pd.read_csv("gem_fringe.csv")
    positives = t[(t.band_nm == 832) & t.star.isin(["TOI245", "TOI697", "TOI894"])]
    assert (
        len(positives) == 3
        and positives.local_max.all()
        and positives.rotation_tail.max() <= 0.01
    )
    assert t[t.star.str.startswith("HIP")].rotation_tail.min() > 0.01
    print(
        "Verified relative orientation, patch and fringe injections, split groups, positive checks and ten Gemini tables."
    )


if __name__ == "__main__":
    verify()
