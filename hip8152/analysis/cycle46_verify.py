"""Test the companion projection and check the public image and injection counts."""

import numpy as np
import pandas as pd
from scipy.ndimage import spline_filter
from vista46_fit import CUTS, X, Y, angles, projection, sample
from vista46_inputs import BASE


def check_projection():
    psf = spline_filter(np.exp(-0.5 * ((X / 1.1) ** 2 + (Y / 1.3) ** 2)))
    center = np.array([0.32, -0.25])
    keep = (np.hypot(X, Y) > 4) & (np.hypot(X, Y) < 13)
    shifts = angles([2.2, -1.3])
    g = projection(psf, keep, center, shifts)
    assert np.unique(np.round(shifts, 5), axis=0).shape == (25, 2)
    np.testing.assert_allclose(np.linalg.norm(shifts, axis=1), np.hypot(2.2, 1.3))
    main = sample(psf, *center)[keep]
    alt = sample(psf, *(center + shifts[0]))[keep]
    assert np.argmax(sample(psf, *(center + shifts[0]))) == np.argmax(
        (Y == -2) & (X == 3)
    )
    for contrast in [-0.04, 0, 0.006, 0.010, 0.040]:
        result = g[0] @ (main + 0.009 + contrast * alt)
        np.testing.assert_allclose(result, contrast, atol=1e-12)


def run():
    check_projection()
    fields = pd.read_csv("vista46_fields.csv")
    assert fields.products.sum() == 51 and not fields.inside.any()
    geom = pd.read_csv("vista46_geometry.csv")
    t = geom[geom.used]
    assert (
        len(geom) == 32 and geom.file.is_unique and len(t) == 16 and t.chip.eq(10).all()
    )
    assert (geom.chip.eq(0) == geom.selection.eq("pointing")).all()
    assert t.raw_frames.sum() == 32 and t.band.value_counts().eq(4).all()
    assert set(np.floor(t.mjd)) == {55268, 55308}
    ks = pd.read_csv(BASE / "nirc2_peak.csv").separation_as.item()
    f = pd.read_csv("vista46_wings.csv")
    assert set(f.file) == set(t.file) and len(f) == 96
    assert set(f.model) == {"common", "distant"} and set(f.mask_adu) == set(CUTS)
    assert not f.duplicated(["file", "mask_adu", "model"]).any()
    assert (
        f.held.eq((f.stars + 2) // 3).all()
        and np.isfinite(f.select_dtypes("number")).all().all()
    )
    assert np.max(np.abs(f[["dx", "dy"]].values)) < 0.85
    for col in ["above", "detected"]:
        for level in (6, 10, 40):
            assert f[f"{col}_{level}"].between(0, f.held).all()
    assert f.above_6.le(f.above_10).all() and f.above_10.le(f.above_40).all()
    np.testing.assert_allclose(f[f.model == "common"].sep_as, ks, atol=1e-6)
    assert f[f.model == "distant"].sep_as.between(0.999, 1.011).all()
    assert f[f.mask_adu == 20000].hidden.all()
    assert f.fraction.lt(f.threshold).all()
    for key, order in [
        ("geometry", ["file"]),
        ("wings", ["file", "mask_adu", "model"]),
        ("fields", ["star", "instrument"]),
    ]:
        path = "vista46_" + key + ".csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(path).set_index(order).sort_index(),
            pd.read_csv(BASE / path).set_index(order).sort_index(),
            rtol=1e-5,
            atol=1e-6,
        )
    print(
        "Verified signed synthetic companions, exposure counts, positions and injection tables."
    )


if __name__ == "__main__":
    run()
