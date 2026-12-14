"""Check orientation, group holdouts, injected flux response and compact outputs."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from gaia_scan import SKY, pixels, predictor, signals
from gaia_windows import geometry, windows


def verify():
    m = np.array([[59, 0.5], [-0.3, 177]])
    source = np.array([8.2, 5.1])
    start = np.array([-450, -800])
    w, z = start + m @ source
    ast = SimpleNamespace(centroid_pos_al=[w], calculated_pos_ac=[z])
    for theta, expected in [(0, [180, -100]), (90, [100, 180])]:
        im = SimpleNamespace(
            sample_size_al=[59],
            sample_size_ac=[177],
            shear_term_al=[0.5],
            shear_term_ac=[-0.3],
            sample_pos_al=[start[0]],
            sample_pos_ac=[start[1]],
            scan_pos_angle=[theta],
        )
        center, T, _ = geometry(im, ast, 0)
        np.testing.assert_allclose(center, source)
        np.testing.assert_allclose(m @ T @ [100, 180], expected)
    d, _ = windows()
    assert d.groupby("visit").half.nunique().max() == 1
    assert d.groupby("group").half.nunique().max() == 1
    for _, part in d.groupby("half"):
        g = part.group.to_numpy()
        op = predictor(part, g)
        same = g[:, None] == g[None, :]
        np.testing.assert_array_equal(op[same], np.eye(len(g))[same])
        np.testing.assert_allclose(op @ np.ones(len(g)), 0, atol=1e-10)
        im = pixels(part)
        added = 0.003 * signals(part, g, SKY[[76]])[:, :, 0]
        assert added.max() > 1e-4
        np.testing.assert_allclose(op @ (im + added) - op @ im, op @ added, atol=1e-12)
    root = Path(__file__).resolve().parents[1] / "measurements"
    for name in [
        "geometry",
        "peaks",
        "recovery",
        "official",
        "outer",
        "speckle",
        "palomar",
    ]:
        file = "scan_" + name + ".csv"
        actual = pd.read_csv(file)
        expected = pd.read_csv(root / file)
        pd.testing.assert_frame_equal(
            actual, expected, check_exact=False, atol=1e-5, rtol=1e-4
        )
    recovery = pd.read_csv("scan_recovery.csv")
    assert recovery.query("flux_ppm==187").recovered.sum() == 0
    assert recovery.query("flux_ppm==3000 and radius_mas>=300").recovered.sum() == 96
    print("Verified geometry, holdouts, linear response and seven cycle 5 summaries.")


if __name__ == "__main__":
    verify()
