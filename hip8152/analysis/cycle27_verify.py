"""Check independent scan groups, projected signal response and image summaries."""

from pathlib import Path

import numpy as np
import pandas as pd
from gaia669_images import selected
from gaia_scan import SKY, pixels, predictor, signals


def verify():
    d, info = selected()
    assert info["complete"] == 411 and info["groups"] == 32
    for key in ["group", "visit"]:
        assert d.groupby(key).half.nunique().max() == 1
    for _, part in d.groupby("half"):
        groups = part.group.to_numpy()
        operator = predictor(part, groups)
        frame = pixels(part)
        added = 0.003 * signals(part, groups, SKY[[76]])[:, :, 0]
        assert added.max() > 1.0e-4
        np.testing.assert_allclose(
            operator @ (frame + added) - operator @ frame,
            operator @ added,
            atol=1.0e-12,
        )
    peaks = pd.read_csv("gaia669_image_peaks.csv")
    assert (peaks.score < peaks.threshold).all()
    tests = pd.read_csv("gaia669_image_recovery.csv")
    assert tests.trials.sum() == 720
    assert tests.query("flux_ppm==484").recovered.sum() == 3
    assert tests.query("flux_ppm==10000 and radius_mas>=225").recovered.sum() == 120
    base = Path(__file__).resolve().parents[1] / "measurements"
    for name in ["geometry", "peaks", "recovery"]:
        file = "gaia669_image_" + name + ".csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(file), pd.read_csv(base / file), rtol=1.0e-5, atol=2.0e-6
        )
    print(
        "Verified scan splits, response, injection recovery and three image summaries."
    )


if __name__ == "__main__":
    verify()
