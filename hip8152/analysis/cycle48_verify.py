"""Check the free-offset fit and signed injections with three independent instrument groups."""

import numpy as np
import pandas as pd
from nirc2_gaia import BASE
from south48 import leverage


def run():
    visits = pd.read_csv("south48_visits.csv")
    assert len(visits) == 5 and visits.visit.is_unique
    assert visits.offset_as.max() < 1.4 and visits.usable_pixels.min() > 900
    r = visits[visits.field == "t707"]
    x = -np.sin(2 * np.pi * r.phase.values)
    mat = np.column_stack([x, r.survey == "GALAH", r.survey == "RAVE"])
    w = 1 / (r.error_kms.values * 1000)

    def calc(vel):
        return np.linalg.lstsq(mat * w[:, None], vel * w, rcond=None)[0][0]

    sigma = np.sqrt(np.linalg.inv((mat * w[:, None]).T @ (mat * w[:, None]))[0, 0])
    pred = leverage(visits)
    np.testing.assert_allclose(sigma, pred["sigma_K_ms"])
    v = r.rv_kms.values * 1000
    for level in (-1.0, 0.0, 1.0):
        np.testing.assert_allclose(
            calc(v + x * level + mat[:, 1] * 2000 - 70),
            pred["fitted_K_ms"] + level,
            atol=1e-7,
        )
    assert abs(pred["expected_ms"]) <= pred["max_ms"] < 1.5
    assert sigma > 1100
    s = pd.read_csv("south48_stars.csv")
    assert s.aaps_90as.to_list() == [0, 0, 0, 1, 1]
    img = pd.read_csv("south48_images.csv")
    assert img.loc[img.source == "SkyMapper", "starts"].sum() == 144
    assert not img.loc[img.source != "VLASS", "possible_overlap"].any()
    for name in ("images", "velocity", "visits", "stars"):
        fn = "south48_" + name + ".csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(fn), pd.read_csv(BASE / fn), atol=1e-7, rtol=1e-9
        )
    print(
        "Verified controls, image coverage, single-epoch degeneracy and both signs of the velocity injection."
    )


if __name__ == "__main__":
    run()
