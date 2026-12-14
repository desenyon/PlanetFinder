"""Check the atmospheric stress test against the original frozen analysis."""

from pathlib import Path

import numpy as np
import pandas as pd
from sky42 import sky
from sky43 import atmospheric

BASE = Path(__file__).resolve().parents[1] / "measurements"


def run():
    d = pd.read_csv("sky43_stress.csv")
    pd.testing.assert_frame_equal(
        d, pd.read_csv(BASE / "sky43_stress.csv"), rtol=1.0e-5, atol=1.0e-5
    )
    assert len(d) == 480 and d.gain.between(0.9, 1.05).all()
    assert (d.omit_night_min <= d.omit_night_max).all() and (
        d.omit_season_min <= d.omit_season_max
    ).all()
    np.testing.assert_allclose(
        d[["formal", "night", "season", "permutation"]].max(axis=1), d.scale_ppm
    )
    a = pd.read_csv(BASE / "sky42_test.csv").query("case!='fit'").copy()
    a["sign"] = np.where(a.case == "minimum", 1, -1)
    a = a.rename(columns={"selection": "region"})
    m = (
        d[d.model == "base"]
        .loc[d.cut == "whole"]
        .merge(a, on=["rotation", "offset", "sign", "region"], validate="one_to_one")
    )
    assert len(m) == 88
    for col in ["gain", "light_ppm"]:
        np.testing.assert_allclose(m[col + "_x"], m[col + "_y"], rtol=1e-6, atol=1e-4)
    # Verify the direction and size of a 25 km/s Earth-velocity shift.
    series = atmospheric(7588, sky(), np.array([0.0, 25.0]))
    assert np.corrcoef(series[0, :-20], series[1, 20:])[0, 1] > 0.999
    corrected = d[(d.model == "atmosphere") & (d.sign == 1)]
    assert abs(corrected.sky_ppm).max() < 1.0e-6
    joint = corrected[corrected.region == "all"]
    assert (
        len(joint) == 4
        and ((joint.minimum_ppm - joint.light_ppm) / joint.scale_ppm > 3).all()
    )
    splits = corrected[corrected.region.str.startswith("omit")]
    z = (splits.minimum_ppm - splits.light_ppm) / splits.scale_ppm
    assert len(z) == 20 and (z[splits.rotation == 20] > 3).all() and sum(z < 2) == 2
    print(
        "Verified synthetic sky shift, all signed reference fits and wavelength splits."
    )


if __name__ == "__main__":
    run()
