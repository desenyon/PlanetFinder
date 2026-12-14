"""Exploratory co-moving comparison with the cycle 5 Gaia residual locations."""

from pathlib import Path

import numpy as np
import pandas as pd
from gemini_fringe import SIZE, STARS, detector, load, measure, normalize, transform
from gemini_pair import RED, align


def sky():
    table, _ = align()
    # In the red reconstruction +y is approximately north and -x east.
    # Observed angle minus published PA, all four red binaries, modulo 180.
    correction = table.r_pa_error.median()
    rotation = np.exp(1j * np.deg2rad(correction))
    pa = (np.angle(RED / 1j, deg=True) - correction) % 180
    root = Path(__file__).resolve().parents[1] / "measurements"
    gaia = pd.read_csv(root / "scan_official.csv").set_index("region")
    mask, opp = gaia.loc["mask"], gaia.loc["opposite"]
    points = {
        "center": (mask.east_mean, mask.north_mean),
        "peak": (mask.peak_east, mask.peak_north),
        "opposite": (opp.peak_east, opp.peak_north),
    }
    rows = []
    for name, (east, north) in points.items():
        z = (-east + 1j * north) * 0.001 * rotation
        entry = {
            "point": name,
            "red_axis_deg": pa,
            "gaia_axis_deg": np.degrees(np.arctan2(east, north)) % 180,
            "nearest_mas": 1000 * min(abs(RED - z), abs(RED + z)),
        }
        for half in ["odd", "even"]:
            res, _, w = normalize(load(STARS["HIP_" + half], 832))
            test = measure(transform(res, w), detector(z, 832), SIZE[832])
            entry[half + "_tail"] = test["rotation_tail"]
        rows.append(entry)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    data = sky()
    print(data.round(4).to_string(index=False))
    data.to_csv("gem_sky.csv", index=False, float_format="%.9g")
