"""Stress-test ideal fringe amplitudes against known red binaries."""

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation
from astropy.time import Time
from gemini_fringe import (
    GRID,
    SIZE,
    STARS,
    X,
    Y,
    detector,
    expected,
    load,
    normalize,
    simulations,
    transform,
)
from independent_flux import hip, phase, star


def efficiency():
    # Published magnitude differences, red, Lester et al. Table 1.
    rows = []
    for key, dm in [("TOI245", 2.39), ("TOI697", 5.17), ("TOI894", 2.41)]:
        res, v, w = normalize(load(STARS[key], 832))
        data = transform(res, w)
        z = detector(expected(key, 832), 832) / SIZE[832]
        i = np.where(abs(GRID - z) * SIZE[832] < 0.05, data, -np.inf).argmax()
        center = GRID.flat[i]
        fringe = 2 * np.cos(2 * np.pi * (X * center.real + Y * center.imag) / 256)
        ideal = transform(fringe * v, w).flat[i] * 10 ** (-0.4 * dm)
        rows.append(
            {
                "star": key,
                "delta_mag": dm,
                "peak": data.flat[i],
                "ideal": ideal,
                "ratio": data.flat[i] / ideal,
            }
        )
    return pd.DataFrame(rows)


def timing():
    meta = pd.read_csv("alopeke.tsv", sep="\t")
    start = meta.loc[meta.object == "TOI266.01", "ut"].unique()
    assert len(start) == 5
    p, e, dur = hip["short"]
    site = EarthLocation.from_geodetic(-155.469, 19.824, 4213)
    t = Time(start.tolist(), scale="utc", location=site)
    b = (t.tdb + t.light_travel_time(star)).jd - 2457000
    # Pad the last cube to 65 s for readout.
    limits = phase(np.array([min(b), max(b) + 65 / 86400]), p, e)
    assert (limits < -dur / 2).all()
    return pd.DataFrame(
        [
            {
                "pairs": len(start),
                "start_phase_h": limits[0],
                "end_phase_h": limits[1],
                "duration_h": dur,
            }
        ]
    )


def stress(factor):
    parts = []
    for key in ("HIP_odd", "HIP_even"):
        res, v, w = normalize(load(STARS[key], 832))
        parts.append((transform(res, w), v * factor, w))
    z = detector(expected("HIP", 832), 832)
    df = pd.DataFrame(simulations(parts, z, SIZE[832]))
    df["factor"] = factor
    return df


if __name__ == "__main__":
    eff = efficiency()
    for name, df in [
        ("efficiency", eff),
        ("stress", stress(eff.ratio.min())),
        ("timing", timing()),
    ]:
        df.to_csv("gem_" + name + ".csv", index=False, float_format="%.9g")
        print(df.round(5).to_string(index=False))
