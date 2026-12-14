"""Apply the blind radial procedure to three known binaries on an independent Gemini night."""

import csv
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from gem49_fringe import SCALE, maps, score
from gem49_power import HERE, reduce_one
from gemini_fringe import X, Y, transform
from nirc2_gaia import BASE


def reduce_checks():
    with (HERE / "alopeke.tsv").open() as f:
        pins = [
            r
            for r in csv.DictReader(f, delimiter="\t")
            if r["object"] in ("HR 0547", "HR 0497", "TOI245", "TOI697", "TOI894")
            and r["file"][14] == "r"
        ]
    assert len(pins) == 13
    with ProcessPoolExecutor(3) as pool:
        observed = pd.DataFrame(pool.map(reduce_one, pins))
    observed.to_csv("gem49_standards.csv", index=False)


def check():
    g = pd.read_csv("gem49_standards.csv")
    assert g.band.eq("Red-832").all()
    compare = g[g.star.str.startswith("HR") & g.at_ceiling.eq(0)]
    controls = [maps(c) for _, c in compare.groupby("star")]
    positions = (
        pd.read_csv(BASE / "gem_fringe.csv").query("band_nm==832").set_index("star")
    )
    scale = SCALE["r"]
    results = []
    for entry in pd.read_csv(BASE / "gem_efficiency.csv").itertuples():
        ref = positions.loc[entry.star]
        expected = ref.pred_dx + 1j * ref.pred_dy
        sample = g[g.star == entry.star]
        parts = maps(sample)
        info, _ = score(parts, controls, abs(expected) * scale, scale)
        loc = info["dx"] + 1j * info["dy"]
        fringe = 2 * np.cos(2 * np.pi * (X * loc.real + Y * loc.imag) / 256)
        fractions = []
        for a, visibility, weight in parts:
            idx = (128 + info["dy"], 128 + info["dx"])
            ideal = transform(fringe * visibility, weight)[idx] * 10 ** (
                -0.4 * entry.delta_mag
            )
            fractions.append(a[idx] / ideal)
        results.append(
            dict(
                star=entry.star,
                delta_mag=entry.delta_mag,
                ceiling=sample.at_ceiling.sum(),
                error_px=min(abs(expected - loc), abs(expected + loc)),
                odd_ratio=fractions[0],
                even_ratio=fractions[1],
                **info,
            )
        )
    pd.DataFrame(results).to_csv(
        "gem49_controls.csv", index=False, float_format="%.10g"
    )


if __name__ == "__main__":
    reduce_checks()
    check()
