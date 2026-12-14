"""Aperture, template mismatch, rotation and velocity-grid checks for the red CCD."""

from functools import lru_cache

import numpy as np
import pandas as pd
from moving669_external import TESTS
from moving669_orders import CORE, INJECT, profile, raw, reference
from moving669_raw import MID, extract, load
from moving669_recovery import TEMP, ratio
from moving669_red import estimate, inject, reduce, template
from moving669_scan import tracks

TEMPS = dict(zip(INJECT, TEMP)) | {"GJ887": 3700}
library = lru_cache(maxsize=None)(template)


def run():
    obs = load()
    tab = pd.read_csv("moving669_raw.csv")
    assert np.array_equal(tab.koaid, obs.koaid)
    with np.load(raw / "moving669_raw.npz") as data:
        w, original, t, block = [data[k] for k in ["wave", "flux", "t", "block"]]
    guide = profile(*reference(), MID, blur=0.9)
    results = []
    for width in [3, 2, 4]:
        y = (
            original
            if width == 3
            else np.stack([extract(row, width)[0] for row in obs.itertuples()])
        )
        baseline = reduce(w, y, guide)

        # Hold initial wavelength guesses fixed across extractions, then
        # refit each alignment and continuum, including after each addition.
        def trial(label, name, k, gamma, ppm, rot, y=y, baseline=baseline, width=width):
            v = tracks(t, np.array([[1, k, gamma]]))[0]
            f = ppm / 1e6
            spec = library(name, rot)
            color = ratio(MID, TEMPS[name])
            injected = inject(w, y, guide, tab.lag_kms.values, v, spec, color, f)
            filters = [(name, rot)]
            if label == "stress" and filters[0] != ("gj581_harps", 2):
                filters.append(("gj581_harps", 2))
            for target, speed in filters:
                pattern = library(target, speed)(CORE - v[:, None]) * ratio(
                    MID, TEMPS[target]
                )
                result = estimate(baseline, injected, pattern, block, f)
                results.append(
                    dict(
                        test=label,
                        pixels=2 * width + 1,
                        template=name,
                        K_kms=k,
                        offset_kms=gamma,
                        model_ppm=ppm,
                        rotation_kms=rot,
                        match=target,
                        filter_kms=speed,
                        **{
                            j: result[j]
                            for j in [
                                "gain",
                                "light_ppm",
                                "error_ppm",
                                "model_difference",
                            ]
                        },
                    )
                )

        if width == 3:
            allowed = pd.read_csv(raw / "moving669_allowed.csv")
            assert len(allowed) == 39 and (allowed.multiplier == 1).all()
            for row in allowed.itertuples():
                trial(
                    "floor", row.template, row.K_kms, row.offset_kms, row.low * 1e6, 2
                )
        for _, _, k, gamma, ppm in TESTS[1:]:
            for name in ["gj581_harps", "GJ887", "gj699_harps"]:
                for rot in [2, 5, 10, 20]:
                    trial("stress", name, k, gamma, ppm, rot)
        print(width, len(results), flush=True)
    out = pd.DataFrame(results)
    out.to_csv("moving669_stress.csv", index=False, float_format="%.9g")
    z = out.query("test=='stress'")
    print(
        z.groupby(["template", "rotation_kms", "filter_kms"])[
            ["gain", "model_difference"]
        ]
        .min()
        .round(3)
    )
    z = out.query("test=='floor' and model_difference<=3")
    print(z.round(2).to_string(index=False))


if __name__ == "__main__":
    run()
