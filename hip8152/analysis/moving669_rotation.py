"""Fit the optical velocity response to the same broadened lines as the red CCD."""

import numpy as np
import pandas as pd
from moving669_bias import fit, kernels, response
from moving669_external import broaden
from moving669_orders import CORE, NAMES, profile, raw, reference
from moving669_raw import MID
from moving669_recovery import ratio
from moving669_red import estimate, inject, reduce
from moving669_scan import tracks
from moving669_stress import TEMPS, library


def run():
    with np.load(raw / "moving669_lib.npz") as d:
        deriv = kernels(d["guide"])
        spec = d["spectra"]
    with np.load(raw / "moving669_raw.npz") as d:
        w, y, t, block = [d[k] for k in ["wave", "flux", "t", "block"]]
    guide = profile(*reference(), MID, blur=0.9)
    baseline = reduce(w, y, guide)
    lag = pd.read_csv("moving669_raw.csv").lag_kms.to_numpy()
    data = pd.read_csv("moving669_stress.csv").query(
        "test=='stress' and template==match and rotation_kms==filter_kms and pixels==7"
    )
    rows = []
    for r in data.itertuples():
        model = np.array([[1, r.K_kms, r.offset_kms]])
        temp = TEMPS[r.template]
        vel = response(
            deriv, broaden(spec[NAMES.index(r.template)], r.rotation_kms), temp
        )
        a = fit(vel, model).iloc[0]
        upper = r.light_ppm + 3 * r.error_ppm
        loss = a.floor + a.curvature * (a.unconstrained - r.model_ppm * 1e-6) ** 2
        overlap = a.delta_chi2 <= 9 and a.low * 1e6 <= min(a.high * 1e6, upper)
        new_gain = diff = np.nan
        if a.delta_chi2 <= 9:
            # Even if the original injection predicts no overlap, repeat
            # at the faintest brightness that could fit the velocities.
            v = tracks(t, model)[0]
            line = library(r.template, r.rotation_kms)
            color = ratio(MID, temp)
            augmented = inject(w, y, guide, lag, v, line, color, a.low)
            test = estimate(
                baseline, augmented, line(CORE - v[:, None]) * color, block, a.low
            )
            new_gain = test["gain"]
            diff = test["model_difference"]
        rows.append(
            {
                "template": r.template,
                "offset_kms": r.offset_kms,
                "rotation_kms": r.rotation_kms,
                "fixed_ppm": r.model_ppm,
                "fixed_loss": loss,
                "best_ppm": a.fraction * 1e6,
                "best_loss": a.delta_chi2,
                "low_ppm": a.low * 1e6 if a.delta_chi2 <= 9 else np.nan,
                "high_ppm": a.high * 1e6 if a.delta_chi2 <= 9 else np.nan,
                "red_upper_ppm": upper,
                "overlap": overlap,
                "low_gain": new_gain,
                "low_difference": diff,
            }
        )
    out = pd.DataFrame(rows)
    print(out.round(2).to_string(index=False))
    out.to_csv("moving669_rotation.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    run()
