"""Check whether the remaining rotating-star examples also fit the blue CCD and TESS."""

import numpy as np
import pandas as pd
from moving669_bias import fit, kernels, response
from moving669_eclipse import optimize
from moving669_external import broaden
from moving669_orders import SEARCH, raw
from moving669_recovery import ratio, sensitivity
from moving669_scan import correlations, data, operator, permute, tracks


def run():
    table = pd.read_csv("moving669_rotation.csv").query("overlap")
    assert len(table) == 5 and table.template.eq("GJ887").all()
    d, g, spec = data()
    name = "GJ887"
    i = SEARCH.index(name)
    with np.load(raw / "moving669_lib.npz") as z:
        guide = z["guide"]
        optical = z["spectra"][i]
    deriv = kernels(guide)
    cube = correlations(d, g, spec)
    output = []
    for r in table.itertuples():
        model = np.array([[1, 5, r.offset_kms]])
        track = tracks(d.t.to_numpy(), model)
        scores, sd = permute(cube, track, d.block.to_numpy())
        sim = np.concatenate(
            [spec[: len(SEARCH)], broaden(spec[i : i + 1], r.rotation_kms)]
        )
        resp = sensitivity(d, g, sim, 0, model, sd, operator(track), temp=3700)[
            1, 0, :, 0
        ]
        h = np.argmax(resp)
        assert resp[h] > 0
        vals = scores[:, h, 0]
        upper = (vals[0] - np.quantile(vals[1:], 0.01, method="lower")) / resp[h]
        vel = response(deriv, broaden(optical, r.rotation_kms), 3700)
        a = fit(vel, model).iloc[0].to_dict()
        np.testing.assert_allclose(a["low"] * 1e6, r.low_ppm, rtol=1e-6)
        a.update(
            template=name,
            K_kms=5.0,
            offset_kms=r.offset_kms,
            high=min(a["high"], r.red_upper_ppm * 1e-6),
            line_max=upper,
            line_compatible=upper >= a["low"],
            infrared_ratio=ratio(22000, 3700),
        )
        assert a["low"] <= a["high"]
        for wide in [False, True]:
            result = optimize((a, wide))
            result.update(
                rotation_kms=r.rotation_kms,
                blue_template=SEARCH[h],
                blue_upper_ppm=upper * 1e6,
                low_ppm=r.low_ppm,
                red_upper_ppm=r.red_upper_ppm,
            )
            output.append(result)
    out = pd.DataFrame(output)
    print(
        out[
            [
                "offset_kms",
                "rotation_kms",
                "regime",
                "line_ok",
                "blue_upper_ppm",
                "low_ppm",
                "red_upper_ppm",
                "ppm",
                "total_loss",
                "k_mag",
                "repeat_gap",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    out.to_csv("moving669_rotating_eclipse.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    run()
