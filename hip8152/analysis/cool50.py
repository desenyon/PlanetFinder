"""Fit and cross-inject independent FEROS line patterns into fixed Keck visits."""

from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from cool50_inputs import library
from sky43 import (
    BASE,
    CORE,
    FULL,
    CubicSpline,
    atmospheric,
    broaden,
    collect,
    inject,
    ratio,
    sky,
    summarize,
    tracks,
    vectors,
)


def experiment(inputs):
    name, model, original, exposure, observations, velocity, air = inputs
    candidates = pd.read_csv(BASE / "moving669_rotating_eclipse.csv").query(
        "line_ok and regime=='expanded' and total_loss<=9 and rotation_kms==10"
    )
    assert len(candidates) == 2
    output = []
    for r in candidates.itertuples():
        for sign in (1, -1):
            z = tracks(
                exposure.t.to_numpy(), np.array([[1, sign * r.K_kms, r.offset_kms]])
            )[0]
            ppm = r.low_ppm
            pieces = {}
            cross = {}
            for mid, (group, guide, mask) in observations.items():
                base = np.stack([row[0] for row in group.values()])
                color = ratio(mid, 3700)
                source = CubicSpline(FULL, broaden(model[mid], r.rotation_kms))
                added = inject(group, mid, z, source, color, ppm * 1e-6, guide, mask)
                measured = source(CORE - z[:, None]) * color
                pieces[mid] = vectors(
                    base, added, measured, air[mid], mask, velocity, "atmosphere"
                )
                # Hold the injection fixed, but measure it through the original GJ 887 pattern.
                old = (
                    CubicSpline(FULL, broaden(original[mid], r.rotation_kms))(
                        CORE - z[:, None]
                    )
                    * color
                )
                cross[mid] = vectors(
                    base, added, old, air[mid], mask, velocity, "atmosphere"
                )[0][1].sum()
            for omit in [None, *pieces]:
                region = "all" if omit is None else f"omit{omit}"
                selection = [p for m, p in pieces.items() if m != omit]
                fit = summarize(selection, exposure, ppm)
                cross_response = sum(v for m, v in cross.items() if m != omit)
                inc = sum(v[0][1].sum() for v in pieces.values())
                share = 0 if omit is None else pieces[omit][0][1].sum() / inc
                output.append(
                    {
                        "label": name,
                        "included": name != "GJ 667 C",
                        "omitted_share": share,
                        "offset": r.offset_kms,
                        "sign": sign,
                        "region": region,
                        "minimum_ppm": ppm,
                        "light_ppm": fit["light_ppm"],
                        "error_ppm": fit["scale_ppm"],
                        "gain": fit["gain"],
                        "difference_sigma": (ppm - fit["light_ppm"]) / fit["scale_ppm"],
                        "cross": cross_response,
                    }
                )
    print(name, flush=True)
    return output


def run():
    models = library()
    visits, bands = collect()
    ids = sorted(set.intersection(*(set(a[0]) for a in bands.values())))
    assert len(ids) == 55 and len(bands) == 5
    exposure = visits.iloc[ids]
    tell = sky()
    velocity = (
        pd.read_csv("sky42_orders.csv")
        .query("mid==7132")
        .set_index("index")
        .loc[ids]
        .helio.to_numpy()
    )
    airs = {mid: atmospheric(mid, tell, velocity) for mid in bands}
    observations = {
        mid: ({k: available[k] for k in ids}, guide, mask)
        for mid, (available, guide, _, mask) in bands.items()
    }
    tasks = [
        (name, model, models["original"], exposure, observations, velocity, airs)
        for name, model in models.items()
    ]
    with ProcessPoolExecutor(3) as pool:
        result = pd.DataFrame(
            [r for group in pool.map(experiment, tasks) for r in group]
        )
    on = ["offset", "sign", "region"]
    original = result[result.label == "original"][on + ["cross"]].rename(
        columns={"cross": "std"}
    )
    result = result.merge(original, on=on, validate="many_to_one")
    result["original_response"] = result["cross"] / result["std"]
    result.drop(columns=["cross", "std"]).to_csv(
        "cool50_response.csv", index=False, float_format="%.10g"
    )


if __name__ == "__main__":
    run()
