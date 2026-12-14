"""Check astrometry, injection propagation, pixel quality and summary reproduction."""

from pathlib import Path

import numpy as np
import pandas as pd
from field_motion import track
from field_search import shifts, stats, templates, test_grid
from gaia_scan import pixels, predictor
from gaia_windows import windows


def verify():
    d, _ = windows()
    delta, meta = track(d)
    assert meta["span_mas"] > 650
    # HIP 8152 moves southwest. A star at its 2019 position was southwest
    # of HIP 8152 in early 2015.
    assert (delta[0] < 0).all()
    d["motion"] = list(delta)
    xy, _ = test_grid()
    assert len(xy) == 319 and np.allclose(xy[-1], -xy[-2])
    for _, half in d.groupby("half"):
        half = half.reset_index(drop=True)
        center = np.array([[0.0, 0.0], [300.0, 150.0]])
        mapped = shifts(half, center)
        restored = np.linalg.solve(np.stack(half["T"]), mapped.transpose(0, 2, 1))
        np.testing.assert_allclose(
            restored.transpose(0, 2, 1) - np.stack(half.motion)[:, None, :],
            np.broadcast_to(center, mapped.shape),
            atol=1e-9,
        )
        # Compare the accelerated transfer with an explicit injection in
        # the normalized pixels, keeping primary geometry and weights fixed.
        g = half.group.to_numpy()
        op = predictor(half, g)
        model = templates(half, center)
        obs, transfer = stats(half, center, center)
        image = pixels(half)
        r = op @ image
        noise = 1.4826 * np.median(abs(r - np.median(r, axis=0)), axis=0)
        w = 1 / np.maximum(noise, 1e-6) ** 2
        first = g == g[0]
        core = model[first, :, 0]
        core = core - np.average(core, weights=w, axis=1)[:, None]
        injected = op @ (image + 0.003 * model[:, :, 1])
        direct = (injected[first] * w * core).sum() / np.sqrt(first.sum())
        np.testing.assert_allclose(
            direct, obs[0, 0] + 0.003 * transfer[0, 0, 1], rtol=1e-9
        )
    root = Path(__file__).resolve().parents[1] / "measurements"
    for name in [
        "diagnostics",
        "geometry",
        "positions",
        "recovery",
        "surveys",
        "windows",
        "wings",
        "history",
    ]:
        file = "field_" + name + ".csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(file),
            pd.read_csv(root / file),
            check_exact=False,
            atol=1e-5,
            rtol=1e-5,
        )
    table = pd.read_csv("field_windows.csv")
    assert table.epoch.nunique() == 2 and table.inside.all()
    assert (table.blank | (table.sat_mask > 0.5)).all()
    assert table.satstar.sum() == table.matches.sum() == 4
    inj = pd.read_csv("field_recovery.csv")
    assert inj.query("flux_ppm==187").recovered.sum() == 0
    print(
        "Verified motion sign, CCD geometry, flux response, Pan-STARRS overlap and eight cycle 7 summaries."
    )


if __name__ == "__main__":
    verify()
