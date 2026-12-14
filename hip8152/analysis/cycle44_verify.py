"""Check the paired astrometric projection and its end-to-end sign."""

from pathlib import Path

import numpy as np
import pandas as pd
from centroid669 import CLOCK, SKY, controls, fit, read, response, shape, visits

BASE = Path(__file__).resolve().parents[1] / "measurements"


def run():
    tables = {}
    for key in ["crossings", "projection", "sensitivity"]:
        file = f"centroid669_{key}.csv"
        tables[key] = pd.read_csv(file)
        pd.testing.assert_frame_equal(
            tables[key], pd.read_csv(BASE / file), rtol=1e-6, atol=1e-6
        )
    im, ast = read()
    d = visits(ast)
    hits = d[d.hit]
    assert sum(d.hit) == sum(d.test) == 2 and hits.group.nunique() == 1
    assert len(controls(d)) == 18
    p, e, h = CLOCK["c"]
    assert np.all(abs(hits.t - (e - 45 * p)) < h / 48)
    w = shape(hits.t.to_numpy(), CLOCK["c"])
    x = np.stack(hits.design)[:, :2]
    y = np.linalg.lstsq(w[:, None], hits.res, rcond=None)[0][0]
    ref = tables["projection"]
    row = ref[(ref.strict) & (ref.shift_h == 0)].iloc[0]
    np.testing.assert_allclose(1e3 * y, row.projected_uas)
    assert np.linalg.cond(x) > 400
    # Directly inject a source lost along the scan and refit the astrometry.
    u = x[0] * 100
    loss = 484e-6 * w
    disp = -loss / (1 - loss) * (x @ u)
    inj = d.copy()
    inj.loc[inj.hit, "y"] += disp
    result = fit(inj)
    np.testing.assert_allclose(result.res[d.hit] - hits.res, disp, atol=1e-8)
    assert (disp < 0).all()
    np.testing.assert_allclose(result.res[~d.test], d.res[~d.test])
    # A 10 mas displacement is in the local linear response regime.
    model = response(d, im, ast)
    ideal = -SKY[:24] @ x.T
    assert np.corrcoef(ideal.ravel(), model[:24].ravel())[0, 1] > 0.98
    grid = tables["sensitivity"]
    a = grid[(grid.model == "window") & (grid.shift_h == 0) & (grid.depth_ppm == 484)]
    assert (
        len(a) == 9
        and a.outside_empirical_range.sum() == 0
        and a.best_recovery.max() < 0.2
    )
    print(
        "Verified independent astrometric fit, sign, group holdout, response and sensitivity."
    )


if __name__ == "__main__":
    run()
