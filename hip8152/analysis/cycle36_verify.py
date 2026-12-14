"""Verify that the second CHEOPS sample is independent of the first."""

import numpy as np
import pandas as pd
from legacy_survey import BASE


def run():
    tables = {}
    for name in ["inventory", "visits", "fits", "joint", "toi669", "ratios", "pooled"]:
        file = f"geneva36_{name}.csv"
        d = tables[name] = pd.read_csv(file)
        pd.testing.assert_frame_equal(d, pd.read_csv(BASE / file), rtol=1e-6, atol=1e-5)
    old = pd.read_csv(BASE / "coverage35_inventory.csv").query("potential>0")
    new = tables["inventory"].query("potential>0")
    assert len(new) == 119 and len(set(old.p) | set(new.p)) == 159
    v = tables["visits"]
    assert len(v) == 423 and v.primary.sum() == 139 and v.p.nunique() == 118
    assert not v.duplicated(["obs", "p"]).any()
    assert set(v.obs).isdisjoint(pd.read_csv(BASE / "coverage35_visits.csv").obs)
    assert (v.inside >= v.retained).all()
    toi = tables["toi669"].set_index("planet")
    assert toi.loc["c", "in_window"] == 0 and toi.loc["c", "last_h"] < -31
    assert toi.loc["b", "retained"] == 29 and toi.frames.eq(172).all()
    fit = tables["fits"].query("mode=='linear'")
    assert len(fit) == 139 and abs(fit.gain - 1).max() < 0.015
    joint = tables["joint"].query("mode=='linear'")
    assert len(joint) == 53 and joint.z.max() < 1.4 and sum(joint.n > 1) == 29
    assert joint.expected_z.max() < 3
    pooled = tables["pooled"].query("mode=='linear'")
    assert len(pooled) == 13 and len(tables["ratios"]) == 12
    combined = pd.concat(
        [fit, pd.read_csv(BASE / "coverage35_fits.csv").query("mode=='linear'")],
        ignore_index=True,
    )
    assert combined.p.nunique() == 76
    for row in pooled.itertuples():
        data = combined[combined.p == row.p]
        assert data.obs.nunique() == len(data) == row.n
        depth = np.average(data.depth, weights=data.error**-2)
        err = max((data.error**-2).sum() ** -0.5, data.depth.sem())
        np.testing.assert_allclose([row.depth, row.error], [depth, err], rtol=1e-7)
    assert pooled[pooled.tic == 27848472].geneva.lt(0).all()
    print(
        "Verified phase windows, injections and disjoint ESA and Geneva observations."
    )


if __name__ == "__main__":
    run()
