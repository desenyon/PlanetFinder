"""Replay checks for Gaia transit astrometry and calibrated spectral response."""

from pathlib import Path

import numpy as np
import pandas as pd
from centroid_shift import fit, predict, visits
from independent_flux import gaia, raw


def verify():
    base = Path(__file__).resolve().parents[1] / "measurements"
    tables = {}
    for key in ["visits", "test", "shift", "xp", "injection", "rvs"]:
        file = "centroid_" + key + ".csv"
        tables[key] = pd.read_csv(file)
        pd.testing.assert_frame_equal(
            tables[key], pd.read_csv(base / file), rtol=2e-5, atol=1e-7
        )
    d = fit(visits())
    assert not set(d.loc[d.hit, "group"]) & set(d.loc[~d.test, "group"])
    directions = np.vstack([np.zeros(2), np.eye(2), -np.eye(2)])
    ideal, model = predict(d, directions)
    np.testing.assert_allclose(model, ideal, atol=1e-12, rtol=0.02)
    assert (tables["test"].pair_uas < tables["test"].cutoff_uas).all()
    g = tables["injection"]
    assert (
        len(g) == 12
        and max(abs(g.recovered - 1)) < 0.002
        and max(g.max_leakage) < 0.0002
    )
    assert (tables["rvs"].new_visits == 0).all()
    xp = tables["xp"]
    assert (xp.usable == (xp.epoch == -107)).all() and (
        xp.usable == xp.deficit_ppm.notna()
    ).all()
    q = gaia("xpq")
    ids = {
        int(s)
        for c in q
        if c.endswith("_sources")
        for a in q[c]
        if a is not None
        for s in a
    }
    assert len(q) == 49 and len(ids) == 22
    for name in ["all_source_astrometry", "all_source_photometry"]:
        if (raw / name).exists():
            assert set(pd.read_csv(raw / name).source_id) == ids
        else:
            print("Optional TAP check skipped:", name)
    print("Cycle 8 checks passed")


if __name__ == "__main__":
    verify()
