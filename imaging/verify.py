"""Offline integration checks for the Kepler-1618 imaging run."""

from pathlib import Path

import numpy as np
import pandas as pd


def check(root):
    roman = pd.read_csv(root / "roman_grid.csv")
    assert roman.both.between(0, 1).all()
    assert (roman.both <= roman[["det11", "det02"]].min(axis=1)).all()
    at_one = roman[(roman.arcsec == 1) & (roman.both >= 0.95)]
    np.testing.assert_allclose(at_one.dm.max(), 6.9, atol=0.1)
    visits = pd.read_csv(root / "target_visits.csv")
    assert visits.transit_id.nunique() == len(visits) == 78
    assert visits.source_id.eq(2080067440445173760).all()
    grid = pd.read_csv(root / "profile_injection.csv")
    at_50 = grid[grid.mas == 50].set_index("dm")
    assert at_50.loc[2.5, "fraction"] == 1 and at_50.loc[3, "fraction"] == 0
    joint = pd.read_csv(root / "joint.csv")
    assert (joint.either >= joint[["shape", "motion"]].max(axis=1)).all()
    control = pd.read_csv(root / "kepler_check.csv").set_index("key")
    assert control.loc["known", "depth"] > 5 * control.loc["known", "error"]
    assert (control.error >= control[["gp_error", "cluster_error"]].max(axis=1)).all()
    print("Roman, Gaia and Kepler checks passed.")


if __name__ == "__main__":
    check(Path(__file__).resolve().parents[1] / "data" / "imaging")
