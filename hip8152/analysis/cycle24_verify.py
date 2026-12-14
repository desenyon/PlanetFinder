"""Check HARPS catalog joins, trial count, control fits and archived tables."""

from pathlib import Path

import numpy as np
import pandas as pd


def verify():
    base = Path(__file__).resolve().parents[1] / "measurements"
    hosts, tests, controls = [
        pd.read_csv("harps_" + name + ".csv")
        for name in ["hosts", "screen", "controls"]
    ]
    assert len(hosts) == 118 and hosts.arcsec.max() < 6
    assert hosts[hosts.ambiguous].tested.sum() == 0
    assert len(tests) == hosts.tested.sum() == 6 and tests.nights.min() >= 20
    assert tests.tic.is_unique and len(controls) == 12
    assert sum(controls.K_ms > 0) == 9 and (controls.clean_ms > 0).all()
    prior = pd.read_csv(base / "tks_screen.csv")
    count = len(prior) + len(tests)
    assert tests.family.eq(count).all()
    np.testing.assert_allclose(tests.adjusted, np.minimum(1.0, count * tests["tail"]))
    assert tests["tail"].min() > 0.08 and tests.clean_tail.min() > 0.1
    assert not tests.flag.any()
    assert sum((prior["tail"] * count < 0.01) & (prior.leave_min > 0)) == 1
    for key in ["hosts", "screen", "controls"]:
        file = "harps_" + key + ".csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(file), pd.read_csv(base / file), rtol=1e-5, atol=1e-7
        )
    print("Checked unique hosts, controls, cumulative trials and all three tables.")


if __name__ == "__main__":
    verify()
