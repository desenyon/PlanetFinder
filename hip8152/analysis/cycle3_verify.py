"""Regression and synthetic checks for the third HIP 8152 cycle."""

from pathlib import Path

import numpy as np
import pandas as pd

from epoch_overlap import max_overlap
from rv import fit
from stellar import clocks


def verify():
    # Include an overlap across the phase wrap.
    assert max_overlap(np.array([0.03, 1.96, 4.8]), 2.0, 2.4) == 2
    # Check that a pair of simultaneous nuisance trends cannot change the
    # estimated Doppler sign or amplitude in an exact synthetic data set.
    rng = np.random.default_rng(8152)
    t = rng.uniform(1400, 2600, 80)
    wave = dict(clocks(t))
    z = rng.standard_normal((len(t), 2))
    y = 2 * wave["b"][:, 0] + 3 * wave["c"][:, 0] + 0.85 * wave["d"][:, 0] + z @ [4, -2]
    sample = pd.DataFrame(
        {"BJD": t + 2457000, "RVel": y, "e_RVel": 1.0, "Inst": "test"}
    )
    b, *_ = fit(sample, covariate=z, output=False)
    np.testing.assert_allclose(b[-3:], [2, 3, 0.85], atol=1e-7)
    reference = Path(__file__).resolve().parents[1] / "measurements"
    for name in [
        "patrol_flux",
        "stellar_clocks",
        "velocity_controls",
        "velocity_aliases",
        "epoch_overlap",
    ]:
        file = name + ".csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(file), pd.read_csv(reference / file), atol=1e-5, rtol=1e-4
        )
    d = pd.read_csv("velocity_controls.csv")
    original = pd.read_csv(reference / "spectral_fits.csv").set_index("sample")
    template = d.query("reduction=='template' and model=='baseline'").iloc[0]
    np.testing.assert_allclose(template.K, original.at["primary+HIRES", "K"], atol=1e-5)
    assert d.query("model=='activity'").n.eq(119).all()
    assert d.query("model=='activity_impute'").n.eq(120).all()
    print("Cycle 3 checks passed")


if __name__ == "__main__":
    verify()
