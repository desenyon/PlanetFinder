"""Check cohort, a direct regression, injection, controls and trial correction."""

from pathlib import Path

import numpy as np
import pandas as pd
from survey_inputs import match, near
from survey_test import test


def verify():
    hosts, candidates, controls = match()
    assert (len(hosts), hosts.unique_rv.sum(), hosts.signals.sum()) == (86, 8893, 209)
    assert near(4, [2]) and near(12, [4]) and not near(9.529, [3.945])
    assert (len(candidates), len(controls)) == (56, 92)
    survey = pd.read_csv("tks_screen.csv")
    assert survey[survey.flag].tic.tolist() == [124573851]
    np.testing.assert_allclose(
        survey.adjusted, np.minimum(1, survey["tail"] * len(survey))
    )
    # Direct fits to synthetic velocities with an offset, drift, b and c.
    info, d, known = next(row for row in candidates if row[0]["toi"] == 669)
    assert len(known) == 1 and len(d) == 62 and d.night.nunique() == 61
    t = d.t.to_numpy()
    signal = -np.sin((t - info["epoch"]) * 2 * np.pi / info["period"])
    b = 2 * np.pi * t / known[0]
    x = np.column_stack([np.ones(len(t)), t - t.mean(), np.sin(b), np.cos(b), signal])
    for amplitude in [-3.0, 2.71]:
        y = x @ np.array([22, 0.002, -1, 4, amplitude])
        est = test(info, d.assign(RVel=y), known, draws=200)
        np.testing.assert_allclose(est["K_ms"], amplitude, atol=1.0e-8)
    ctrl = pd.read_csv("tks_controls.csv")
    assert (ctrl[ctrl.toi == 266].K_ms > 2).all() and (ctrl.K_ms > 0).sum() == 86
    assert ctrl[ctrl.toi == 669].K_ms.min() > 3.0
    print("Unweighted diagnostic", np.linalg.lstsq(x, d.RVel, rcond=None)[0][-1])
    base = Path(__file__).resolve().parents[1] / "measurements"
    for table in ["hosts", "screen", "controls"]:
        f = "tks_" + table + ".csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(f), pd.read_csv(base / f), rtol=1.0e-6, atol=1.0e-8
        )
    print(
        "Verified positions, uniqueness, selection, signed response, controls and saved tables."
    )


if __name__ == "__main__":
    verify()
