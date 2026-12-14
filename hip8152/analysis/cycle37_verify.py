"""Check independent visit counts, velocity sign and control recovery."""

import numpy as np
import pandas as pd
from coverage35_inputs import BASE, eclipse_windows
from spectroscopy37 import prepare
from spectroscopy37_inputs import inputs
from survey_test import test


def run():
    tables = {}
    for name in ["inventory", "coverage", "screen", "controls", "activity"]:
        file = "spec37_" + name + ".csv"
        d = tables[name] = pd.read_csv(file)
        pd.testing.assert_frame_equal(d, pd.read_csv(BASE / file), rtol=1e-6, atol=1e-5)
    counts = tables["inventory"].set_index("tic")
    assert len(counts) == 110 and counts.predictions.sum() == 136
    assert (
        counts.loc[164767175, "previous"] == 26 and counts.loc[124573851, "cone"] == 0
    )
    assert (
        counts.standard.sum() == 4323
        and counts.time_cut.sum() == 10
        and counts.previous.sum() == 728
    )
    screen = tables["screen"]
    assert not screen.flag.any()
    primary = screen[screen["sample"] == "primary"]
    assert primary.tic.nunique() == 14 and primary.period.nunique() == 16
    assert primary.groupby(["tic", "period"]).equal_nights.nunique().eq(2).all()
    assert (
        primary.nights.min() >= 20
        and not primary.tic.isin([164767175, 124573851]).any()
    )
    assert primary["tail"].min() > 0.018
    np.testing.assert_allclose(screen.adjusted, np.minimum(1, 142 * screen["tail"]))
    ctl = tables["controls"]
    assert len(ctl) == 12 and sum(ctl["tail"] < 0.01) == 8
    # Recreate the most precise prediction and test both signs on an independent
    # synthetic velocity vector with per-mode offsets and nonuniform errors.
    trials, x, ns, pl, data = inputs()
    assert data.file_rootname.is_unique and data.sep.max() < 6
    hip = data[data.tic == 166527623]
    assert hip.ccf_fwhm.max() > 1e6
    tic = 100990000
    s = trials[trials.tic == tic].iloc[0]
    d = prepare(data[data.tic == tic], list(eclipse_windows(x, pl, tic)))
    assert d.night.nunique() == 82 and d.t.is_monotonic_increasing
    known = ns.loc[ns.tic == tic, "pl_orbper"].dropna().tolist()
    info = {"tic": tic, "epoch": s.t0, "period": s.period}
    for sign in [-1, 1]:
        toy = d.copy()
        toy["RVel"] = (
            np.where(toy.Inst.str.contains("18"), 1000.0, -10.0)
            - sign * 2.1 * np.sin(2 * np.pi * (d.t - s.t0) / s.period)
            + 0.03 * (d.t - d.t.mean())
        )
        for equal in [False, True]:
            fitted = test(info, toy, known, draws=100, equal_nights=equal)
            np.testing.assert_allclose(fitted["K_ms"], sign * 2.1, atol=1e-7)
    print(
        "Verified exposure identity, duplicate exclusions, paired weighting, signed injections and controls."
    )


if __name__ == "__main__":
    run()
