"""Verify ESO candidate generation, distinct hosts, real controls and independent follow-up."""

import numpy as np
import pandas as pd
from coverage35_inputs import BASE
from spectroscopy38_followup import table


def run():
    tables = {}
    for name in [
        "predictions",
        "inventory",
        "coverage",
        "screen",
        "controls",
        "activity",
        "external",
        "physical",
        "astep",
        "toi707",
    ]:
        file = "spec38_" + name + ".csv"
        d = tables[name] = pd.read_csv(file)
        pd.testing.assert_frame_equal(d, pd.read_csv(BASE / file), rtol=1e-6, atol=1e-5)
    astep = tables["astep"]
    assert astep.loc[astep.body == "b", "inside"].sum() == 1031
    assert astep.loc[astep.body == "prediction", "nearest_h"].min() > 214
    fit = tables["toi707"]
    assert (
        len(fit) == 6 and fit.nights.eq(27).all() and fit.K_ms.between(0.9, 1.2).all()
    )
    g = tables["inventory"]
    assert len(g) == 128 and g.predictions.sum() == 170 and g.standard.sum() == 6256
    assert g.previous.sum() == 0 and set(g.tic).isdisjoint(
        pd.read_csv(BASE / "spec37_inventory.csv").tic
    )
    assert g.time_cut.sum() == 25 and g.qc_pass.sum() == 5526
    screen = tables["screen"]
    primary = screen[screen["sample"] == "primary"]
    assert primary.tic.nunique() == 60 and primary.period.nunique() == 76
    assert primary.groupby(["tic", "period"]).equal_nights.nunique().eq(2).all()
    np.testing.assert_allclose(screen.adjusted, np.minimum(1, 312 * screen["tail"]))
    assert set(screen[screen.flag].tic) == {260128333}
    eb = tables["predictions"].query("tic==260128333").iloc[0]
    assert abs(eb.period / 14.6085574 - 1) < 2e-6 and eb.depth > 0.05
    assert primary[primary.tic == 260128333].K_ms.min() > 7000
    controls = tables["controls"]
    assert (
        len(controls) == 58
        and sum(controls["tail"] < 0.01) == 36
        and sum(controls.K_ms > 0) == 54
    )
    v = table()
    assert v.Inst.value_counts().to_dict() == {"HIRES": 14, "iSHELL": 22, "PFS": 14}
    assert 2458591 < v.BJD.min() < 2458592 and 2459331 < v.BJD.max() < 2459332
    trials = tables["external"].query("body=='prediction' and omit=='none'")
    assert (
        len(trials) == 3 and (trials.visits == 46).all() and (trials.nights == 45).all()
    )
    assert (abs(trials.K_ms) < trials.cluster_ms).all()
    p = tables["physical"].iloc[0]
    assert p.density_cgs > 80 and p.circular_h < p.template_h
    print(
        "Verified independent ESO selection, known binary, control recovery, Table 15 and geometry."
    )


if __name__ == "__main__":
    run()
