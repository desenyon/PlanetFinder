"""Independent checks of permutation normalization, signs and binary geometry."""

from itertools import permutations, product

import numpy as np
import pandas as pd
from density_likelihood import BASE
from moving669_eclipse import SPEED, A
from moving669_orders import FULL, VEL
from moving669_recovery import shifted
from moving669_scan import bank, grid, permute, tracks
from toi669_inputs import E, P


def check_statistic():
    rng = np.random.default_rng(2387)
    cube = rng.normal(size=(2, 6, len(VEL)))
    vel = rng.uniform(-140, 140, size=(4, 6))
    z, sd = permute(cube, vel, np.repeat([0, 1], 3), nperm=7)
    # Directly enumerate both three-night blocks without using the
    # sparse implementation, analytic variance or interpolation indices.
    draws = []
    for x, y in product(permutations(range(3)), permutations(range(3, 6))):
        draws.append(
            sum(
                np.array([np.interp(vel[:, j], VEL, row) for row in cube[:, i]])
                for i, j in enumerate(x + y)
            )
        )
    np.testing.assert_allclose(sd, np.std(draws, axis=0), atol=1e-10)
    np.testing.assert_allclose(
        z[0], (draws[0] - np.mean(draws, axis=0)) / sd, atol=1e-10
    )
    a = rng.normal(size=len(FULL))
    np.testing.assert_allclose(shifted(a, VEL), bank(a), atol=1e-10)
    # For a circular orbit the eclipsed primary moves towards us at P/4.
    v = tracks(E + np.arange(5) * P / 4, np.array([[1, 10, 5]]))
    np.testing.assert_allclose(v, [[5, -5, 5, 15, 5]], atol=1e-9)
    assert len(np.unique(grid(), axis=0)) == 2952


def verify():
    check_statistic()
    tables = {}
    for label in [
        "orders",
        "library",
        "peaks",
        "recovery",
        "bias",
        "limits",
        "positive",
        "eclipse",
        "external",
        "raw",
        "red",
        "stress",
        "rotation",
        "rotating_eclipse",
        "held_orders",
        "holdout",
    ]:
        file = f"moving669_{label}.csv"
        a = tables[label] = pd.read_csv(file)
        b = pd.read_csv(BASE / file)
        if label.endswith("eclipse"):
            # Degenerate geometries can vary across numerical libraries.
            np.testing.assert_allclose(a.total_loss, b.total_loss, atol=0.12)
            cols = list(a.columns[:5]) + (
                ["rotation_kms"] if label.startswith("rotating") else []
            )
            a, b = a[cols], b[cols]
        pd.testing.assert_frame_equal(a, b, rtol=1e-6, atol=1e-5)
    assert tables["peaks"].search_tail.min() == 0.352
    rec = tables["recovery"].groupby(["assumption", "ppm"]).sum(numeric_only=True)
    assert (rec.trials == 192).all()
    assert (
        tables["bias"].tested.sum() == 11808 and tables["bias"].within_nine.sum() == 374
    )
    assert tables["limits"].some_light.sum() == 39
    fit = tables["eclipse"]
    assert len(fit) == 78 and fit.repeat_gap.max() < 0.15
    mass = fit.m1 + fit.m2
    sini = np.sqrt(1 - (fit.b * fit.r1 / (A * mass ** (1 / 3))) ** 2)
    np.testing.assert_allclose(
        fit.K_kms, SPEED * fit.m2 * sini / mass ** (2 / 3), rtol=1e-5
    )
    np.testing.assert_allclose(fit.total_loss, fit.phot_loss + fit.rv_loss, atol=1e-5)
    plausible = fit.query("line_ok and total_loss<=9").sort_values("total_loss")
    assert (
        plausible.regime.tolist() == ["expanded"] * 2
        and plausible.template.eq("gj581_harps").all()
    )
    assert plausible.offset_kms.tolist() == [0, 2.5]
    raw = tables["raw"]
    assert raw.ok.all() and raw.koaid.nunique() == len(raw) == 60
    assert raw.fallback.sum() == 3 and raw.correlation.min() > 0.73
    red = tables["red"]
    assert len(red) == 12 and red.gain.between(0.96, 0.99).all()
    assert red.model_difference.min() > 9
    reference = red.query("sample=='all' and rotation_kms==2").sort_values("offset_kms")
    np.testing.assert_allclose(reference.model_ppm, plausible.ppm, atol=1.0)
    trial = tables["stress"]
    assert len(trial.query("test=='floor'")) == 39 and len(trial) == 177
    same = trial.query(
        "test=='stress' and pixels==7 and template=='gj581_harps' and rotation_kms==2"
    ).sort_values("offset_kms")
    for col in ["gain", "light_ppm", "error_ppm", "model_difference"]:
        np.testing.assert_allclose(same[col], reference[col], atol=1e-4)
    floor = trial.query("test=='floor'")
    assert (floor.model_difference > 3).sum() == 17
    rot = tables["rotation"]
    assert len(rot) == 24 and rot.overlap.sum() == 5
    assert (rot.overlap == (rot.low_difference <= 3)).all()
    assert rot.loc[rot.overlap, "template"].eq("GJ887").all()
    alt = tables["rotating_eclipse"]
    assert len(alt) == 10 and alt.line_ok.all() and alt.repeat_gap.max() < 0.15
    np.testing.assert_allclose(alt.ppm, alt.red_upper_ppm, rtol=1e-5)
    assert (alt.ppm < alt.blue_upper_ppm).all()
    assert len(alt.query("regime=='expanded' and total_loss<=9")) == 4
    assert len(alt.query("regime=='nominal' and total_loss<=9")) == 1
    common = tables["held_orders"].query("common")
    assert len(common) == 168 and common.groupby("koaid").mid.nunique().eq(3).all()
    held = tables["holdout"]
    assert len(held) == 112 and held.nights.eq(56).all() and held.gain.min() > 0.98
    assert len(held.query("order=='all' and level=='fit'")) == 8
    assert held.query("order=='all'").model_difference.max() < 3
    print(
        "Cycle 32 permutation, Doppler, eclipse, detector and injection checks passed."
    )


if __name__ == "__main__":
    verify()
