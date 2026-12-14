"""Check the direct data links, sign and phase conventions, and the replay."""

from pathlib import Path

import numpy as np
import pandas as pd
from survey_inputs import match
from toi669_inputs import CLOCK, E, P, shape
from toi669_rv import curves, data, models


def verify():
    _, candidates, _ = match()
    info = next(v[0] for v in candidates if v[0]["toi"] == 669)
    assert abs(P - info["period"]) < 1.0e-9 and abs(E - info["epoch"]) < 1.0e-7
    at = E + P * np.arange(5) / 4
    np.testing.assert_allclose(shape(at, CLOCK["c"]), [1, 0, 0, 0, 1])
    d = data()
    x, z, cosine = curves(d)
    np.testing.assert_allclose(
        z, -np.sin(2 * np.pi * (d.t - info["epoch"]) / info["period"]), atol=2.0e-6
    )
    # Recover both sign and phase including a deliberate time offset.
    offset = 0.18
    fake = x @ np.array([3, 0.4, 4.26, 0]) - 2.8 * np.sin(
        2 * np.pi * (d.t - E - offset) / P
    )
    trial = models(d.assign(RVel=fake)).iloc[0]
    np.testing.assert_allclose(trial.shift_days, offset, atol=1.0e-8)
    # Uneven sampling couples the two quadratures. The restricted model
    # absorbs part of the injected cosine into K after removing the baseline.
    weight = 1 / np.sqrt(d.e_RVel.to_numpy() ** 2 + 4)
    q = np.linalg.qr(x * weight[:, None])[0]
    residual = weight * z - q @ (q.T @ (weight * z))
    leakage = residual @ (weight * cosine) / (residual @ residual)
    phase = 2 * np.pi * offset / P
    expected = 2.8 * (np.cos(phase) + leakage * np.sin(phase))
    np.testing.assert_allclose(trial.K_ms, expected, atol=1.0e-8)
    np.testing.assert_allclose(trial.cosine_ms, 2.8 * np.sin(phase), atol=1.0e-8)

    def result(key):
        return pd.read_csv("toi669_" + key + ".csv")

    ts = result("transits")
    a = ts[(ts["sample"] == "isolated") & (ts.label == "c")]
    assert a.events.eq(7).all() and (a.depth / a.scaled_error > 5).all()
    assert (ts[ts["sample"].str.startswith("isolated_S")].depth > 0).all()
    px = result("pixels")
    # The constant-background model fails on the full sample. Retain and
    # verify that failure instead of treating the new model as prespecified.
    bad = (px["sample"] == "c") & (px.background == "constant")
    assert set(px.loc[bad & (px.target_advantage < 0), "tic"]) == {124573850, 124573852}
    assert px.loc[bad & (px.tic == 124573851), "injected_choice"].item() == 124573852
    assert px.loc[~bad & (px.tic != 124573851), "target_advantage"].min() > 0
    local = px[~bad & (px.sep_arcsec < 60)]
    assert (local.injected_choice == local.tic).all()
    for mode, winner in [("constant", 124573852), ("columns", 124573851)]:
        img = result("local_" + mode).set_index("epoch")
        assert img.loc[151, "right_columns_min_z"] > 5
        assert img.loc[151, "preferred"] == winner
        assert img.loc[0, "preferred"] == 124573850
    assert result("lco").nearest_hours.min() > CLOCK["c"][2] / 2
    np.testing.assert_allclose(result("ground").injected_change_ppm, 550, atol=0.01)
    np.testing.assert_allclose(result("rotation").injected_change_ppm, 2000, atol=0.01)
    assert result("pairs").gain.between(0.95, 1.05).all()
    assert result("velocity").K_ms.between(2.4, 3.2).all()
    assert result("prediction").positive_seasons.eq(4).all()
    assert abs(result("blind").peak_days.iloc[0] - P) < 0.01
    base = Path(__file__).resolve().parents[1] / "measurements"
    tables = list(base.glob("toi669_*.csv"))
    assert len(tables) == 15
    for file in tables:
        pd.testing.assert_frame_equal(
            pd.read_csv(file.name), pd.read_csv(file), rtol=1.0e-5, atol=2.0e-6
        )
    print(
        "Verified ephemeris, injected phase, isolated transits, pixel controls and 15 summaries."
    )


if __name__ == "__main__":
    verify()
