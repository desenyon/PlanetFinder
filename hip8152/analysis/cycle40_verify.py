"""Independently check TOI-707 source identity, timing, photometric dilution and sensitivities."""

import numpy as np
import pandas as pd
from astropy.time import Time
from legacy_survey import BASE
from toi707_gaia import TARGET, acquire
from toi707_inputs import CLOCK, LEVEL


def run():
    out = {}
    for label in [
        "gaia_field",
        "gaia_epochs",
        "gaia_velocity",
        "ground",
        "infrared",
        "soar",
        "blends",
    ]:
        file = f"toi707_{label}.csv"
        out[label] = pd.read_csv(file)
        pd.testing.assert_frame_equal(
            out[label], pd.read_csv(BASE / file), atol=1e-5, rtol=1e-7
        )
    gaia = acquire()
    field = out["gaia_field"]
    assert field.iloc[0].source_id == TARGET and field.iloc[0].separation_as < 0.001
    assert field.source_id.is_unique and len(field) == 18
    phot = gaia["phot"]
    host = phot[phot.source_id == TARGET]
    assert len(host) == 80
    p, e, h = CLOCK["candidate"]

    def distance(day):
        return (day - e - p * np.rint((day - e) / p)) * 24

    # Use all raw crossings, including duplicate timestamps and low detector counts.
    jd = Time(2455197.5 + host.g_obs_time.to_numpy(), format="jd", scale="tcb").tdb.jd
    close = np.nanmin(abs(distance(jd - 2457000)))
    assert close > h / 2 + 0.4
    g = out["gaia_epochs"]
    candidate = g[(g.body == "candidate") & (g.source_id == TARGET)].iloc[0]
    assert candidate.usable == 73 and candidate.in_event == 0
    assert g.loc[g.body == "candidate", "margin_24min"].sum() == 0
    d = out["gaia_velocity"]
    assert d.valid.eq(38).all() and d.visits.eq(38).all()
    np.testing.assert_allclose(d.inject_positive, 1, atol=1e-7)
    np.testing.assert_allclose(d.inject_negative, -1, atol=1e-7)
    assert d.query("body=='candidate' and model=='joint'").sigma_ms.item() > 190
    ir = out["infrared"]
    inside = ir[ir.inside > 0]
    np.testing.assert_allclose(inside.injection_ppm, inside.body.map(LEVEL), atol=1e-7)
    np.testing.assert_allclose(inside.negative_ppm, -inside.body.map(LEVEL), atol=1e-7)
    assert (inside.sigma_ppm >= inside.formal_ppm).all()
    n = ir.query("survey=='NEOWISE' and body=='candidate'")
    assert n.inside.tolist() == [9, 9] and n.events.tolist() == [8, 8]
    assert out["ground"].inside.sum() == 0
    curve = out["soar"]
    assert (
        curve.delta_I.is_monotonic_increasing
        and (curve.delta_I < curve.limit_half).all()
    )
    np.testing.assert_allclose(curve.flux_ppm, 1e6 / (1 + 10 ** (0.4 * curve.delta_I)))
    np.testing.assert_allclose(1e6 / (1 + 10 ** (0.4 * curve.limit_full)), 248)
    blends = out["blends"]
    np.testing.assert_allclose(
        blends.fraction_ppm / blends.fraction_ppm.iloc[0],
        10 ** (-0.4 * (blends.Tmag - blends.Tmag.iloc[0])),
    )
    other = blends[blends.tic == 736234566].iloc[0]
    assert 0.75 < other.eclipse_prf < 0.85 and abs(other.host_advantage) < 0.1
    print(
        "Verified TOI-707 independent coverage, signed responses, dilution and contrast."
    )


if __name__ == "__main__":
    run()
