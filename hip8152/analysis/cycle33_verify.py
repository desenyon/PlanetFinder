"""Verify data provenance, orbit fits, calibration, positions and saved measurements."""

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.time import Time
from density_likelihood import BASE
from gaia669 import read
from gaia669_epoch_inputs import HOST, NEAR
from gaia669_orbit import observations
from toi669_inputs import CLOCK


def verify():
    tables = {}
    for tag in ["orbit", "calcium", "xp", "blends"]:
        name = f"gaia669_{tag}.csv"
        d = tables[tag] = pd.read_csv(name)
        pd.testing.assert_frame_equal(d, pd.read_csv(BASE / name), rtol=1e-6, atol=1e-5)
    ref, _, _, _, ok = observations()
    assert ok.sum() == 26
    # Rebuild the published Gaia velocity fit without the Keck design code.
    t = (
        Time(2455197.5, ref.obs_time_rv.to_numpy(), format="jd", scale="tcb").tdb.jd
        - 2457000
    )
    theta = [(t - e) * 2 * np.pi / p for p, e, _ in CLOCK.values()]
    x = np.column_stack(
        [
            np.ones(len(t)),
            t - t.mean(),
            -np.sin(theta[0]),
            np.cos(theta[0]),
            -np.sin(theta[1]),
        ]
    )
    weight = (ref.radial_velocity_error.to_numpy(dtype=float) * 1000) ** -2
    cov = np.linalg.inv((x.T * weight) @ x)
    fit = cov @ (x.T * weight) @ (ref.radial_velocity.to_numpy(dtype=float) * 1000)
    v = tables["orbit"]
    term = v.query("sample=='all' and method=='catalog' and clock=='c'").iloc[0]
    np.testing.assert_allclose(
        [fit[-1], cov[-1, -1] ** 0.5], [term.amplitude_ms, term.error_ms], rtol=1e-6
    )
    original = pd.read_csv(BASE / "gaia669_velocity.csv").iloc[0]
    np.testing.assert_allclose(fit[-1], original.Kc_ms, atol=0.001)
    assert v.gain.between(0.999, 1.001).all() and abs(v.leakage).max() < 0.001
    assert v.error_ms.min() > 200 and v.groups.eq(21).all()
    ca = tables["calcium"]
    assert len(ca) == 10 and (ca.optimistic_ppm < ca.error_ppm).all()
    np.testing.assert_allclose(ca.gain, 1.0, atol=1e-6)
    xp = tables["xp"].query("clock=='c'")
    assert xp.events.eq(1).all() and xp.gain.between(0.98, 1.02).all()
    assert xp.query("selection=='strict'").hits.eq(1).all()
    assert xp.query("selection=='include_prefilter'").hits.eq(2).all()
    d = read("Astrometry").set_index("source_id")

    def pos(idx):
        return SkyCoord(d.loc[idx, "ra"], d.loc[idx, "dec"], unit="deg")

    blends = tables["blends"]
    assert len(blends) == 12 and blends.gain.between(0.95, 1.01).all()
    for n in NEAR:
        sep = pos(HOST).separation(pos(n)).arcsec
        rows = blends[blends.source_id == n]
        np.testing.assert_allclose(
            rows.query("motion=='common'").sep_as, sep, atol=1e-5
        )
        assert rows.quality.eq(21).all() and rows.spurious.eq(16).all()
    print(
        "Cycle 33 independent Gaia velocity, sensitivity, XP coverage and Keck coordinates passed."
    )


if __name__ == "__main__":
    verify()
