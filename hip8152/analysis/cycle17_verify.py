"""Regression, independent wavelength and sign checks for the single RAVE visit."""

from pathlib import Path

import numpy as np
import pandas as pd
from independent_flux import H

from rave_lines import C, air, measure, observed, reference
from rave_velocity import identity, result


def verify():
    r, versions = identity()
    assert r["Obs.date"] == "2007-08-13" and len(versions) == 3
    v = result()
    assert v["stars"] == 55 and v["gaia4_visits"] == 20
    assert v["sun_projection_kms"] < 0.02 and abs(v["adjusted_kms"]) < v["scale_kms"]
    assert abs(v["phase_hr"]) > H / 2 + v["span_s"] / 7200 + 3 * v["sigma_min"] / 60
    assert 8497.9 < air(8500.36) < 8498.2
    w, _y, e = observed()
    ref = reference("all")
    assert len(w) == 592 and np.min(e) > 0
    for speed in [-150, 120]:
        fake = 0.90 * ref(w) + 0.10 * ref(w / (1 + speed / C))
        peak, score, ratio = measure(w, fake, e, ref, diagnostic=True)
        assert peak == speed and score > 5 and 0.08 < ratio < 0.13
    d = pd.read_csv("rave_lines.csv")
    assert d["tail"].min() > 0.5 and (d.peak_score < d.cut99).all()
    a = pd.read_csv("rave_recovery.csv")
    assert (a.loc[a.fraction <= 0.01, "prefit_successes"] == 0).all()
    assert a.loc[a.fraction == 0.2, "prefit_successes"].tolist() == [10, 9, 10]
    assert (a.loc[a.fraction == 0.3, "prefit_successes"] == 10).all()
    base = Path(__file__).resolve().parents[1] / "measurements"
    for name in ["rave_velocity.csv", "rave_lines.csv", "rave_recovery.csv"]:
        pd.testing.assert_frame_equal(
            pd.read_csv(name), pd.read_csv(base / name), rtol=1e-5, atol=1e-5
        )
    print(
        "Verified RAVE visit, field velocity, time, wavelength scale, synthetic secondary spectra and summary tables."
    )


if __name__ == "__main__":
    verify()
