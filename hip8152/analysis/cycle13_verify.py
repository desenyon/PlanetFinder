"""Check epoch identity, timing, synthetic signal response and saved summaries."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time
from independent_flux import E, H, P

from legacy_epochs import clock, fit, read, shape
from spacecraft import checks


def verify():
    checks()
    hp, ty = read(False), read(True)
    assert (len(hp), len(ty)) == (108, 164)
    assert abs(hp[0].iloc[0] - ty[0].iloc[0]) * 86400 < 30
    assert Time(hp[0].iloc[0] + 2457000, format="jd").isot.startswith("1990")
    assert min(np.linalg.eigvalsh(clock())) > 0
    n = np.rint((hp[0] - E) / P)
    assert sum((hp[3] == 0) & (abs(hp[0] - E - n * P) * 48 < H)) == 1
    s = shape(np.array([-5.0, 0.0, 1.0, 5.0]))
    np.testing.assert_allclose(fit(19 + 187 * s, np.arange(1, 5), s)[0], 187)
    assert np.isnan(fit(np.arange(4), np.ones(4), np.zeros(4))[0])
    base = Path(__file__).resolve().parents[1] / "measurements"
    for f in ["legacy_epochs.csv", "galex_epochs.csv", "image_epochs.csv"]:
        pd.testing.assert_frame_equal(
            pd.read_csv(f), pd.read_csv(base / f), rtol=1e-6, atol=1e-6
        )
    d = pd.read_csv("legacy_epochs.csv")
    assert d.quality.tolist() == [89, 103, 117, 124]
    assert d.error_ppm.min() > 19000 and not d.dimmer.any()
    np.testing.assert_allclose(d.injected_ppm, 187, atol=0.03)
    g = pd.read_csv("galex_epochs.csv")
    assert g.visit.nunique() == 3 and g.exposure_s.min() > 60 and not g.possible.any()
    v = pd.read_csv("image_epochs.csv")
    assert set(v.loc[v.possible_starts > 0, "collection"]) == {
        "neowiser",
        "spherex_dr1",
    }
    print("Verified Hipparcos, Tycho, GALEX, spacecraft coverage and saved results.")


if __name__ == "__main__":
    verify()
