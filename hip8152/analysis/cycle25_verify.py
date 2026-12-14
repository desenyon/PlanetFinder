"""Check template registration, skew response, disjoint subsets and all tables."""

from pathlib import Path

import numpy as np
import pandas as pd
from hires_lines import PIX, X
from scipy.interpolate import CubicSpline
from shape_fetch import inventory
from shape_profiles import C, blue, profile


def verify():
    visits = inventory().query("deckname=='C2'")
    assert visits.night.nunique() == len(visits) == 60
    date = visits.koaid.str[3:11]
    test = date.between("20200606", "20201031") | (date >= "20210620")
    assert sum(test) == 24 and not test.iloc[0]
    ref = blue(visits.iloc[0])
    assert len(ref) == 5
    # Apply controlled spectral distortions before fitting the wavelength
    # shift. Translation alone should leave little apparent asymmetry.
    for spectrum in ref.values():
        z, ok, w = spectrum
        tpl = CubicSpline(PIX[ok], z[ok])
        step = 3 / (C * np.median(np.diff(np.log(w[X]))))
        q = PIX - 0.3
        skew = (tpl(q - step) - tpl(q + step)) / 2
        for strength in (0.0, 0.02, -0.02):
            y = tpl(q) + strength * skew
            a = profile((y, ok, w), spectrum)
            assert a is not None
            np.testing.assert_allclose(a[2], strength, atol=5.0e-4)
    summary = pd.read_csv("lines669_replication.csv").set_index("sample")
    assert (
        summary.loc["initial", "visits"] == 34
        and summary.loc["delayed", "visits"] == 22
    )
    assert summary.loc["delayed", "scale"] < 0 and summary.loc["delayed", "tail"] > 0.9
    assert summary.median_gain.between(0.8, 1.1).all()
    results = pd.read_csv("lines669_activity.csv")
    assert len(results) == 16
    np.testing.assert_allclose(results.adjusted, np.minimum(1.0, 16 * results["tail"]))
    base = Path(__file__).resolve().parents[1] / "measurements"
    tables = list(base.glob("lines669_*.csv"))
    assert len(tables) == 7
    for path in tables:
        pd.testing.assert_frame_equal(
            pd.read_csv(path.name), pd.read_csv(path), rtol=1.0e-5, atol=1.0e-6
        )
    print(
        "Verified 60 disjoint nights, spectral distortions, held-out prediction and seven summaries."
    )


if __name__ == "__main__":
    verify()
