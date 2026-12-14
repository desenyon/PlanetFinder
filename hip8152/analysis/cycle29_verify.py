"""Check units, clocks, source acceptance and reproducibility."""

from pathlib import Path

import numpy as np
import pandas as pd
from extra669_inputs import manifest
from extra669_ir import width
from extra669_spectra import predicted

BASE = Path(__file__).resolve().parents[1] / "measurements"


def verify():
    def compare(key):
        path = f"extra669_{key}.csv"
        d = pd.read_csv(path)
        pd.testing.assert_frame_equal(
            d, pd.read_csv(BASE / path), atol=0.005, rtol=1e-7
        )
        return d

    a = compare("spectra")
    night = compare("nights")
    test = compare("models")
    wise = compare("wise")
    images = compare("images")
    limits = compare("contrast")
    assert len(manifest()) == len({r["file"] for r in manifest()}) == 30
    assert len(a) == a.id.nunique() == 22
    assert a[a.usable].groupby("site").size().to_dict() == {
        "ctio": 6,
        "cpt": 9,
        "flwo": 1,
    }
    assert (a[a.usable].cc > a[a.usable].cc_far).all()
    assert (a[a.usable].aligned == a[a.usable].n_orders).all()
    np.testing.assert_allclose(
        predicted(a.btjd.to_numpy()), a[["b_ms", "c_ms"]].values.T, atol=0.00001
    )
    primary = night.query("band=='primary'")
    assert len(primary) == 6 and max(abs(primary.gain - 1)) < 0.06
    for row in test.itertuples():
        visits = night[(night.band == row.band) & (night.site == row.site)]
        assert len(visits) == row.nights
        X = np.ones((len(visits), 1)) / visits.sigma_ms.values[:, None]

        def chi(y, visits=visits, X=X):
            u = y.to_numpy() / visits.sigma_ms.values
            return np.linalg.norm(u - X @ np.linalg.lstsq(X, u, rcond=None)[0]) ** 2

        np.testing.assert_allclose(
            [row.chi2_b, row.chi2_bc, row.expected_sigma**2],
            [
                chi(visits.relative_ms - visits.b_ms),
                chi(visits.relative_ms - visits.b_ms - visits.c_ms),
                chi(visits.c_ms),
            ],
            rtol=2e-6,
        )
    assert wise.loc[wise.events == 0, "depth_ppm"].isna().all()
    assert (abs(wise.loc[wise.events > 0, "injected_ppm"] - 484) < 0.2).all()
    assert len(images) == 3 and (images.equal_peak_pixels == 1).all()
    np.testing.assert_allclose(
        width(np.exp(-np.log(2) * (np.arange(-10, 11) / 3) ** 2)), 6
    )
    for label, eclipse in [("full", 1.0), ("half", 0.5), ("tenth", 0.1)]:
        predicted_flux = (
            1e6 * eclipse / (1 + 10 ** (0.4 * (limits.dmag + limits[label + "_color"])))
        )
        np.testing.assert_allclose(predicted_flux, 484, atol=1e-4)
    print(
        "Cycle 29 registration, velocity fits, photometry and contrast checks passed."
    )


if __name__ == "__main__":
    verify()
