"""Check the SPHEREx inventory, grouped baselines and actual pixel injections."""

from pathlib import Path

import numpy as np
import pandas as pd
from independent_flux import H
from spherex_fetch import catalog, selected
from spherex_test import match


def verify():
    root = Path(__file__).resolve().parents[1] / "measurements"
    for name in ["windows", "matched", "sensitivity"]:
        path = f"spherex_{name}.csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(path), pd.read_csv(root / path), rtol=1e-5, atol=1e-7
        )
    d = catalog()
    hits = d[d.hit]
    assert len(d) == 413 and d.obs_id.nunique() == 212 and len(selected(d)) == 218
    assert (
        not hits.other.any()
        and hits.epoch.nunique() == 2
        and hits.obs_id.nunique() == 6
    )
    assert min(abs(abs(d.dt) - H / 2)) > 0.20
    a = pd.read_csv("spherex_windows.csv")
    assert len(a) == 9 and sum(a.clean) == 2 and sum(a.overflow) == 7
    assert a[a.clean].epoch.nunique() == 1 and (a[a.clean].band == 6).all()
    m = pd.read_csv("spherex_matched.csv")
    assert m.bracketed.all() and (m.dates >= 3).all()
    # For fixed normalization the PSF injection must remove 187 ppm of the observed flux.
    np.testing.assert_allclose(m.psf_inj_ppm, 187 * (1 - m.psf_ppm / 1e6), rtol=1e-7)
    np.testing.assert_allclose(m.ap_inj_ppm, 187, rtol=0.03)
    # Same-day and different-detector samples are never controls.
    row = next(
        a[a.clean]
        .assign(formal_ppm=1.0, psf=1.0, ap=1.0, sim_psf=1.0, sim_ap=1.0)
        .itertuples()
    )
    c = pd.DataFrame(
        {
            "band": [6, 6, 6, 6, 3],
            "date": [row.date, 1, 2, 3, 4],
            "wave_um": row.wave_um + np.array([0, -0.01, 0.01, 0.02, 0]),
            "psf": [200, 1.0, 1.0, 1.0, 200],
            "ap": [200, 1.0, 1.0, 1.0, 200],
        }
    )
    assert match(row, c)["matched"] == 3 and match(row, c)["bracketed"]
    assert not match(row, c.drop(1))["bracketed"]
    assert not match(row, c.assign(wave_um=row.wave_um + 0.01))["bracketed"]
    print("Cycle 9 checks passed")


if __name__ == "__main__":
    verify()
