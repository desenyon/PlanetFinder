"""Verify the fixed Keck geometry and the Gaia and independent coverage summaries."""

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from gaia669_images import selected
from nirc2_gaia import BASE, PM, align, change, prediction, raw


def verify():
    for file in [
        "nirc2_gaia",
        "extra669_sampling",
        "extra669_surveys",
        "extra669_historical",
    ]:
        path = file + ".csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(path), pd.read_csv(BASE / path), atol=1.0e-5, rtol=1.0e-6
        )
    ref, epoch = prediction()
    # Independently check FITS axis order, handedness and scale on the sphere.
    wcs = WCS(fits.getheader(raw / "N2.20190609.22609.fits"), naxis=2)
    x, y = wcs.wcs.crpix - 1
    a = wcs.pixel_to_world(x, y)
    b = wcs.pixel_to_world(
        x + 34 * np.cos(np.deg2rad(109.5)), y + 34 * np.sin(np.deg2rad(109.5))
    )
    np.testing.assert_allclose(
        ref, [v.mas for v in a.spherical_offsets_to(b)], atol=0.5
    )
    t = Time(epoch.tcb.jd + np.array([0, -365.25]), format="jd", scale="tcb")
    np.testing.assert_allclose(change(t, epoch), np.array([PM * 0, PM]), atol=0.15)
    d, _ = selected()
    aligned = align(d, ref, np.zeros((len(d), 2)))
    np.testing.assert_allclose(np.stack(aligned["T"]), np.stack(d["T"]), atol=1e-10)
    q = pd.read_csv("nirc2_gaia.csv")
    assert (q.score < q.cutoff).all() and (q.recovered_6000 == 9).all()
    assert (q.score_484 < q.score_968).all()
    s = pd.read_csv("extra669_sampling.csv").set_index("label")
    assert s.loc["c", "overlap_visits"] == 0 and s.loc["b", "in_visits"] == 8
    assert s.loc["d", "in_planes"] == 9
    print(
        "Cycle 31 sky coordinates, proper motion, Gaia simulations and survey coverage passed."
    )


if __name__ == "__main__":
    verify()
