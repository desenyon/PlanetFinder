"""Checks on the archived HIP 8152 snapshot after running the follow-up scripts."""

import subprocess, io
from astropy.io import fits
import numpy as np
import pandas as pd
from independent_flux import gaia, raw, btjd, phase, P, E, H


def check():
    astro = gaia("ast")
    img = gaia("img")
    g = gaia("phot")
    assert set(astro.transit_id) == set(img.transit_id)
    assert len(astro) == 84 and not (astro.blended | astro.multipeak).any()
    hits = g[abs(phase(btjd(g.g_obs_time, "TCB"), P, E)) < H / 2]
    use = img[img.transit_id.isin(hits.transit_id)]
    assert len(use) == 2 and all(len(frames) == 9 for frames in use.af19_samples)
    print(
        "Matched both Gaia visits to 18 detector windows. No blend or multiple-peak flags in 84 astrometric records."
    )
    for k in (
        "koa_kpf",
        "kpfalt",
        "neidnames",
        "ztf",
        "superwasptimeseries",
        "kelttimeseries",
    ):
        assert pd.read_csv(raw / k).empty, k
    assert (raw / "archive").read_text().strip() == "no rows found"
    eso = pd.read_csv(raw / "esoferos")
    assert len(eso) == 30
    feros = sorted(raw.glob("FEROS*.fits.Z"))
    assert len(feros) == 2
    for path in feros:
        data = subprocess.check_output(["gzip", "-dc", str(path)])
        h = fits.getheader(io.BytesIO(data))
        assert h["ESO OBS TARG NAME"].replace(" ", "") == "BD-19302"
        assert (
            abs(h["ESO TEL TARG ALPHA"] - 14450.32) < 0.1
            and abs(h["ESO TEL TARG DELTA"] + 182403.3) < 0.2
        )
        assert 299 < h["EXPTIME"] < 301
    print(
        "Verified two FEROS science exposures by target name and commanded coordinates."
    )
    flux = pd.read_csv("independent_flux.csv").set_index("survey")
    np.testing.assert_allclose(
        flux.loc["Gaia G", ["visits", "hits", "depth_ppm", "error_ppm"]].to_numpy(
            float
        ),
        [66, 2, 787.57, 900.45],
        atol=0.1,
    )
    assert flux.loc["ASAS-3", "events"] == 15 and flux.loc["NEOWISE W1", "events"] == 6
    rv = pd.read_csv("independent_rv.csv").set_index("fit")
    assert rv.loc["ESO + Keck + Gaia", "n"] == 140
    np.testing.assert_allclose(
        rv.loc[["ESO + Keck", "POSTDRS_A + Keck", "POSTDRS_TELL_CORR_A + Keck"], "K"],
        [0.8027, 0.6631, 0.6658],
        atol=0.001,
    )
    u = pd.read_csv("uves.csv")
    assert u.iloc[0].chunks == 47 and abs(u.iloc[0].candidate_only_ms) < 0.1
    np.testing.assert_allclose(u.injection_ms, 100, atol=0.02)
    print(
        "Verified photometry, alternate reductions, velocity fits and UVES shift injection."
    )


def extra_checks():
    images = pd.read_csv("image_checks.csv")
    tests = images[images.case == "total eclipse"].set_index("region")
    assert tests.loc["PHARO 4.47 arcsec", "recovered"] == 966
    assert tests.loc["PHARO 1.00 arcsec", "recovered"] < 50
    assert tests.loc["PHARO 2.00 arcsec", "maxima"] == 3
    assert tests.loc["DR10 i around (-4,-24)", "recovered"] == 1000
    shifts = pd.read_csv("line_test.csv")
    assert shifts.groupby("instrument").exposures.sum().to_dict() == {
        "CHIRON": 7,
        "TRES": 2,
    }
    assert shifts.candidate_ms.abs().max() < 1
    assert shifts.order_scatter_ms.dropna().min() > 60
    print("Matched imaging injection results and independent spectroscopy checks.")


def check_pixels():
    positions = pd.read_csv("positions.csv")
    pair = pd.read_csv("location_trial.csv")
    qlp = pd.read_csv("qlp_check.csv")
    assert len(positions) == 8 and len(pair) == 24
    full = positions.query("clock=='short' and omit==0")
    np.testing.assert_allclose(full.distance, [np.sqrt(37), np.sqrt(17)], atol=0.01)
    assert (positions.distance < positions.r95).all()
    assert (full.as_large_gain / full.simulations > 0.25).all()
    displaced = pair.query("clock=='short' and omit==0 and north==-24")
    assert len(displaced) == 2 and (displaced.offset_as_center <= 10).all()
    assert (qlp[qlp.sector == 0].events == 12).all()
    np.testing.assert_allclose(
        qlp[qlp.sector == 0].depth_ppm, [196.96, 170.49, 204.06], atol=0.1
    )
    print("Verified response calibration tests and three QLP aperture checks.")


if __name__ == "__main__":
    check()
    extra_checks()
    check_pixels()
