"""Measure the available information in the sector 37 partial TESS image."""

import csv
import io
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from spacecraft_fetch import get
from toi669_inputs import check, raw, shape
from toi707_edges import DEC, RA
from toi707_events import dt, mask, measure
from toi707_inputs import SIGNAL, acquire


def edge():
    raw.mkdir(exist_ok=True)
    get(
        {
            "c37.zip": (
                "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
                {
                    "ra": str(RA),
                    "dec": str(DEC),
                    "x": 13,
                    "y": 13,
                    "units": "px",
                    "sector": 37,
                },
            )
        }
    )
    with zipfile.ZipFile(raw / "c37.zip") as z:
        [file] = [name for name in z.namelist() if name.endswith(".fits")]
        blob = io.BytesIO(z.read(file))
    with fits.open(blob) as f:
        assert (
            f[0].header["CAMERA"] == 4
            and f[0].header["CCD"] == 2
            and f[0].header["SECTOR"] == 37
        )
        h = f[1].header
        assert (
            h["TIMESYS"] == "TDB"
            and h["TIMEREF"] == "SOLARSYSTEM"
            and h["BJDREFI"] == 2457000
        )
        assert abs(h["TIMEDEL"] * 86400 - 600) < 1e-5 and h["TUNIT5"] == "e-/s"
        d = f[1].data
        t = d["TIME"].astype(float)
        inside = (abs(dt(t, SIGNAL)) < 8) & (d["QUALITY"] == 0) & mask(t, "candidate")
        mid = SIGNAL[1] + 34 * SIGNAL[0]
        assert max(abs(t[inside] - mid)) < 8 / 24
        u, v = WCS(f[2].header).all_world2pix([[RA, DEC]], 0)[0]
        col = h["1CRV5P"] + 1 - h["1CRP5P"]
        row = h["2CRV5P"] + 1 - h["2CRP5P"]
        assert 42.4 < col + u < 42.5 and 1495 < row + v < 1496
        flux = d["FLUX"][inside].astype(float)
        sigma = d["FLUX_ERR"][inside].astype(float)
        t = t[inside]
    return u, v, col, row, t, flux, sigma


def model(row):
    with Path(__file__).resolve().with_name("toi707_prf.tsv").open() as fp:
        pins = list(csv.DictReader(fp, delimiter="\t"))
    weights = (row - 1025) / (1536 - 1025)
    kernel = 0
    for n, w in [(1025, 1 - weights), (1536, weights)]:
        [pin] = [r for r in pins if f"prf-4-2-row{n}-col0045.fits" in r["file"]]
        check(pin)
        kernel += w * fits.getdata(raw / pin["file"]).astype(float)
    return kernel


def run():
    u, v, col, row, t, f, s = edge()
    paths = acquire()
    star = np.mean(
        [np.nanmedian(fits.getdata(paths[i])["PDCSAP_FLUX"]) for i in (36, 38)]
    )
    kernel = model(row + v)
    theta = dt(t, SIGNAL)
    z = np.mean(
        [shape(t + off / 1440, SIGNAL) for off in np.arange(-4.75, 5, 0.5)], axis=0
    )
    y, x = np.indices(f.shape[1:])
    records = []
    # Uncertainty in the response beyond the calibration grid is not included.
    for width in [4, 2]:
        good = (x + col >= 45) & (x + col < 45 + width) & (abs(y - v) <= 5)
        assert np.isfinite(f[:, good]).all() and np.min(s[:, good]) > 0
        error = np.nanmedian(s[:, good], axis=0)
        sky = np.stack([np.ones(sum(good.ravel())), x[good] - u, y[good] - v], axis=1)
        for shift in [0, -0.25, 0.25]:
            prf = map_coordinates(
                kernel, [58 + 9 * (y - v), 58 + 9 * (x - u - shift)], order=3
            )
            p = prf[good] * star
            assert min(p) > -1 and p.sum() > 0
            matrix = np.column_stack([p, sky])
            weights = (np.linalg.pinv(matrix / error[:, None]) / error)[0]
            np.testing.assert_allclose(weights @ matrix, [1, 0, 0, 0], atol=1e-8)
            # A unit amplitude is the flux expected from the adjacent sectors.
            # Constant contaminating stars in the wing cancel in the time fit.
            scale = f[:, good] @ weights
            series = 1 + scale - np.median(scale[z == 0])
            uncertainty = np.linalg.norm(s[:, good] * weights, axis=1)
            for order in (1, 2):
                obs, op = measure(theta, series, uncertainty, z, SIGNAL[2], 185, order)
                trials = []
                for depth in (-185, 185):
                    fake = f[:, good] - depth * 1e-6 * np.outer(z, p)
                    trials.append(1e6 * op @ (fake @ weights - scale))
                photon = 1e6 / np.sqrt(600 * np.sum(p) * np.sum(z * z))
                records.append(
                    dict(
                        columns=width,
                        shift_pixel=shift,
                        trend=order,
                        midpoints=len(t),
                        inside=sum(abs(theta) < SIGNAL[2] / 2),
                        reference_rate=star,
                        wing_fraction=p.sum() / star,
                        apparent_scale=np.median(scale),
                        photon_floor_ppm=photon,
                        negative_ppm=trials[0],
                        injected_ppm=trials[1],
                        **obs,
                    )
                )
    return pd.DataFrame(records)


if __name__ == "__main__":
    table = run()
    print(table.iloc[[0, 1, 6]].round(4).to_string(index=False))
    table.to_csv("toi707_wings.csv", index=False, float_format="%.12g")
