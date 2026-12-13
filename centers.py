"""Approximate localization of the flux deficit with a translated image of the field."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.ndimage import shift

from expand import R
from pixels import difference
from survey import catalog


def compare(r, cats, suffix=""):
    tic = r.tic
    gaia = pd.read_csv(f"data/{tic}-gaia.csv")
    sky = SkyCoord(gaia.ra, gaia.dec, unit="deg")
    sep = sky[0].separation(sky).arcsec
    i = sep.argsort()[1]
    north, east = np.mgrid[-30:31:2, -30:31:2]
    fx = 3600 * np.cos(sky[0].dec.rad)
    positions = np.vstack(
        [
            gaia.iloc[[0, i]][["ra", "dec"]].values,
            np.c_[
                gaia.ra.iloc[0] + east.ravel() / fx,
                gaia.dec.iloc[0] + north.ravel() / 3600,
            ],
        ]
    )
    curves = []
    for file in sorted(Path("data").glob(f"{tic}-*-tp.fits")):
        sector = int(file.name.split("-")[1])
        img = difference(sector, r.P, r.E, r.hours, tic, cats.get(tic, []))
        if img is None:
            continue
        diff, err, ref, w = img
        xy = w.all_world2pix(positions, 0)
        y, x = np.indices(diff.shape)
        rad = np.hypot(x - xy[0, 0], y - xy[0, 1])
        ok = (rad < 3.65) & np.isfinite(diff + err) & (err > 0)
        psf = np.nan_to_num(ref - np.nanmedian(ref[rad > 3])) * np.clip(3.1 - rad, 0, 1)
        # Score each shifted template with the same pixel weights, fitting a nonnegative amplitude.
        templates = (
            np.stack([shift(psf, (dy, dx), order=1)[ok] for dx, dy in xy - xy[0]])
            / err[ok]
        )
        score = (
            templates
            @ (diff[ok] / err[ok])
            / np.maximum(np.linalg.norm(templates, axis=1), 1e-8)
        )
        curves.append(score)
    scores = np.sum(np.maximum(curves, 0) ** 2, axis=0)
    j = scores[2:].argmax()
    np.savez(
        R / f"{tic}{suffix}_locations.npz",
        east=east,
        north=north,
        scores=scores,
        individual=curves,
    )
    return [
        tic,
        len(curves),
        east.flat[j],
        north.flat[j],
        sep[i],
        gaia.phot_g_mean_mag.iloc[i],
        scores[0],
        scores[1],
        scores[j + 2],
    ]


if __name__ == "__main__":
    cats = catalog()
    a = [
        compare(r, cats)
        for r in pd.read_csv(R / "fits.csv").itertuples()
        if r.tic in (437259912, 306990399, 317597583, 298070500)
    ]
    df = pd.DataFrame(
        a,
        columns=[
            "tic",
            "sectors",
            "east_arcsec",
            "north_arcsec",
            "neighbor_sep",
            "neighbor_G",
            "target_score",
            "neighbor_score",
            "best_score",
        ],
    )
    df.to_csv(R / "centers.csv", index=False)
    print(df.round(2).to_string(index=False))
