"""Fit spatially distinct eclipses in TESS difference images."""

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from independent_flux import raw
from pixel import frames, score
from prf import register

from neighbor_test import offsets, stars


def events(d):
    rows = []
    for f in frames("hip"):
        sector, t = f[:2]
        pos = offsets(d, Time(np.median(t) + 2457000, format="jd", scale="tdb").jyear)
        shifts = np.array([(x, y) for x in [0, -2, 2] for y in [0, -2, 2]])
        amp, allpsf = register(f, (pos[None, :, :] + shifts[:, None, :]).reshape(-1, 2))
        psf = allpsf[:4]
        with fits.open(raw / f"hip_s{sector:04}_tp.fits") as h:
            aperture = (h[2].data.ravel() & 2) > 0
            crowd = h[1].header["CROWDSAP"]
        capture = psf[:, aperture].sum(axis=1)
        assert min(capture) > 0
        # A ppm in the extracted aperture. Fit sky separately in each event.
        per_ppm = amp * capture[0] * crowd / 1e6
        X = np.column_stack([psf.T / capture, np.ones(len(aperture))]) * per_ppm
        for _, n, image, noise, *_ in score(f, "short"):
            sig = noise.ravel()
            assert np.min(sig) > 0
            W = X / sig[:, None]
            assert np.linalg.matrix_rank(W) == 5
            op = np.linalg.pinv(W) / sig
            cov = op @ (op * sig**2).T
            fit = op @ image.ravel()
            # Add separately to each location on top of the observed residuals.
            effect = op @ (image.ravel()[:, None] + 187 * X[:, :4]) - fit[:, None]
            np.testing.assert_allclose(effect[:4], np.eye(4) * 187, atol=1e-6)
            fake = allpsf.T / allpsf[:, aperture].sum(axis=1) * per_ppm * 187
            recovery = (op @ fake)[:4].reshape(4, 9, 4)
            for k, s in enumerate(d.itertuples()):
                rows.append(
                    {
                        "sector": sector,
                        "epoch": n,
                        "tic": s.ID,
                        "ppm": fit[k],
                        "err": np.sqrt(cov[k, k]),
                        "capture": capture[k],
                        "on_stamp": psf[k].sum(),
                        "inject": effect[k, k],
                        "shift_min": recovery[k, :, k].min(),
                        "shift_max": recovery[k, :, k].max(),
                    }
                )
    return pd.DataFrame(rows)


def summarize(tic, d, sector):
    w = d.err**-2
    x = np.average(d.ppm, weights=w)
    formal = 1 / np.sqrt(w.sum())
    scatter = np.sqrt(np.sum(w * (d.ppm - x) ** 2) / (len(d) - 1)) if len(d) > 1 else 1
    # Sandwich error for groups of epochs from a single sector.
    z = (w * (d.ppm - x)).groupby(d.sector).sum() / w.sum()
    cluster = (
        np.linalg.norm(z) * np.sqrt(len(z) / (len(z) - 1)) if len(z) > 1 else np.nan
    )
    return {
        "tic": tic,
        "sector": sector,
        "n": len(d),
        "depth_ppm": x,
        "formal_ppm": formal,
        "scaled_ppm": max(1, scatter) * formal,
        "sector_cluster_ppm": cluster,
        "min_on_stamp": d.on_stamp.min(),
        "mean_capture": d.capture.mean(),
        "injected_ppm": d.inject.mean(),
        "min_shifted_ppm": d.shift_min.min(),
        "max_shifted_ppm": d.shift_max.max(),
    }


if __name__ == "__main__":
    d = events(stars().iloc[:4])
    rows = []
    for tic, a in d.groupby("tic", sort=False):
        rows.append(summarize(tic, a, "all"))
        for sector, b in a.groupby("sector"):
            rows.append(summarize(tic, b, str(sector)))
    out = pd.DataFrame(rows)
    print(out.round(3).to_string(index=False))
    out.to_csv("neighbor_pixels.csv", index=False, float_format="%.9g")
