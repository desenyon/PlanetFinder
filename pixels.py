"""Local linear decorrelation and coarse localization of the dimming."""

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

from vet import model, sectors, tic


def difference(s, p, e, h, tic=tic, masks=(), directory="data"):
    with fits.open(f"{directory}/{tic}-{s}-tp.fits") as f:
        w = WCS(f[2].header)
        a = f[1].data
        sel = (a["QUALITY"] == 0) & np.isfinite(
            a["TIME"] + a["POS_CORR1"] + a["POS_CORR2"]
        )
        for period, epoch, hours in masks:
            if period > 0 and epoch > 2450000:
                dt = (a["TIME"] - (epoch - 2457000) + period / 2) % period - period / 2
                sel &= abs(dt) > max(0.06, hours / 30 if hours > 0 else 0.15)
        t = a["TIME"][sel]
        im = a["FLUX"][sel].astype(float)
        track = np.array([a[c][sel] for c in ["POS_CORR1", "POS_CORR2"]]).T
        bkg = np.median(a["FLUX_BKG"][sel], axis=(1, 2))
    shape = im.shape[1:]
    ref = np.nanmedian(im, axis=0)
    series = im.reshape(len(t), -1)
    diffs = []
    var = []
    for n in np.unique(np.rint((t - e) / p)):
        x = (t - e - n * p) * 24
        ix = abs(x) < 7
        if (abs(x) < h / 2).sum() < 12 or (ix & (abs(x) > 2)).sum() < 30:
            continue
        tr = model(x[ix], h)
        Z = np.stack([np.ones(ix.sum()), x[ix], *track[ix].T, bkg[ix], -tr], axis=1)
        Y = series[ix]
        M = np.linalg.pinv(Z)
        coef = M @ Y
        resid = Y - Z @ coef
        err = np.std(resid, axis=0) * np.linalg.norm(M[-1])
        diffs.append(coef[-1])
        var.append(err**2)
    if not var:
        return None
    weight = 1 / np.array(var)
    diff = np.average(diffs, axis=0, weights=weight).reshape(shape)
    err = 1 / np.sqrt(weight.sum(axis=0).reshape(shape))
    return diff, err, ref, w


def localize():
    fit = np.load("results/fit.npz")
    p, e, h = [float(fit[k]) for k in "peh"]
    gaia = pd.read_csv("data/322705950-gaia.csv")
    u, v = np.mgrid[-40:41:1, -40:41:1]
    sky = np.stack([279.19188 + v.ravel() / 3252, 25.39887 + u.ravel() / 3600], axis=1)
    images = []
    for s in sectors:
        diff, err, ref, w = difference(s, p, e, h)
        snr = diff / err
        x, y = w.all_world2pix(sky, 0).T
        pixels = w.all_world2pix(gaia.iloc[[0, 5, 25]][["ra", "dec"]].values, 0)
        peak = np.nanargmax(snr)
        print(
            s,
            "Gaia x,y",
            pixels.round(2).tolist(),
            "peak",
            np.unravel_index(peak, snr.shape)[::-1],
            round(snr.flat[peak], 1),
        )
        print(snr[3:8, 3:8].round(1))
        images.append(map_coordinates(snr, [y, x], order=1).reshape(u.shape))
        np.savez(f"results/diff{s}.npz", diff=diff, err=err, ref=ref, stars=pixels)
    z = np.sum(images, axis=0) / np.sqrt(len(images))
    i = np.argmax(z)
    print("coarse peak east, north (arcsec)", v.flat[i], u.flat[i], z.flat[i])
    np.savez("results/localize.npz", z=z, images=images)


if __name__ == "__main__":
    localize()
