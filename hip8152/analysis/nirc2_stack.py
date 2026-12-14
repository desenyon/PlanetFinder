"""Detector audit and registered local stacks for TOI-669. No calibrated photometry."""

import numpy as np
import pandas as pd
from astropy.io import fits
from nirc2_inputs import frames, load, raw
from scipy.ndimage import gaussian_filter, map_coordinates, median_filter

SCALE = 0.009952
WIDTH = 146
BANDS = ["Kcont", "Brgamma", "Jcont"]


def audit(name):
    h = fits.getheader(raw / name)
    assert h["KOAID"] == name and h["CAMNAME"] == "narrow" and h["COADDS"] == 1
    assert h["OBJECT"] in ["TIC124573851", "TOI669"]
    assert h["ROTMODE"] == "position angle" and abs(h["ROTPOSN"] - h["INSTANGL"]) < 0.02
    assert abs(h["PIXSCALE"] - SCALE) < 1.0e-6
    assert abs(h["CD1_2"] * 3600 / SCALE) < 0.01 and h["CD1_1"] < 0 and h["CD2_2"] > 0
    data = fits.getdata(raw / name).astype(float)
    assert data.shape == (1024, 1024) and np.isfinite(data).all()
    band = h["FILTER"].split()[-1].replace("_", "")
    # Find the star after suppressing isolated hot pixels.
    y, x = np.unravel_index(
        gaussian_filter(np.clip(data, -30, 5000), 1.8).argmax(), data.shape
    )
    core = data[y - 10 : y + 11, x - 10 : x + 11]
    assert core.shape == (21, 21)
    assert (data >= 5000).sum() == h["NLINEAR"]
    return {
        "koaid": name,
        "band": band,
        "itime": h["ITIME"],
        "x": x,
        "y": y,
        "peak_dn": core.max(),
        "frame_sat": h["NPIXSAT"],
        "frame_5k": h["NLINEAR"],
        "core_5k": sum(core.ravel() >= 5000),
        "core_10k": sum(core.ravel() >= 10000),
        "used": h["NPIXSAT"] == 0 and h["ITIME"] in [5, 7],
    }


def stack(group, width=WIDTH):
    assert len(group) == 9
    cube = np.array([fits.getdata(raw / name) for name in group.koaid], dtype=float)
    # With nine dither positions the primary moves by many PSF widths.
    # Use a median sky in detector space and suppress hot pixels.
    xy = group[["x", "y"]].values
    pair = np.linalg.norm(xy[:, None] - xy, axis=2) + np.eye(9) * 1000
    assert pair.min() > 30
    sky = np.median(cube, axis=0)
    result = []
    g = np.arange(-width, width + 1)
    r2 = g[:, None] ** 2 + g**2
    for (_, row), data in zip(group.iterrows(), cube):
        k = min(width + 8, row.x, row.y, 1023 - row.x, 1023 - row.y)
        assert k >= width + 4
        win = np.s_[row.y - k : row.y + k + 1, row.x - k : row.x + k + 1]
        d = data[win] - sky[win]
        assert d.shape == (2 * k + 1, 2 * k + 1)
        m = median_filter(d, 3)
        bad = (abs(sky[win]) > 100) | (d < -100) | (d > 5 * np.maximum(35, m))
        d = np.where(bad, m, d)
        yy, xx = np.indices(d.shape) - k
        cx = cy = 0.0
        for _ in range(10):
            wt = np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / 18) * np.maximum(d, 0)
            cx = (wt * xx).sum() / wt.sum()
            cy = (wt * yy).sum() / wt.sum()
        assert abs(cx) < 3 and abs(cy) < 3
        uv = np.indices(r2.shape) - width
        crop = map_coordinates(
            d, uv + np.array([cy + k, cx + k])[:, None, None], order=3
        )
        crop -= np.median(crop[r2 > 120**2])
        result.append(crop / sum(crop[r2 <= 15**2]))
    return np.median(result, axis=0)


def make():
    data = pd.DataFrame(audit(r["koaid"]) for r in frames())
    print(
        data.groupby(["band", "used"]).agg(
            {
                "peak_dn": ["min", "max"],
                "core_5k": ["min", "max"],
                "core_10k": ["min", "max"],
                "frame_sat": ["min", "max"],
            }
        )
    )
    data.to_csv("nirc2_frames.csv", index=False)
    for name in BANDS:
        a = stack(data[(data.band == name) & data.used])
        assert np.isfinite(a).all()
        np.save(raw / f"nirc2_{name}.npy", a)


if __name__ == "__main__":
    load()
    make()
