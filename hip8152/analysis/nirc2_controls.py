"""Diagnostic after the search. Does the same feature recur in unrelated stars?"""

import numpy as np
import pandas as pd
from astropy.io import fits
from nirc2_inputs import frames, load, raw
from nirc2_search import DXY, RADII, filter_stack, prepare, standardize
from nirc2_stack import SCALE, stack
from scipy.ndimage import gaussian_filter, median_filter


def control(tab):
    # These stars include fainter targets. Locate them after subtracting
    # fixed hot pixels, using a median filter for isolated outliers.
    cube = []
    for row in tab.itertuples():
        h = fits.getheader(raw / row.koaid)
        assert h["KOAID"] == row.koaid and h["OBJECT"] == row.object
        assert h["CAMNAME"] == "narrow" and h["COADDS"] == 1 and h["NPIXSAT"] == 0
        assert abs(h["PIXSCALE"] - SCALE) < 1e-6
        assert (
            h["ROTMODE"] == "position angle"
            and abs(h["ROTPOSN"] - h["INSTANGL"]) < 0.02
        )
        cube.append(fits.getdata(raw / row.koaid))
    med = np.median(cube, axis=0)
    xy = []
    for d in cube:
        filt = gaussian_filter(median_filter(np.clip(d - med, -30, 5000), 3), 1.8)
        xy.append(np.unravel_index(np.argmax(filt), filt.shape))
    tab = tab.copy()
    tab[["y", "x"]] = np.array(xy)
    return stack(tab), h["FILTER"].split()[-1].replace("_", "")


def run():
    load(True)
    peak = pd.read_csv("nirc2_peak.csv").iloc[0]
    i = np.argmin(abs(RADII * SCALE - peak.separation_as))
    j = round(peak.detector_angle_deg * 2)
    field = np.linalg.norm(DXY - DXY[:, i, j, None, None], axis=0) <= 2.5
    maps = {}
    for k, tab in pd.DataFrame(frames(True)).groupby("object"):
        d, band = control(tab)
        maps.setdefault(band, {})[k] = filter_stack(d)[0]
    rows = []
    for band, other in maps.items():
        assert len(other) == 3
        a = prepare(band)[0]
        for name, x in {"target": a, **other}.items():
            z = standardize(x)
            neighborhood = field & (z == max(z[field]))
            ind = np.argwhere(neighborhood)[0]
            delta = np.linalg.norm(DXY[:, ind[0], ind[1]] - DXY[:, i, j])
            flux = x[i, j] - np.median(x[i])
            rows.append(
                {
                    "band": band,
                    "star": name,
                    "score": z[i, j],
                    "local_max": max(z[field]),
                    "delta_pixels": delta,
                    "annulus_percentile": np.mean(z[i] <= z[i, j]) * 100,
                    "proxy_ppm": flux * 1e6,
                    "azimuth_corr": np.corrcoef(x[i], a[i])[0, 1],
                }
            )
    out = pd.DataFrame(rows)
    print(out.round(3).to_string(index=False))
    out.to_csv("nirc2_comparison.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    run()
