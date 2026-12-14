import warnings

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from field_motion import location, origin
from retrieve import raw


def projected(wcs, t):
    s = origin()
    x, y = location(t) / 3.6e6
    return wcs.world_to_pixel_values(s.ra + x / np.cos(np.deg2rad(s.dec)), s.dec + y)


def history():
    for name in [
        "dss",
        "dss2",
        "dss3",
        "massJ21",
        "massJ33",
        "massH21",
        "massH33",
        "massK21",
        "massK33",
    ]:
        im, h = fits.getdata(raw / name, header=True)
        date = "1998-08-10" if name.startswith("mass") else h["DATE-OBS"][:10]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            w = WCS(h)
        x, y = projected(w, Time(date, scale="tt"))
        u, v = projected(w, Time("2019-10-15T10:37:00"))
        j, i = np.indices(im.shape)
        scale = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600
        rr = np.hypot(i - x, j - y) * scale
        if min(x, y, im.shape[0] - 1 - y, im.shape[1] - 1 - x) * scale < 15:
            continue
        ann = im[(rr >= 30) & (rr <= 60)]
        sky = np.median(ann)
        scatter = 1.4826 * np.median(abs(ann - sky))
        primary = im[rr < 4].max() - sky
        cell = im[np.hypot(i - u, j - v) * scale <= 1.6]
        yield {
            "image": name,
            "date": date,
            "sep_arcsec": np.hypot(u - x, v - y) * scale,
            "scale": scale,
            "primary": primary,
            "sky_noise": scatter,
            "level": (np.median(cell) - sky) / primary,
            "min_level": (cell.min() - sky) / primary,
        }
