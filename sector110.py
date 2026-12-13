"""Independent TOI-2457 aperture check at the public timing. No depth or epoch optimization."""

import numpy as np
import pandas as pd
from astropy.io import fits

from gather3 import D, R
from hunt3 import cats, observations
from inspect_lc import mad, phase
from validation import depths, summary

TIC = 117799904
P, E, H = 3.2911037, 4015.96501, 1.94


def image_curve(radius=1.65):
    with fits.open(D / f"{TIC}-s110.zip") as hd:
        a = hd[1].data
        m = (a["QUALITY"] == 0) & np.isfinite(a["TIME"])
        t = a["TIME"][m].astype(float)
        im = a["FLUX"][m].astype(float)
    y, x = np.indices(im.shape[1:])
    dist = np.hypot(x - 5, y - 5)
    ref = np.nanmedian(im, axis=0)
    sky = (dist > 3.6) & (ref < np.nanmedian(ref))
    background = np.nanmedian(im[:, sky], axis=1)
    flux = (im[:, dist <= radius] - background[:, None]).sum(axis=1)
    keep = np.isfinite(flux) & (flux > 0)
    for p, e, h in cats()[TIC]:
        keep &= abs(phase(t, p, e - 2457000)) > h / 30
    t, flux = t[keep], flux[keep]
    v = pd.Series(flux, index=pd.to_timedelta(t, unit="D"))
    trend = v.rolling("24h", center=True, min_periods=50).median().values
    z = 1e6 * (flux / trend - 1)
    ok = np.isfinite(z)
    return 110, t[ok], z[ok], mad(z[ok])


def run():
    a = observations(TIC, True)
    b = image_curve()
    records = []
    sets = [("S109", a), ("S110", [b]), ("combined", a + [b])] + [
        (f"S110 r={r}", [image_curve(r)]) for r in (1, 1.45, 2.1, 2.5)
    ]
    for label, obs in sets:
        rows = depths(obs, P, E, H)
        d, u = summary(rows)
        controls = []
        for shift in np.linspace(0.22, P - 0.22, 200):
            val, err = summary(depths(obs, P, E, H, shift))
            controls.append(val)
        c = np.asarray(controls)
        records.append(
            [
                label,
                len(rows),
                d,
                u,
                np.nanstd(c),
                np.nanmax(c),
                summary(depths(obs, P, E, H, P / 2))[0],
            ]
        )
        if label == "combined":
            pd.DataFrame(rows, columns="sector cycle btjd depth error".split()).to_csv(
                R / "2457_windows.csv", index=False
            )
    df = pd.DataFrame(
        records,
        columns="input windows ppm white_error shifted_sd shifted_max opposite".split(),
    )
    print(df.round(1).to_string(index=False))
    df.to_csv(R / "2457_check.csv", index=False)


if __name__ == "__main__":
    run()
