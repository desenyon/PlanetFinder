"""TOI-669 WISE forced predictions and public Keck contrast checks."""

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from toi669_feros import TARGET
from toi669_inputs import CLOCK, raw, shape


def btjd(mjd):
    t = Time(
        mjd,
        scale="utc",
        format="mjd",
        location=EarthLocation.from_geocentric(0, 0, 0, unit="m"),
    )
    return (t.tdb + t.light_travel_time(TARGET)).jd - 2457000


def photometry(d, band, suffix, clock):
    t = btjd(d.mjd.values)
    m = shape(t, CLOCK["b" if clock == "c" else "c"]) == 0
    t = t[m]
    p, e, _ = CLOCK[clock]
    epoch = np.rint((t - e) / p)
    s = shape(t, CLOCK[clock])
    w = 1 / d.loc[m, band + "sigmpro" + suffix].to_numpy() ** 2
    mag = d.loc[m, band + "mpro" + suffix].to_numpy()
    # Weighted annual visibility-group means (new group for gaps >10 days).
    group = np.cumsum(np.diff(t, prepend=t[0]) > 10)
    a = np.eye(group.max() + 1)[group]

    def remove(y):
        return y - a @ ((a.T @ (y * w)) / (a.T @ w))

    # Magnitudes are locally linear for small fractional changes.
    conv = 1e6 * np.log(10) / 2.5
    obs = remove(mag)
    x = remove(s)
    info = x @ (w * x)
    row = {
        "survey": "AllWISE" if suffix else "NEOWISE",
        "band": band,
        "label": clock,
        "points": len(s),
        "groups": group.max() + 1,
        "in_window": sum(s > 0),
        "events": len(set(epoch[s > 0])),
        "nearest_hr": np.min(abs(t - e - epoch * p)) * 24,
        "scatter_ppm": np.std(obs) * conv,
    }
    if info > 1.0e-9:

        def measure(y):
            return (w * x) @ y / info * conv

        depth = measure(obs)
        resid = obs - x * depth / conv
        formal = conv / np.sqrt(info)
        rescale = np.sqrt((w * resid) @ resid / (len(w) - len(a.T) - 1))
        score = a.T @ (w * x * resid) / info * conv
        # Too few events for a reliable clustered standard error, so use
        # this only to inflate a formal floor, never to shrink it.
        cluster = (
            np.linalg.norm(score) * np.sqrt(len(score) / (len(score) - 1))
            if len(score) > 1
            else 0
        )
        injected = measure(remove(mag - 2.5 * np.log10(1 - 484e-6 * s))) - depth
        row.update(
            depth_ppm=depth,
            formal_ppm=formal,
            sigma_ppm=max(formal, formal * rescale, cluster),
            injected_ppm=injected,
        )
    return row


def wise():
    rows = []
    for neo in [True, False]:
        a = (
            Table.read(raw / "toineo.tbl", format="ascii.ipac").to_pandas()
            if neo
            else pd.read_csv(raw / "toiallwise_p3as_mep", dtype={"cc_flags": str})
        )
        distance = SkyCoord(a.ra, a.dec, unit="deg").separation(TARGET).arcsec
        assert max(distance) < 6.5
        for j in range(2):
            k = "w" + str(j + 1)
            suffix = "" if neo else "_ep"
            err = a[k + "sigmpro" + suffix]
            ok = (
                (a.cc_flags.str[j] == "0")
                & (a.qi_fact > 0)
                & np.isfinite(a[k + "mpro" + suffix] + err)
                & (err > 0)
            )
            if neo:
                ok &= (a.qual_frame > 0) & (a.ph_qual.str[j] == "A")
            d = a[ok].sort_values("mjd")
            assert not d.mjd.duplicated().any()
            for label in CLOCK:
                rows.append(photometry(d, k, suffix, label))
    return pd.DataFrame(rows)


def width(v):
    j = np.argmax(v)
    half = v[j] / 2

    def side(x):
        i = np.flatnonzero(x < half)[0]
        return i - 1 + (x[i - 1] - half) / (x[i - 1] - x[i])

    return side(v[j:]) + side(v[j::-1])


def images():
    rows = []
    comparisons = []
    for image, contrast in [(24751, 24783), (17156, 17200), (17157, 17201)]:
        text = raw / f"ex{contrast}"
        head = [s.split("=")[1].strip() for s in text.read_text().splitlines()[:7]]
        obj, date, _, instrument, band, pix, fwhm = head
        table = np.loadtxt(text, delimiter=",", skiprows=9)
        assert min(np.diff(table[:, 0])) > 0
        h = fits.getheader(raw / f"ex{image}")
        assert obj == "TOI669" and instrument == "NIRC2" and h["CAMNAME"] == "narrow"
        assert h["OBJECT"] in ["TIC124573851", "TOI669"]
        assert band in h["FILTER"].replace("_", "")
        offset = SkyCoord(h["RA"], h["DEC"], unit="deg").separation(TARGET).arcsec
        assert offset < 5
        scale = float(pix)
        assert abs(h.get("PIXSCALE", scale) - scale) < 0.00002
        data = fits.getdata(raw / f"ex{image}")
        cy, cx = np.array(data.shape) // 2
        # Combined images contain large edge artifacts. Look only at the core.
        d = data[cy - 30 : cy + 31, cx - 30 : cx + 31].astype(float)
        d -= np.nanmedian(d)
        y, x = np.unravel_index(np.argmax(d), d.shape)
        assert abs(x - 30) <= 2 and abs(y - 30) <= 2 and np.isfinite(d).all()
        rows.append(
            {
                "band": band,
                "image": image,
                "curve": contrast,
                "fits_date": h["DATE-OBS"],
                "curve_date": date,
                "pointing_as": offset,
                "scale_as": scale,
                "header_scale_as": h.get("PIXSCALE", np.nan),
                "curve_fwhm_as": float(fwhm),
                "width_x_as": scale * width(d[y, :]),
                "width_y_as": scale * width(d[:, x]),
                "peak_x": cx + x - 30,
                "peak_y": cy + y - 30,
                "peak": d.max(),
                "equal_peak_pixels": sum(d.ravel() == d.max()),
            }
        )
        for r in [0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 2.0, 3.0]:
            dm = np.interp(r, table[:, 0], table[:, 1])
            scatter = np.interp(r, table[:, 0], table[:, 2])
            row = {
                "band": band,
                "separation_as": r,
                "dmag": dm,
                "dmrms": scatter,
                "equal_color_full_ppm": 1e6 / (1 + 10 ** (0.4 * dm)),
            }
            for fraction, label in [(1, "full"), (0.5, "half"), (0.1, "tenth")]:
                required = -2.5 * np.log10(484.0e-6 / (fraction - 484.0e-6))
                row[label + "_color"] = required - dm
            comparisons.append(row)
    return pd.DataFrame(rows), pd.DataFrame(comparisons)


if __name__ == "__main__":
    im, limits = images()
    for key, table in [("wise", wise()), ("images", im), ("contrast", limits)]:
        print(table.round(4).to_string(index=False))
        table.to_csv(f"extra669_{key}.csv", index=False, float_format="%.9g")
