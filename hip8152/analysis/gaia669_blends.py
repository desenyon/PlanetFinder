"""Check the nominal positions of Gaia's low-quality XP blending entries in Keck images."""

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from density_likelihood import BASE
from gaia669 import read
from gaia669_epoch_inputs import NEAR
from gaia669_fetch import HOST
from nirc2_inputs import load, raw
from nirc2_stack import BANDS, audit, stack
from scipy.ndimage import map_coordinates, shift
from scipy.signal import fftconvolve

WIDTH = 172


def motion(host, epoch):
    # Gaia reference coordinates are barycentric at the astrometric epoch.
    dt = epoch.tcb.jyear - host.ref_epoch
    ra, dec = np.deg2rad([host.ra, host.dec])
    observer = get_body_barycentric("earth", epoch).xyz.to_value("AU")
    projection = np.array(
        [
            [-np.sin(ra), np.cos(ra), 0],
            [-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)],
        ]
    )
    return (
        host.parallax * (projection @ observer) - dt * np.array([host.pmra, host.pmdec])
    ) / 1000


def test(image, pixel, ppm):
    y, x = pixel[::-1]
    radius = np.hypot(y, x)
    assert max(abs(y), abs(x)) + 11 < WIDTH
    core = image[WIDTH - 10 : WIDTH + 11, WIDTH - 10 : WIDTH + 11].copy()
    core -= np.median(core[[0, -1]])
    kernel = core - core.mean()
    kernel /= np.sum(kernel * core)
    angles = np.deg2rad(np.arange(0, 360, 5)) + np.arctan2(y, x)
    loc = WIDTH + radius * np.array([np.sin(angles), np.cos(angles)])
    valid = (
        (np.max(abs(loc - WIDTH), axis=0) < WIDTH - 11)
        & (np.arange(72) >= 3)
        & (np.arange(72) <= 69)
    )
    assert valid.sum() >= 48

    def sample(a):
        filtered = fftconvolve(a, kernel[::-1, ::-1], mode="same")
        return map_coordinates(filtered, loc, order=1) * 1e6

    points = sample(image)
    control = points[valid]
    mid = np.median(control)
    sd = max(1.4826 * np.median(abs(control - mid)), np.std(control, ddof=1))
    added = image + shift(np.pad(core, WIDTH - 10), [y, x], order=3) * ppm * 1e-6
    gain = (sample(added)[0] - points[0]) / ppm
    return (points[0] - mid) / gain, sd / gain, gain, valid.sum()


def run():
    load()
    a = read("Astrometry").set_index("source_id")
    g = read("Photometry").set_index("source_id").phot_g_mean_mag
    host = a.loc[HOST]
    assert host.in_gaia_source and (a.loc[NEAR].spurious_class == 16).all()
    coord = SkyCoord(a.ra, a.dec, unit="deg")
    lookup = dict(zip(a.index, coord))
    curves = pd.read_csv(BASE / "extra669_contrast.csv")
    rows = []
    for band in BANDS:
        cf = curves[curves.band == band]
        frames = pd.read_csv(BASE / "nirc2_frames.csv").query("used and band==@band")
        for frame in frames.itertuples():
            info = audit(frame.koaid)
            assert info["used"] and (info["x"], info["y"]) == (frame.x, frame.y)
        image = stack(frames, width=WIDTH)
        headers = [fits.getheader(raw / name) for name in frames.koaid]
        cd = 3600 * np.array(
            [[[h["CD1_1"], h["CD1_2"]], [h["CD2_1"], h["CD2_2"]]] for h in headers]
        )
        assert np.ptp(cd, axis=0).max() < 1e-5
        epoch = Time(
            np.mean([h["MJD-OBS"] for h in headers]), format="mjd", scale="utc"
        )
        for source in NEAR:
            star = a.loc[source]
            ref = np.array(
                [v.arcsec for v in lookup[HOST].spherical_offsets_to(lookup[source])]
            )
            mag = float(g[source]) - float(g[HOST])
            ppm = 1e6 * 10 ** (-0.4 * mag)
            for label, delta in [
                ("common", np.zeros(2)),
                ("background", motion(host, epoch)),
            ]:
                offset = ref + delta
                pix = np.linalg.solve(cd.mean(axis=0), offset)
                light, err, gain, n = test(image, pix, ppm)
                sep = np.linalg.norm(offset)
                rows.append(
                    {
                        "source_id": source,
                        "band": band,
                        "motion": label,
                        "matched": star.astrometric_matched_transits,
                        "quality": star.quality_flag,
                        "spurious": star.spurious_class,
                        "dra_err_mas": star.ra_error,
                        "ddec_err_mas": star.dec_error,
                        "corr": star.ra_dec_corr,
                        "east_as": offset[0],
                        "north_as": offset[1],
                        "sep_as": sep,
                        "dmag_g": mag,
                        "ratio_ppm": ppm,
                        "nominal_limit": np.interp(sep, cf.separation_as, cf.dmag),
                        "controls": n,
                        "light_ppm": light,
                        "error_ppm": err,
                        "gain": gain,
                    }
                )
    out = pd.DataFrame(rows)
    out.to_csv("gaia669_blends.csv", index=False, float_format="%.10g")
    print(
        out[
            [
                "source_id",
                "band",
                "motion",
                "sep_as",
                "ratio_ppm",
                "nominal_limit",
                "light_ppm",
                "error_ppm",
                "gain",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
