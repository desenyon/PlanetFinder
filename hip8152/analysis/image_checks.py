"""Known-position source injections for the two reported TESS displacements."""

from pathlib import Path
import numpy as np, pandas as pd
from astropy.io import fits
from scipy.signal import fftconvolve
from scipy.ndimage import shift, maximum_filter

raw = Path("raw")
depth = 187.1e-6


def scatter(a):
    return 1.4826 * np.median(abs(a - np.median(a)))


def measure(label, a, psf, x, y, thresholds, zeropoint):
    # Unit-response PSF filter with a fitted constant local background.
    kernel = psf - psf.mean()
    kernel /= np.sum(kernel**2)
    filtered = fftconvolve(a, kernel[::-1, ::-1], mode="same")
    values = filtered[y, x]
    med = np.median(values)
    noise = scatter(values)
    real = values - med
    rng = np.random.default_rng(8152)
    # Random fractional-pixel positions. Linear filtering lets us add the
    # injected response directly without altering or copying the images.
    response = np.array(
        [
            np.sum(kernel * shift(psf, d, order=3, mode="constant"))
            for d in rng.uniform(-0.5, 0.5, (1000, 2))
        ]
    )
    backgrounds = rng.choice(real, len(response))
    print(label, len(x), med, noise, real.max() / noise, np.sum(real > 5 * noise))
    peaks = (real > 5 * noise) & (maximum_filter(filtered, 7)[y, x] == values)
    print("Peaks xy", list(zip(x[peaks] - a.shape[1] // 2, y[peaks] - a.shape[0] // 2)))
    rows = []
    for description, mag in thresholds:
        amplitude = 10 ** (-0.4 * (mag - zeropoint))
        detection = (backgrounds + response * amplitude) > 5 * noise
        rows.append(
            dict(
                region=label,
                case=description,
                mag_or_contrast=mag,
                threshold_flux=amplitude,
                scatter=noise,
                maximum_sigma=real.max() / noise,
                positions=len(real),
                maxima=int(peaks.sum()),
                exceedances=int(np.sum(real > 5 * noise)),
                injections=len(response),
                recovered=int(detection.sum()),
            )
        )
    return rows


def pharo():
    a = fits.getdata(raw / "6124.fits").astype(float)
    assert np.unravel_index(np.argmax(a), a.shape) == (662, 662)
    y, x = np.indices(a.shape)
    r = np.hypot(y - 662, x - 662) * 0.025
    # Use the measured central peak rather than the header reference pixel. Test all angles.
    psf = a[652:673, 652:673].copy()
    psf -= np.median(psf[np.hypot(*np.indices(psf.shape) - 10) > 9])
    cases = [
        ("50 percent eclipse", -2.5 * np.log10(depth / (0.50 - depth))),
        ("total eclipse", -2.5 * np.log10(depth / (1 - depth))),
        ("one mag fainter", 1 - 2.5 * np.log10(depth / (1 - depth))),
    ]
    # Subtract a smooth azimuthal median halo. Sparse injected sources
    # use this same fixed background rather than fitting their own halo.
    radii = np.arange(0.05, 7.1, 0.025)
    crop = a[352:973, 352:973]
    dist = r[352:973, 352:973]
    bg = np.array([np.median(crop[abs(dist - rr) <= 0.0125]) for rr in radii])
    a = a - np.interp(r, radii, bg)
    out = []
    for radius in [1.0, 2.0, np.hypot(4, 2), 6.0]:
        y, x = np.where(abs(r - radius) < 0.12)
        out += measure(f"PHARO {radius:.2f} arcsec", a, psf, x, y, cases, 0)
    return out


def legacy():
    with fits.open(raw / "deep.fits") as h:
        hdr = h[0].header
        a = h[0].data[hdr["BANDS"].index("i")].astype(float)
    assert abs(hdr["CD2_2"] * 3600 - 0.262) < 1e-6
    assert np.allclose([hdr["CRVAL1"], hdr["CRVAL2"]], [26.2093, -18.4014])
    y, x = np.indices(a.shape)
    east = (319.5 - x) * 0.262
    north = (y - 319.5) * 0.262
    # Isolated star near Gaia DR4 5140453907687909504, 67 arcsec away.
    sy, sx = np.unravel_index(
        np.argmax(np.where(np.hypot(east + 48.34, north + 47.29) < 1, a, -np.inf)),
        a.shape,
    )
    psf = a[sy - 7 : sy + 8, sx - 7 : sx + 8].copy()
    psf -= np.median(psf[np.hypot(*np.indices(psf.shape) - 7) > 6])
    psf /= psf.sum()
    y, x = np.where(np.hypot(east + 4, north + 24) < 4)
    # Legacy Surveys nanomaggies. i = T is a sensitivity example.
    mag = 9.45661 - 2.5 * np.log10(depth / (1 - depth))
    return measure(
        "DR10 i around (-4,-24)",
        a,
        psf,
        x,
        y,
        [
            ("total eclipse", mag),
            ("one mag fainter", mag + 1),
            ("two mag fainter", mag + 2),
        ],
        22.5,
    )


if __name__ == "__main__":
    a = pd.DataFrame(pharo() + legacy())
    print(
        a[["region", "mag_or_contrast", "maximum_sigma", "recovered"]]
        .round(3)
        .to_string(index=False)
    )
    a.to_csv("image_checks.csv", index=False, float_format="%.8g")
