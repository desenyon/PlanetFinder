"""Profile projections in unobscured VIRCAM wings, in sky and detector coordinates."""

import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import least_squares
from vista46_inputs import geometry

R = 19
Y, X = np.mgrid[-R : R + 1, -R : R + 1]
CONTRASTS = (0.006, 0.010, 0.040)
CUTS = (20000, 17000, 24000)


def patch(image, x, y):
    i, j = round(x), round(y)
    return image[j - R : j + R + 1, i - R : i + R + 1], np.array([x - i, y - j])


def sample(coeff, dx, dy, x=X, y=Y):
    return map_coordinates(coeff, [R + y - dy, R + x - dx], order=3, prefilter=False)


def library(image, w, h, cat, host):
    """Center, sky-subtract and normalize single-star cutouts before splitting."""
    ny, nx = image.shape
    sig = h["SEEING"] / 2.355
    stars = []
    for x, y in w.all_world2pix(cat[["ra", "dec"]].to_numpy(), 0):
        if (
            not (21 < x < nx - 22 and 21 < y < ny - 22)
            or np.linalg.norm(host - [x, y]) < 44
        ):
            continue
        stamp, origin = patch(image, x, y)
        if not np.isfinite(stamp).all():
            continue
        flux = stamp - np.median(stamp[np.hypot(X, Y) > 16])
        peak = flux[R - 4 : R + 5, R - 4 : R + 5].max()
        if (
            not 25 * h["SKYNOISE"] < peak < 14000
            or stamp.max() >= 20000
            or flux.max() > peak
        ):
            continue
        dx, dy = origin
        for _ in range(14):
            weights = flux * np.exp(-0.5 * ((X - dx) ** 2 + (Y - dy) ** 2) / sig**2)
            dx, dy = (
                (weights * X).sum() / weights.sum(),
                (weights * Y).sum() / weights.sum(),
            )
        if np.linalg.norm(origin - [dx, dy]) > 2:
            continue
        centered = sample(spline_filter(flux), -dx, -dy)
        counts = centered[np.hypot(X, Y) < min(14, 2.25 * h["SEEING"] + 2)].sum()
        if counts > 0:
            stars.append(centered / counts)
    stars = np.asarray(stars)
    held = np.arange(len(stars)) % 3 == 0
    assert min(held.sum(), (~held).sum()) >= 3
    profile = np.median(stars[~held], axis=0)
    profile /= profile[np.hypot(X, Y) < min(14, 2.25 * h["SEEING"] + 2)].sum()
    return spline_filter(profile), [spline_filter(s) for s in stars[held]], len(stars)


def projection(profile, keep, center, offsets):
    """Remove all four first-order nuisance directions from each companion."""

    def vector(z):
        return sample(profile, *z, X[keep], Y[keep])

    basis = [np.ones(keep.sum()), vector(center)]
    for step in 0.01 * np.eye(2):
        basis.append(vector(center + step) - vector(center - step))
    q, _ = np.linalg.qr(np.array(basis).T)
    models = np.array([vector(center + d) for d in offsets])
    orth = models - (models @ q) @ q.T
    return orth / np.sum(orth**2, axis=1)[:, None]


def angles(offset):
    a = np.arange(1, 25) * np.pi * 2 / 25
    c, s = np.cos(a), np.sin(a)
    e, n = offset
    return np.vstack([offset, np.c_[e * c - n * s, e * s + n * c]])


def test(
    rec,
    w,
    image,
    h,
    catalog,
    offsets,
    *,
    masks=None,
    contrasts=CONTRASTS,
    unit=1000,
    bound=0.85,
):
    host = np.array([rec["x"], rec["y"]])
    profile, injectors, count = library(image, w, h, catalog, host)
    stamp, fraction = patch(image, *host)
    matrix = w.pixel_scale_matrix * 3600000
    scale = np.sqrt(abs(np.linalg.det(matrix))) / 1000
    radius = np.hypot(X - fraction[0], Y - fraction[1])
    noise = h["SKYNOISE"]
    if masks is None:
        masks = [(c, 0.0) for c in CUTS]
    for cut, minimum in masks:
        core = (radius <= 10) & (stamp >= cut)
        inner = max(minimum, radius[core].max(initial=0))
        keep = (radius > inner) & (radius <= 13) & np.isfinite(stamp) & (stamp < cut)
        signal = stamp[keep] - h["SKYLEVEL"]

        def psf(dx, dy, keep=keep):
            return sample(profile, dx, dy, X[keep], Y[keep])

        p = psf(*fraction)
        amp = (p @ signal) / (p @ p)
        assert amp > 0

        def loss(v, observed=signal, amp=amp, psf=psf):
            return (observed - v[0] * amp * psf(*v[1:3]) - v[3] * noise) / noise

        bounds = (
            [0, *(fraction - bound), -np.inf],
            [np.inf, *(fraction + bound), np.inf],
        )
        result = least_squares(loss, [1, *fraction, 0], bounds=bounds)
        assert result.success
        total = result.x[0] * amp
        center = result.x[1:3]
        for scenario, sky in offsets.items():
            pix = np.linalg.solve(matrix, angles(sky).T).T
            g = projection(profile, keep, center, pix)
            ratios = (g @ signal) / total
            controls = ratios[1:]
            baseline = np.median(controls)
            rms = np.sqrt(np.mean((controls - baseline) ** 2))
            threshold = max(
                controls.max() - baseline,
                3 * rms,
                3 * noise * np.linalg.norm(g[0]) / total,
            )
            alt = center + pix[0]
            injections = np.array(
                [sample(s, *alt, X[keep], Y[keep]) for s in injectors]
            )
            gain = injections @ g[0]
            # Check that directly changing the retained pixels gives the analytic response.
            direct = (signal + total * contrasts[0] * injections) @ g[
                0
            ] / total - ratios[0]
            np.testing.assert_allclose(direct, contrasts[0] * gain, atol=1e-11)
            row = {
                "file": rec["file"],
                "band": rec["band"],
                "mask_adu": cut,
                "model": scenario,
                "stars": count,
                "held": len(injectors),
                "inner_as": inner * scale,
                "sep_as": np.linalg.norm(sky) * 0.001,
                "dx": center[0] - fraction[0],
                "dy": center[1] - fraction[1],
                "hidden": np.linalg.norm(alt - fraction) <= inner,
                "kept_pixels": keep.sum(),
                "host_adu": total,
                "wing_rms": np.sqrt(np.mean(result.fun**2)),
                "fraction": ratios[0] - baseline,
                "ring_rms": rms,
                "largest_control": controls.max() - baseline,
                "controls_ge": sum(controls >= ratios[0]),
                "threshold": threshold,
                "gain": np.median(gain),
                "gain_min": gain.min(),
                "gain_max": gain.max(),
            }
            for contrast in contrasts:
                row[f"above_{round(contrast * unit)}"] = sum(
                    gain * contrast > threshold
                )
                # Full follow-up. Keep the mask and noise threshold fixed, then allow
                # the fitted host and the median over the 24 other angles to move.
                estimates = []
                for add in injections:
                    modified = signal + contrast * total * add
                    refit = least_squares(
                        loss, result.x, args=(modified,), bounds=bounds
                    )
                    assert refit.success
                    new = (
                        projection(profile, keep, refit.x[1:3], pix)
                        @ modified
                        / (refit.x[0] * amp)
                    )
                    estimates.append(new[0] - np.median(new[1:]))
                key = round(contrast * unit)
                row[f"median_change_{key}"] = np.median(estimates) - row["fraction"]
                row[f"detected_{key}"] = sum(np.array(estimates) > threshold)
            yield row


if __name__ == "__main__":
    rows = []
    for args in geometry():
        rows.extend(test(*args))
        print(args[0]["file"], rows[-1]["stars"], flush=True)
    pd.DataFrame(rows).to_csv("vista46_wings.csv", index=False, float_format="%.10g")
