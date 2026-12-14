"""Transit, difference-image and resolved-neighbor tests for TOI-669."""

from io import StringIO

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from ground import phase
from scipy.ndimage import shift
from toi669_inputs import CLOCK, SECTORS, TIC, raw, shape


def cat(name):
    a = [
        line
        for line in (raw / name).read_text().splitlines()
        if line and not line.startswith("#")
    ]
    return pd.read_csv(
        StringIO("\n".join(a)), sep="\t", skiprows=[1, 2], dtype=str
    ).apply(lambda c: c.str.strip())


def neighbors():
    tic = cat("t659")
    gaia = cat("cat669")
    assert len(gaia) < 1000 and len(tic) < 1000
    assert tic.loc[tic.TIC == str(TIC), "GAIA"].item() == "3777506754255516800"
    assert (
        0.8 < float(gaia.loc[gaia.Source == "3777506754255516800", "RUWE"].item()) < 1.1
    )
    tic = tic.set_index("TIC")
    ra = tic.RAJ2000.astype(float)
    dec = tic.DEJ2000.astype(float)
    east = 3600 * (ra - ra[str(TIC)]) * np.cos(np.radians(dec[str(TIC)]))
    north = 3600 * (dec - dec[str(TIC)])
    out = pd.DataFrame(
        {
            "ra": ra,
            "dec": dec,
            "east": east,
            "north": north,
            "separation": np.hypot(east, north),
            "mag": pd.to_numeric(tic.Tmag, errors="coerce"),
        }
    )
    keep = out[(out.separation <= 105) & (out.mag < 18.6)].sort_values("separation")
    return keep


def extract(sector, cat):
    root = f"toi669_{sector}_"
    d = fits.getdata(raw / (root + "lc.fits"), 1)
    with fits.open(raw / (root + "tp.fits")) as f:
        assert f[0].header["TICID"] == TIC and f[0].header["SECTOR"] == sector
        pix = f[1].data
        np.testing.assert_array_equal(d["CADENCENO"], pix["CADENCENO"])
        cube = pix["FLUX"].astype(float)
        wcs = WCS(f[2].header)
        aperture = (f[2].data.ravel() & 2) > 0
    x, y = wcs.all_world2pix(cat.ra, cat.dec, 0)
    dx, dy = x - x[0], y - y[0]
    assert cat.index[0] == str(TIC)
    t = d["TIME"]
    obs = np.column_stack([d[key + "_FLUX"] for key in ["PDCSAP", "SAP"]]).astype(float)
    pos = np.column_stack([d["POS_CORR1"], d["POS_CORR2"]]).astype(float)
    ok = (
        (d["QUALITY"] == 0)
        & (pix["QUALITY"] == 0)
        & np.isfinite(t)
        & np.isfinite(obs).all(axis=1)
        & np.isfinite(cube).all(axis=(1, 2))
        & np.isfinite(pos).all(axis=1)
    )
    rows = []
    images = []
    for label in ["b", "c", "secondary"]:
        p, e, h = CLOCK["b" if label == "b" else "c"]
        if label == "secondary":
            e += p / 2
        other = CLOCK["c" if label == "b" else "b"]
        use = ok & (abs(phase(t, *other[:2])) > 1.8)
        epochs = np.unique(np.rint((t[use] - e) / p)).astype(int)
        for n in epochs:
            center = e + n * p
            delta = t - center
            mask = use & (abs(delta) < 0.35)
            u = delta[mask]
            if min(sum(u < -0.08), sum(u > 0.08)) < 25:
                continue
            template = shape(u, (p, 0.0, h))
            if sum(template > 0) < 0.55 * h * 30:
                continue
            design = np.column_stack([np.ones(len(u)), u, -template])
            sub = obs[mask]
            norm = np.median(sub[abs(u) > 0.08], axis=0)
            z = (sub / norm - 1) * 1e6
            op = np.linalg.pinv(design)
            depth = op[-1] @ z
            res = z - design @ (op @ z)
            # Include a floor from the local scatter and 20-minute correlations.
            weights = op[-1]
            batch = np.floor((u - u.min()) * 72).astype(int)

            def noise(r, weights=weights, batch=batch):
                return max(
                    np.std(r, ddof=3) * np.linalg.norm(weights),
                    np.linalg.norm(np.bincount(batch, weights=r * weights)),
                )

            close = abs(phase(center, *other[:2])) < 0.4 * 24
            rows.append(
                {
                    "label": label,
                    "sector": sector,
                    "epoch": n,
                    "adjacent": close,
                    "points": len(u),
                    "inside": sum(template > 0),
                    "corrected": depth[0],
                    "corrected_noise": noise(res[:, 0]),
                    "sap": depth[1],
                    "sap_noise": noise(res[:, 1]),
                }
            )
            if label == "secondary":
                continue
            # Difference pixels include additional corrections for pointing.
            ypix = cube[mask].reshape(len(u), -1)
            m = np.column_stack([design, pos[mask]])
            r = np.linalg.pinv(m)[2]
            diff = r @ ypix
            oot = np.median(ypix[template == 0], axis=0).reshape(cube.shape[1:])
            ref = np.maximum(oot - np.median(oot), 0)
            ref = ref / ref.sum()
            rr = ypix - m @ (np.linalg.pinv(m) @ ypix)
            sigma = np.maximum(np.std(rr, axis=0) * np.linalg.norm(r), 0.01)
            models = []
            for sx, sy in zip(dx, dy):
                # Shifted empirical profile, without wrapping light at the edges.
                a = shift(ref, (sy, sx), order=1, mode="constant", cval=0).ravel()
                models.append(a)
            images.append(
                (
                    label,
                    sector,
                    n,
                    close,
                    diff,
                    sigma,
                    np.array(models),
                    aperture,
                    cube.shape[2],
                )
            )
    return rows, images


def combine(frame):
    results = []
    for label in ["b", "c", "secondary"]:
        a = frame[frame.label == label]
        groups = {"all": a, "isolated": a[~a.adjacent]}
        if label == "c":
            groups.update(even=a[a.epoch % 2 == 0], odd=a[a.epoch % 2 == 1])
            for s in SECTORS:
                groups["S" + str(s)] = a[a.sector == s]
                groups["isolated_S" + str(s)] = a[(a.sector == s) & ~a.adjacent]
        for key, g in groups.items():
            if not len(g):
                continue
            for col in ["corrected", "sap"]:
                err = g[col + "_noise"].to_numpy()
                f = g[col].to_numpy()
                w = err**-2
                avg = np.average(f, weights=w)
                chi2 = sum(w * (f - avg) ** 2)
                scale = np.sqrt(max(1, chi2 / max(1, len(f) - 1)))
                results.append(
                    {
                        "label": label,
                        "sample": key,
                        "series": col,
                        "events": len(g),
                        "depth": avg,
                        "scaled_error": scale / np.sqrt(w.sum()),
                        "chi2": chi2,
                    }
                )
    return pd.DataFrame(results)


def location(images, stars, background):
    # Fit the background and one source per difference image. A negative
    # coefficient cannot explain an eclipse. Report relative fit statistics.
    rows = []
    for sample in ["b", "c", "isolated_c"]:
        use = [
            v
            for v in images
            if v[0] == sample[-1] and (sample != "isolated_c" or not v[3])
        ]
        scores = []
        injections = []
        throughput = []
        diagnostics = []
        for _, sector, epoch, _, diff, sigma, m, aperture, width in use:
            # With residual detector stripes, estimate one nuisance level per
            # column. Treat both data and injected point sources identically.
            bins = width if background == "columns" else 1
            matrix = np.eye(bins)[np.arange(diff.size) % bins] / sigma[:, None]
            q = np.linalg.qr(matrix)[0]
            light = m[:, aperture].sum(axis=1)
            throughput.append(light / light[0])

            def center(z, sigma=sigma, q=q):
                white = z / sigma
                return white - (white @ q) @ q.T

            a = center(m)
            unit = a / np.linalg.norm(a, axis=1)[:, None]
            scores.append(np.maximum(unit @ center(diff), 0) ** 2)
            if sample == "c":
                winner = scores[-1].argmax()
                stripe = (diff / sigma).reshape(-1, width)[:, -2:]
                diagnostics.append(
                    {
                        "sector": sector,
                        "epoch": epoch,
                        "background": background,
                        "preferred": stars.index[winner],
                        "target_score": scores[-1][0],
                        "best_score": scores[-1][winner],
                        "right_columns_min_z": stripe.min(),
                        "right_columns_max_z": stripe.max(),
                    }
                )
            # Move the observed target-scale eclipse to every trial location.
            # Verify recovered label with real residuals left in place.
            amplitude = (a[0] @ center(diff)) / (a[0] @ a[0])
            inject = center(diff)[None, :] + amplitude * (a - a[0])
            injections.append(np.maximum(inject @ unit.T, 0) ** 2)
        if diagnostics:
            pd.DataFrame(diagnostics).to_csv(
                "toi669_local_" + background + ".csv", index=False, float_format="%.10g"
            )
        scores = np.array(scores)
        injected = np.sum(injections, axis=0)
        for j, (tic, star) in enumerate(stars.iterrows()):
            delta = scores[:, 0] - scores[:, j]
            rows.append(
                {
                    "sample": sample,
                    "background": background,
                    "max_blend_ppm": 1e6
                    * max(np.array(throughput)[:, j])
                    * 10 ** (-0.4 * (star.mag - stars.mag.iloc[0]))
                    if j
                    else np.nan,
                    "tic": tic,
                    "sep_arcsec": star.separation,
                    "Tmag": star.mag,
                    "events": len(use),
                    "target_advantage": delta.sum(),
                    "target_wins": sum(delta > 0),
                    "injected_choice": stars.index[injected[j].argmax()],
                }
            )
    return pd.DataFrame(rows)


def run():
    stars = neighbors()
    print(stars.round(3).to_string())
    events = []
    images = []
    for sector in SECTORS:
        rows, img = extract(sector, stars)
        events.extend(rows)
        images.extend(img)
    df = pd.DataFrame(events)
    summary = combine(df)
    loc = pd.concat([location(images, stars, mode) for mode in ("constant", "columns")])
    print(summary[summary.series == "corrected"].round(2).to_string(index=False))
    print(loc[loc["sample"] == "isolated_c"].round(2).to_string(index=False))
    for k, a in [("events", df), ("transits", summary), ("pixels", loc)]:
        a.to_csv("toi669_" + k + ".csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
