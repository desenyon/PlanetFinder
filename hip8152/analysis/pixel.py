"""Difference images with independent spacecraft motion regressors and pixel weights."""

from phot import *
from scipy.ndimage import shift
from astropy.wcs import WCS


def frames(star):
    for path in sorted(Path("raw").glob(star + "*tp.fits")):
        with fits.open(path) as f:
            hdr = f[0].header
            a = f[1].data
            t = a["TIME"].astype(float)
            flux = a["FLUX"].astype(float)
            err = a["FLUX_ERR"].astype(float)
            aux = np.stack(
                [a["POS_CORR1"], a["POS_CORR2"], np.nan_to_num(a["FLUX_BKG"][:, 5, 5])],
                1,
            ).astype(float)
            ok = (a["QUALITY"] == 0) & np.isfinite(
                t + flux.sum((1, 2)) + aux.sum(1) + err.sum((1, 2))
            )
            w = WCS(f[2].header)
            center = w.all_world2pix([[hdr["RA_OBJ"], hdr["DEC_OBJ"]]], 0)[0]
            yield (
                hdr["SECTOR"],
                t[ok],
                flux[ok],
                err[ok],
                aux[ok],
                w.pixel_scale_matrix * 3600,
                center,
            )


def score(data, name, star="hip", motion=True):
    phases = hip if star == "hip" else targets
    p, e, h = phases[name]
    s, t, z, err, aux, A, center = data
    ok = np.ones(len(t), bool)
    for other, (po, eo, ho) in phases.items():
        if other != name:
            ok &= abs(phase(t, po, eo)) > 0.75 * ho + 0.75
    cad = np.median(np.diff(t)) * 24
    n = np.rint((t - e) / p)
    x = phase(t, p, e)
    y, xpix = np.indices(z.shape[1:])
    radius = np.hypot(y - center[1], xpix - center[0])
    template = np.maximum(np.median(z[::7], axis=0), 0)
    template *= np.clip(3 - radius, 0, 1)
    template /= template.sum()
    m = np.flatnonzero(ok & (abs(x) < max(5, 2 * h)))
    if not len(m):
        return
    for ij in np.split(m, np.flatnonzero(np.diff(n[m])) + 1):
        xx = x[ij]
        if (
            min(sum(xx < -(0.65 * h + 0.15)), sum(xx > 0.65 * h + 0.15)) * cad < 1
            or sum(abs(xx) < h / 2) * cad < 0.55 * h
        ):
            continue
        shape = np.clip(0.5 + (0.5 * h - abs(xx)) / (0.16 * h), 0, 1)
        extra = aux[ij]
        X = np.column_stack([np.ones(len(xx)), xx])
        if motion:
            X = np.column_stack([X, extra - np.mean(extra, axis=0)])
        v = shape - X @ np.linalg.lstsq(X, shape, rcond=None)[0]
        est = (-v @ z[ij].reshape(len(v), -1) / (v @ v)).reshape(template.shape)
        noise = np.median(err[ij], axis=0) / np.sqrt(v @ v)
        yield s, int(n[ij[0]]), est, noise, template, A, center


def localize(rows):
    # Fit an offset to a common sky position. Use each event's own flux scale
    # via normalizing by sector median target counts before combining.
    grid = np.arange(-60, 61, 2)
    east, north = np.meshgrid(grid, grid)
    coords = np.stack([east.ravel(), north.ravel()])
    out = []
    for s in sorted(set(r[0] for r in rows)):
        group = [r for r in rows if r[0] == s]
        _, _, _, _, tmp, A, center = group[0]
        shifts = np.linalg.solve(A, coords).T
        prf = np.stack(
            [shift(tmp, off[::-1], order=1, mode="constant") for off in shifts]
        ).reshape(len(shifts), -1)
        for _, n, est, sig, _, _, _ in group:
            y = est.ravel()
            w = 1 / sig.ravel() ** 2
            # remove an unknown flat background per window
            b = prf @ w
            sc = prf @ (w * (y - np.average(y, weights=w)))
            info = (prf * prf) @ w - b * b / sum(w)
            out.append((s, n, sc, info))
    return coords, out


def peak(coords, est, exclude=()):
    d = [r for r in est if r[0] not in exclude]
    sc = np.sum([r[2] for r in d], axis=0)
    info = np.sum([r[3] for r in d], axis=0)
    z = sc / np.sqrt(info)
    m = z.argmax()
    return [*coords[:, m], z[m], z[len(z) // 2]]


if __name__ == "__main__":
    result = []
    for star, names in [
        ("hip", ["short", "b", "c"]),
        ("5034", ["inner", "outer", "listed"]),
    ]:
        blocks = list(frames(star))
        for name in names:
            for motion in [True, False]:
                rows = [r for block in blocks for r in score(block, name, star, motion)]
                coords, est = localize(rows)
                for exclude in [()] + [(s,) for s in sorted(set(r[0] for r in rows))]:
                    result.append(
                        [
                            star,
                            name,
                            motion,
                            exclude[0] if exclude else 0,
                            *peak(coords, est, exclude),
                        ]
                    )
                print(
                    star,
                    name,
                    motion,
                    len(rows),
                    np.round(peak(coords, est), 2),
                    np.round(peak(coords, est, [blocks[0][0]]), 2),
                    flush=True,
                )
        del blocks
    pd.DataFrame(
        result,
        columns=["star", "key", "motion", "omit", "east", "north", "peak", "target"],
    ).to_csv("pixels.csv", index=False)
