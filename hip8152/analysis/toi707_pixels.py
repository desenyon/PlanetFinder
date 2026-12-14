"""Compare signed TESS difference images to the registered PRF and Gaia neighbors."""

import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import least_squares
from spacecraft_fetch import get, tap
from toi669_inputs import check, raw
from toi707_events import windows
from toi707_inputs import CLOCK, TIC, acquire, load

GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
QUERY = "select top 2000 source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp,ruwe from gaiadr3.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',98.72958333,-67.537275,0.04))"
HOST = 5280307324275126016


def near():
    get({"gaia707": tap(GAIA, QUERY)})
    a = pd.read_csv(raw / "gaia707").set_index("source_id")
    assert len(a) < 2000
    origin = SkyCoord(a.loc[HOST].ra, a.loc[HOST].dec, unit="deg")
    east, north = origin.spherical_offsets_to(SkyCoord(a.ra, a.dec, unit="deg"))
    a["east"] = east.arcsec
    a["north"] = north.arcsec
    a["sep"] = np.hypot(a.east, a.north)
    a["ratio_ppm"] = 1e6 * 10 ** (
        -0.4 * (a.phot_g_mean_mag - a.loc[HOST].phot_g_mean_mag)
    )
    return a[a.sep < 25].sort_values("sep")


def grids():
    with Path(__file__).resolve().with_name("toi707_prf.tsv").open() as stream:
        pins = list(csv.DictReader(stream, delimiter="\t"))
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(check, pins))
    result = {}
    for pin in pins:
        name = pin["file"]
        cam, ccd = name.split("-")[2:4]
        img, h = fits.getdata(raw / name, header=True)
        assert img.shape == (117, 117) and h["NSAMP"] == 9
        result.setdefault((name[:8], int(cam), int(ccd)), {})[
            h["CCD_CREF"], h["CCD_RREF"]
        ] = img
    return result


def pair(q, items):
    arr = sorted(set(items))
    i = np.clip(np.searchsorted(arr, q), 1, len(arr) - 1)
    lo, hi = arr[i - 1 : i + 1]
    w = np.clip((q - lo) / (hi - lo), 0, 1)
    return [(lo, 1 - w), (hi, w)]


def profile(h, reference, models):
    hdr = h[0].header
    sector = hdr["SECTOR"]
    w = WCS(h[2].header)
    center = w.all_world2pix([[98.72958333, -67.537275]], 0)[0]
    A = w.pixel_scale_matrix * 3600
    x, y = center + [h[2].header[k] for k in ["CRVAL1P", "CRVAL2P"]]
    table = models["tess2018" if sector < 4 else "tess2019", hdr["CAMERA"], hdr["CCD"]]
    xs, ys = zip(*table)
    model = spline_filter(
        sum(wx * wy * table[i, j] for i, wx in pair(x, xs) for j, wy in pair(y, ys))
    )
    yy, xx = np.indices(reference.shape)

    def prf(u, v):
        return map_coordinates(
            model, [58 + 9 * (yy - v), 58 + 9 * (xx - u)], prefilter=False, order=3
        )

    def res(par):
        return (reference - par[2] * prf(*par[:2]) - par[3])[reg]

    reg = (np.hypot(xx - center[0], yy - center[1]) <= 3.5) & np.isfinite(reference)
    out = least_squares(res, [*center, np.sum(reference[reg]), 0.0], x_scale="jac")
    assert out.success and out.x[2] > 0 and np.linalg.norm(out.x[:2] - center) < 0.5
    cx, cy, amp, _ = out.x
    r = np.hypot(xx - cx, yy - cy)

    def predict(pos):
        shift = np.linalg.solve(A, np.asarray(pos).T).T
        return np.array([prf(cx + dx, cy + dy) * amp for dx, dy in shift])

    return predict, r, np.linalg.norm(out.fun) / np.linalg.norm(reference[reg])


def pixels(data, files, models, positions):
    groups = {}
    for body in CLOCK:
        for row, use, x, z in windows(data, body):
            if row["accept"]:
                groups.setdefault(row["sector"], []).append((row, use, x, z))
    for sec, events in sorted(groups.items()):
        path = files[sec]
        with fits.open(path.with_name(path.name.replace("_lc.fits", "_tp.fits"))) as h:
            assert h[0].header["TICID"] == TIC and h[0].header["SECTOR"] == sec
            d = h[1].data
            sap = h[2].data & 2 != 0
            ref = np.nanmedian(d["FLUX"][::79].astype(float), axis=0)
            predict, r, rms = profile(h, ref, models)
            templates = predict(positions)
            for row, use, x, z in events:
                assert data.sector.iloc[use].eq(sec).all()
                idx = np.searchsorted(d["CADENCENO"], data.CADENCENO.iloc[use])
                assert np.array_equal(d["CADENCENO"][idx], data.CADENCENO.iloc[use])
                assert np.nanmax(abs(d["TIME"][idx] - data.TIME.iloc[use])) < 1e-6
                f = d["FLUX"][idx].astype(float)
                sig = d["FLUX_ERR"][idx].astype(float)
                pos = np.column_stack(
                    [d[k][idx].astype(float) for k in ("POS_CORR1", "POS_CORR2")]
                )
                ok = (
                    (d["QUALITY"][idx] == 0)
                    & np.isfinite(pos).all(axis=1)
                    & np.isfinite(f[:, sap]).all(axis=1)
                )
                if sum(ok & (z > 0)) < 10:
                    continue
                x, z, f, pos, sig = x[ok], z[ok], f[ok], pos[ok], sig[ok]
                valid = np.isfinite(f + sig).all(axis=0) & (sig > 0).all(axis=0)
                p = pos - np.median(pos, axis=0)
                f = np.nan_to_num(f)
                for mode in ["pointing", "time"]:
                    columns = [np.ones(len(x)), x, x * x]
                    if mode == "pointing":
                        columns.extend(p.T)
                    design = np.column_stack([*columns, -z])
                    inv = np.linalg.pinv(design)
                    op = inv[-1]
                    assert abs(-op @ z - 1) < 1e-6
                    diff = np.einsum("n,nij->ij", op, f)
                    resid = (
                        f.reshape(len(f), -1) - design @ (inv @ f.reshape(len(f), -1))
                    ).reshape(f.shape)
                    err = np.sqrt(np.einsum("n,nij->ij", op**2, sig**2))
                    for phase in [0, 0.5]:
                        block = np.floor(2 * x + phase)
                        pieces = np.array(
                            [
                                np.einsum(
                                    "n,nij->ij", op[block == i], resid[block == i]
                                )
                                for i in np.unique(block)
                            ]
                        )
                        err = np.maximum(err, np.linalg.norm(pieces, axis=0))
                    keep = valid & (r < 3.5) & np.isfinite(err) & (err > 0)
                    weight = 1 / err[keep]

                    def project(a, keep=keep, weight=weight):
                        v = a[..., keep] * weight
                        return v - (v @ weight)[..., None] * weight / (weight @ weight)

                    obs = project(diff)
                    models_sky = project(templates) / 1e6
                    apertures = {}
                    for tag, mask in [
                        ("sap", sap),
                        ("core", r < 1.25),
                        ("wide", r < 3.0),
                    ]:
                        mask = mask & valid
                        baseline = np.median(f[z == 0][:, mask].sum(axis=1))
                        apertures[tag] = diff[mask].sum() / baseline * 1e6
                    yield (
                        dict(
                            body=row["body"],
                            k=row["k"],
                            sector=sec,
                            mode=mode,
                            samples=len(z),
                            inside=sum(z > 0),
                            prf_rms=rms,
                            **apertures,
                        ),
                        models_sky,
                        obs,
                    )


def run():
    files = acquire(True)
    models = grids()
    field = near()
    assert field.index[0] == HOST
    # Include artificial positions to measure precision in the local tangent plane.
    positions = field[["east", "north"]].to_numpy()
    grid = np.arange(-16, 17)
    trial = np.array([(i, j) for i in grid for j in grid])
    coords = np.vstack([positions, trial])
    records = []
    events = {}
    for info, M, y in pixels(load(), files, models, coords):
        counts = M @ y
        precision = np.einsum("ij,ij->i", M, M)
        events.setdefault((info["body"], info["mode"]), []).append(
            (info["sector"], counts, precision, M @ M[0])
        )
        records.append(
            dict(**info, depth=counts[0] / precision[0], error=precision[0] ** -0.5)
        )
    table = pd.DataFrame(records)
    table.to_csv("toi707_pixel_events.csv", index=False, float_format="%.12g")
    rows = []
    for (body, mode), parts in events.items():
        sec, cy, cm, cross = map(np.asarray, zip(*parts))
        for split, select in [
            ("all", sec > 0),
            ("early", sec < 50),
            ("late", sec >= 50),
        ]:
            if sum(select) < 3:
                continue
            norm = cm[select].sum(axis=0)
            num = cy[select].sum(axis=0)
            depth = num / norm
            score = np.maximum(num, 0) ** 2 / norm
            best = len(field) + np.argmax(score[len(field) :])
            gain = cross[select].sum(axis=0) / norm
            table_sub = table[
                (table.body == body)
                & (table["mode"] == mode)
                & table.sector.isin(sec[select])
            ]
            w = 1 / table_sub.error**2
            n_sectors = len(np.unique(sec[select]))
            e = table_sub.depth.to_numpy() - depth[0]
            grouped = (
                pd.Series(e * w.to_numpy() / sum(w))
                .groupby(table_sub.sector.to_numpy())
                .sum()
            )
            sigma = max(
                1 / np.sqrt(norm[0]),
                np.linalg.norm(grouped) * np.sqrt(n_sectors / (n_sectors - 1)),
            )
            # Bootstrap whole sectors to preserve visits observed together.
            rng = np.random.default_rng(3917)
            idx, ids = np.unique(sec[select], return_inverse=True)
            weights = rng.multinomial(len(idx), np.ones(len(idx)) / len(idx), size=1000)
            numerator = weights[:, ids] @ cy[select]
            denominator = weights[:, ids] @ cm[select]
            picks = len(field) + np.argmax(
                (np.maximum(numerator, 0) ** 2 / denominator)[:, len(field) :], axis=1
            )
            for j, name in enumerate(field.index):
                result = {
                    "body": body,
                    "mode": mode,
                    "sample": split,
                    "source": name,
                    "events": sum(select),
                    "sectors": n_sectors,
                    "east": positions[j, 0],
                    "north": positions[j, 1],
                    "ratio": field.loc[name, "ratio_ppm"],
                    "model_depth": depth[j],
                    "host_error": sigma,
                    "host_advantage": score[0] - score[j],
                    "best_east": coords[best, 0],
                    "best_north": coords[best, 1],
                    "boot_radius95": np.percentile(
                        np.linalg.norm(coords[picks] - coords[best], axis=1), 95
                    ),
                    "gain": gain[j],
                }
                for key in ["core", "sap", "wide"]:
                    result[key] = np.average(table_sub[key], weights=w)
                rows.append(result)
    out = pd.DataFrame(rows)
    print(
        out[(out.source == HOST) & (out["mode"] == "pointing")]
        .drop(columns=["source", "east", "north", "ratio", "gain", "host_advantage"])
        .round(2)
        .to_string(index=False)
    )
    out.to_csv("toi707_position.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    run()
