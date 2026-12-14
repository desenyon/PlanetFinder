"""Read Gaia DR4 calibrated 2D epoch windows. Coordinates and scales are in mas."""

from pathlib import Path

import numpy as np
import pandas as pd

SID = 5140454049422547200


def read(product):
    d = pd.read_parquet(next(Path("raw").glob("g4_" + product + "_*.parquet")))
    assert d.source_id.eq(SID).all()
    if product == "residual":
        assert len(d) == 1
        return d.iloc[0]
    assert d.transit_id.is_unique and len(d) == 84
    return d.sort_values("transit_id").reset_index(drop=True)


def geometry(im, ast, j):
    # Gaia DR4 Eq. 4.147. The fast index of a Class 0 array is across scan.
    matrix = np.array(
        [
            [im.sample_size_al[j], im.shear_term_al[j]],
            [im.shear_term_ac[j], im.sample_size_ac[j]],
        ],
        dtype=float,
    )
    centroid = np.array([ast.centroid_pos_al[j], ast.calculated_pos_ac[j]])
    start = np.array([im.sample_pos_al[j], im.sample_pos_ac[j]])
    center = np.linalg.solve(matrix, centroid - start)
    theta = np.deg2rad(im.scan_pos_angle[j])
    s, c = np.sin(theta), np.cos(theta)
    # Convert (east, north) offsets to (AL, AC) sample offsets.
    transform = np.linalg.solve(matrix, [[s, c], [-c, s]])
    return center, transform, centroid


def windows():
    return windows_for(read("img"), read("ast"))


def windows_for(images, astro):
    assert (images.transit_id == astro.transit_id).all()
    assert images.g_class.eq(0).all()
    np.testing.assert_allclose(images[["ra0", "dec0"]], astro[["ra0", "dec0"]])
    rows = []
    for n, (im, ast) in enumerate(zip(images.itertuples(), astro.itertuples())):
        for j in range(2, 10):
            if im.n_samp_al[j] != 18 or im.n_samp_ac[j] != 12:
                continue
            if not np.isfinite(im.scan_pos_angle[j]) or not ast.used_by_agis_al[j]:
                continue
            if im.ccd_proc_flags[j] or im.gates[j] > 15:
                continue
            x = im.af19_samples[j - 1].reshape(18, 12).astype(float)
            center, T, centroid = geometry(im, ast, j)
            peak = np.unravel_index(x.argmax(), x.shape)
            delta = np.max(abs(peak - center))
            assert np.isfinite(x).all() and delta < 1
            assert 58 < im.sample_size_al[j] < 60 and 175 < im.sample_size_ac[j] < 178
            w, z = np.rint(center).astype(int)
            full = 6 <= w <= 11 and 3 <= z <= 8
            # Use a fitted local floor rather than assuming a common gate duration.
            edges = np.r_[x[0], x[-1], x[:, 0], x[:, -1]]
            x -= np.percentile(edges, 10)
            total = x.sum()
            assert total > 0
            rows.append(
                {
                    "visit": n,
                    "time": ast.obs_time_tcb[j] / 8.64e13,
                    "j": j,
                    "row": im.ccd_row,
                    "gate": im.gates[j],
                    "T": T,
                    "center": center,
                    "sub": center - [w, z],
                    "x": x / total,
                    "full": full,
                    "delta": delta,
                    "angle": im.scan_pos_angle[j],
                    "centroid": centroid,
                }
            )
    d = pd.DataFrame(rows)
    n_usable = len(d)
    d = d[d.full].sort_values("time").reset_index(drop=True)
    d["group"] = np.cumsum(np.diff(d.time, prepend=d.time.iloc[0]) > 1)
    d["half"] = d.group % 2
    assert d.groupby("visit").group.nunique().max() == 1
    counts = {
        "records": len(images),
        "geometry": np.isfinite(np.stack(images.scan_pos_angle)[:, 2]).sum(),
        "usable": n_usable,
        "complete": len(d),
        "visits": d.visit.nunique(),
        "groups": d.group.nunique(),
        "half_A_visits": d[d.half == 0].visit.nunique(),
        "half_B_visits": d[d.half == 1].visit.nunique(),
        "peak_max_pixels": d.delta.max(),
    }
    return d, counts


def official():
    target = read("residual")
    flux, error, mask = [
        np.stack(target[k]) for k in ("flux_map", "flux_error_map", "segregation_mask")
    ]
    assert flux.shape == error.shape == mask.shape == (102, 102)
    north, east = (np.indices(flux.shape) - 50.5) * 30
    radius = np.hypot(east, north)
    regions = {
        "mask": mask > 0,
        "opposite": mask[::-1, ::-1] > 0,
        "inner": (radius >= 150) & (radius < 525),
    }
    result = []
    for label, zone in regions.items():
        idx = np.unravel_index(np.where(zone, flux, -np.inf).argmax(), flux.shape)
        result.append(
            {
                "region": label,
                "n": zone.sum(),
                "east_mean": east[zone].mean(),
                "north_mean": north[zone].mean(),
                "peak_east": east[idx],
                "peak_north": north[idx],
                "peak_flux": flux[idx],
                "local_error": error[idx],
                "flux_sum": flux[zone].sum(),
            }
        )
    return pd.DataFrame(result)


if __name__ == "__main__":
    d, c = windows()
    print(c)
    print(official())
    print(d.groupby("half").size())
