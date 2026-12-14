"""Search Gaia 1D windows for a faint off-center source rotating with scan angle."""

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from imaging.profiles import SID
from imaging.windows import WORK

ANGLES = np.arange(0, 360, 5)
RADII = np.array([175, 200, 250, 300, 350, 400, 450, 500, 550, 600, 650, 700, 750])


def read(extra_ids=()):
    z = pd.read_csv(WORK / "scan3.csv", index_col=0)
    ids = z[
        (z.n >= 45)
        & (z.ruwe < 1.25)
        & (z.mp == 0)
        & (z.mag < 15.2)
        & z.color.between(0.35, 1.3)
    ].index
    table = pd.read_parquet(WORK / "raw/field.parquet", filters=[("g_class", "=", 2)])
    table = table[table.source_id.isin(ids.union(extra_ids))]
    for sid, block in table.groupby("source_id"):

        def col(name, block=block):
            return np.stack([r[2:10] for r in block[name]])

        valid = (
            (col("ccd_proc_flags") == 0)
            & (col("gates") == 0)
            & (col("n_samp_al") == 18)
            & (col("n_samp_ac") == 1)
        )
        hi = np.stack([r[12:20] for r in block.ccd_proc_flags])
        valid &= hi == 0
        cen = -col("sample_pos_al") / col("sample_size_al")
        valid &= (
            np.isfinite(cen + col("scan_pos_angle") + col("background"))
            & (cen > 5)
            & (cen < 12)
        )
        i, j = np.where(valid)
        samples = block.af19_samples.to_numpy()
        x = np.stack([samples[k][l + 1] for k, l in zip(i, j)]).astype(float)
        x -= 12 * 4.42 * col("background")[valid, None]
        x /= x.sum(axis=1)[:, None]
        # Sum a visit's CCD samples only after interpolating to local angular offsets.
        yield (
            sid,
            (
                x,
                cen[valid],
                np.radians(col("scan_pos_angle")[valid]),
                col("sample_size_al")[valid],
                i,
            ),
        )


def interp(x, loc):
    i = np.arange(len(x))
    j = np.floor(loc).astype(int).clip(0, 16)
    return x[i, j] + (loc - j) * (x[i, j + 1] - x[i, j])


def shifted(x, cen, offset, side):
    # Shift a linearly interpolated image onto the detector grid, then
    # interpolate at the projected position or its reflection.
    j = np.floor(offset)
    f = offset - j

    def sample(loc):
        return np.where((loc >= 0) & (loc <= 17), interp(x, loc), 0)

    loc = cen + side * offset - j
    return (1 - f) * sample(loc) + f * sample(loc - 1)


def profiles(data, inject=False):
    x, cen, theta, step, visit = data
    direction = np.cos(theta - np.radians(ANGLES[:36, None])) / step
    groups = np.unique(visit, return_index=True, return_counts=True)
    counts = groups[2]
    cols = np.arange(max(counts))
    indices = (groups[1][:, None] + cols).clip(max=len(cen) - 1)

    def reduce_ccds(values):
        v = np.where(cols < counts[:, None], values[..., indices], np.nan)
        n = np.isfinite(v).sum(-1)
        means = np.nansum(v, axis=-1) / np.maximum(n, 1)
        covered = (n >= 4).sum(axis=-1)
        # A zero placeholder avoids all-NaN median warnings for empty directions.
        means = np.where(n >= 4, means, np.nan)
        means[..., 0] = np.where(covered == 0, 0, means[..., 0])
        med = np.nanmedian(means, axis=-1)
        return np.where(covered >= 8, med, np.nan), covered

    out = []
    coverage = []
    for mas in RADII:
        d = mas * direction
        good = (abs(d) >= 2.75) & (abs(d) <= np.minimum(cen, 17 - cen))
        a = interp(x, cen + d) - interp(x, cen - d)
        a = np.where(good, a, np.nan)
        if inject:
            # Evaluate a shifted copy at both comparison points. Zero extension
            # truncates light at the original CCD boundary. Hold the bright
            # primary fixed. Use both signs of the projected offset.
            offsets = np.vstack([d, -d])
            gain = shifted(x, cen, offsets, 1) - shifted(x, cen, offsets, -1)
            ratios = 10 ** (-0.4 * DM[:, None, None])
            a = (np.vstack([a, -a]) + ratios * gain) / (1 + ratios)
        result, n = reduce_ccds(a)
        out.append(result)
        coverage.append(n)
    return np.array(out), np.array(coverage)


DM = np.arange(2.5, 7.01, 0.1)


def catalog_test(threshold):
    stars = pd.read_csv(WORK / "raw/near.csv")
    scanned = pd.read_csv(WORK / "scan3.csv", index_col=0)
    coord = SkyCoord(stars.ra, stars.dec, unit="deg")
    i, j, dist, _ = coord.search_around_sky(coord, 750 * u.mas)
    mag = stars.phot_g_mean_mag.to_numpy()
    keep = (
        (dist.mas >= 150)
        & (mag[i] < mag[j])
        & stars.source_id.isin(scanned.index).to_numpy()[i]
    )
    i, j = i[keep], j[keep]
    pairs = pd.DataFrame(
        {
            "source_id": stars.source_id.to_numpy()[i],
            "mas": dist.mas[keep],
            "dm": mag[j] - mag[i],
            "pa": coord[i].position_angle(coord[j]).deg,
        }
    )
    scores = {
        sid: profiles(d)[0]
        for sid, d in read(pairs.source_id)
        if sid in set(pairs.source_id)
    }
    checks = []
    for row in pairs.itertuples():
        k = abs(RADII - row.mas).argmin()
        v = scores[row.source_id][k]
        peak = np.nanargmax(abs(v))
        angle = ANGLES[peak] + 180 * (v[peak] < 0)
        checks.append(
            (
                abs(v[peak]) / threshold[k],
                angle,
                abs((angle - row.pa + 180) % 360 - 180),
            )
        )
    pairs[["ratio", "found_angle", "angle_error"]] = checks
    print("catalog pairs above threshold", sum(pairs.ratio > 1), "of", len(pairs))
    pairs.to_csv(WORK / "catalog_pairs.csv", index=False)


if __name__ == "__main__":
    values = {}
    for sid, data in read():
        values[sid], n = profiles(data)
        if sid == SID:
            target = data
            coverage = n
    t = values.pop(SID)
    ref = np.stack(list(values.values()))
    print(
        "controls",
        len(ref),
        "target windows",
        len(target[0]),
        "visits",
        len(np.unique(target[-1])),
    )
    # Compare each radius with the largest absolute excursion in the reference
    # stars across the same set of position angles.
    peaks = np.nanmax(abs(ref), axis=-1)
    threshold = np.nanmax(peaks, axis=0)
    catalog_test(threshold)
    target_score = np.nanmax(abs(t), axis=1)
    grid, _ = profiles(target, True)
    hits = (grid > threshold[:, None, None]).sum(axis=-1)
    rows = []
    for i, mas in enumerate(RADII):
        higher = np.sum(peaks[:, i] >= target_score[i])
        for dm, k in zip(DM, hits[i]):
            rows.append(
                (
                    mas,
                    round(dm, 1),
                    k,
                    72,
                    coverage[i].min(),
                    coverage[i].max(),
                    target_score[i],
                    threshold[i],
                    higher,
                )
            )
    table = pd.DataFrame(
        rows,
        columns=[
            "mas",
            "dm",
            "hits",
            "angles",
            "min_visits",
            "max_visits",
            "score",
            "threshold",
            "higher",
        ],
    )
    table.to_csv(WORK / "projected.csv", index=False)
    print(table.query("hits>=.95*angles").groupby("mas").tail(1).to_string(index=False))
