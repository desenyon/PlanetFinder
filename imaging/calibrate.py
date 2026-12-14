"""Estimate the saturated primary flux from nearby unsaturated stars."""

import glob

import asdf
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

SID = 2080067440445173760


def calibrate(tag):
    p = glob.glob("raw/*" + tag.lower() + "*_cal.asdf")[0]
    b = pd.read_csv("raw/field.csv")
    # Approximate epoch propagation from DR4 2017.5 to the Roman visit.
    b["ra"] += 9.27 * b.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(b.dec))
    b["dec"] += 9.27 * b.pmdec.fillna(0) / 3.6e6
    with asdf.open(p) as f:
        a = f["roman"]
        w = a["meta"]["wcs"]
        d = np.asarray(a["data"])
        b["x"], b["y"] = w.invert(b.ra.to_numpy(), b.dec.to_numpy())
        b = b[
            (b.x > 80) & (b.x < d.shape[1] - 80) & (b.y > 80) & (b.y < d.shape[0] - 80)
        ].copy()
        v = np.nan_to_num(d, nan=-1)
        from scipy.ndimage import maximum_filter

        yy, xx = np.where((v == maximum_filter(v, size=7)) & (v > 25))
        tree = cKDTree(np.stack([xx, yy], axis=-1))
        _, idx = tree.query(b[["x", "y"]])
        b["dx"] = xx[idx] - b.x
        b["dy"] = yy[idx] - b.y
        b.to_csv("raw/" + tag + ".csv", index=False)
        target = b[b.source_id == SID].iloc[0]
        i, j = round(target.y), round(target.x)
        region = np.s_[i - 100 : i + 101, j - 100 : j + 101]
        np.savez_compressed(
            "raw/" + tag + ".npz", d=d[region], dq=np.asarray(a["dq"])[region]
        )
    del d, v
    b["nearest"] = cKDTree(b[["x", "y"]]).query(b[["x", "y"]], k=2)[0][:, 1]
    with asdf.open(p) as f:
        a = f["roman"]
        data = np.asarray(a["data"])
        dq = np.asarray(a["dq"])
        y, x = np.mgrid[-16:17, -16:17]
        rows = []
        stamps = []
        for r in b.itertuples():
            if r.source_id != SID and (
                r.nearest < 17
                or not (
                    16 < r.phot_g_mean_mag < 19.5
                    and 0.25 < r.bp_rp < 1.55
                    and r.ruwe < 1.35
                    and np.hypot(r.dx, r.dy) < 1.35
                )
            ):
                continue
            i, j = round(r.y), round(r.x)
            s = data[i - 16 : i + 17, j - 16 : j + 17].astype(float)
            mask = dq[i - 16 : i + 17, j - 16 : j + 17]
            rad = np.hypot(x + j - r.x, y + i - r.y)
            if r.source_id != SID and (
                np.any((mask[rad < 3] & 3) > 0) or np.any(~np.isfinite(s[rad < 4.5]))
            ):
                continue
            bg = np.nanmedian(s[rad > 13])
            s -= bg
            flux = np.nansum(s[rad < 4.5])
            wing = np.nanmedian(s[(rad > 5) & (rad < 9)])
            if wing <= 0 or flux <= 0:
                continue
            rows.append(
                [
                    r.source_id,
                    r.phot_g_mean_mag,
                    r.bp_rp,
                    flux,
                    wing,
                    wing / flux,
                    s[16, 16],
                    r.x - j,
                    r.y - i,
                    bg,
                ]
            )
            stamps.append(s)
    b = pd.DataFrame(
        rows,
        columns=[
            "id",
            "g",
            "color",
            "flux",
            "wing",
            "ratio",
            "central",
            "x",
            "y",
            "bg",
        ],
    )
    b.to_csv("raw/" + tag + "_phot.csv", index=False)
    v = b.query("id!=@SID and 16.2<g<18 and .35<color<1.15")
    v = v[(v.ratio > 0) & (v.ratio < v.ratio.median() * 2)]
    t1 = b[b.id == SID].iloc[0]
    F = t1.wing / v.ratio.median()
    absg = v.flux * 10 ** (0.4 * (v.g - t1.g))
    predicted = np.polyval(np.polyfit(v.color, np.log(absg), 1), t1.color)
    print(
        tag,
        len(b),
        len(v),
        "target wing",
        t1.wing,
        "expected flux",
        F,
        "phot prediction",
        np.exp(predicted),
        "scatter ratio",
        v.ratio.quantile([0.16, 0.5, 0.84]).values,
        flush=True,
    )
    stamps = np.asarray(stamps)[v.index.to_numpy()] / v.flux.to_numpy()[:, None, None]
    print(
        "bright comparison stars",
        v.g.min(),
        v.g.max(),
        np.nanmax(stamps, axis=(1, 2)).mean(),
    )
    np.savez_compressed(
        "raw/" + tag + "_resp.npz",
        flux=F,
        stamps=np.nan_to_num(stamps[:, 10:23, 10:23]),
        x=v.x.values,
        y=v.y.values,
    )


if __name__ == "__main__":
    for name in ("WFI11", "WFI02"):
        calibrate(name)
