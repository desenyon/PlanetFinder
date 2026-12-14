"""Test the HD 189733 prediction on independent CHEOPS visits, without adjusting phase."""

import csv

import numpy as np
import pandas as pd
from astropy.io import fits
from legacy_transit import LEVEL, TRIAL, B, phase
from toi669_inputs import check, raw, shape

MAIN = [1521999, 1529382, 1563882]
EXTRA = 1565744
SECONDARY = (B[0], B[1] + B[0] / 2, B[2])


def visits():
    out = {}
    coverage = []
    with open("hd189733_cheops.tsv") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            check(row)
            path = raw / row["file"]
            d, h = fits.getdata(path, 1, header=True)
            obs = h["OBSID"]
            assert obs not in out and h["TARGNAME"] == "HD 189733"
            assert (
                abs(h["RA_TARG"] - 300.1821) < 0.001
                and abs(h["DEC_TARG"] - 22.7108) < 0.001
            )
            assert h["TIMESYS"] == "TT" and "barycentric" in h.comments["TTYPE3"]
            t = d["BJD_TIME"].astype(float) - 2457000
            assert (
                np.all(np.diff(t) > 0)
                and np.max(abs(t + 56999.5 - d["MJD_TIME"])) < 0.01
            )
            y, err, roll, bg = [
                d[k].astype(float)
                for k in ["FLUX", "FLUXERR", "ROLL_ANGLE", "BACKGROUND"]
            ]
            good = (
                (d["STATUS"] == 0)
                & (d["EVENT"] == 0)
                & (y > 0)
                & (err > 0)
                & np.isfinite(y + err + roll + bg)
            )
            keep = good & (abs(phase(t, B)) > 1.6)
            z = shape(t, TRIAL)
            hit = z > 0
            coverage.append(
                {
                    "obs": obs,
                    "start": t[0],
                    "end": t[-1],
                    "frames": len(t),
                    "good": sum(good),
                    "known_window": sum(good & ~keep),
                    "inside": sum(hit),
                    "retained": sum(keep & hit),
                }
            )
            out[obs] = (
                t[0],
                t[keep],
                y[keep],
                err[keep],
                np.deg2rad(roll[keep]),
                bg[keep],
            )
    cover = pd.DataFrame(coverage)
    assert len(out) == 17 and set(cover.query("inside>0").obs) == set(MAIN + [EXTRA])
    assert set(cover.query("inside>0 and known_window==0").obs) == set(MAIN)
    cover.to_csv("legacy34_coverage.csv", index=False, float_format="%.12g")
    return out


def measure(inputs, center, mode):
    start, t, y, err, r, bg = inputs
    dt = (t - center) * 24
    z = shape(t, (TRIAL[0], center, TRIAL[2]))
    if min(sum(z > 0), sum(z == 0)) < 30:
        return None
    x = (t - np.mean(t)) * 24
    cols = [np.ones(len(t)), x, bg - np.median(bg), shape(t, SECONDARY)]
    if mode == "quadratic":
        cols.append(x**2)
    for harm in range(1, 2) if mode == "one_roll" else range(1, 3):
        cols.extend([np.sin(harm * r), np.cos(harm * r)])
    control = np.column_stack(cols)
    scale = np.median(y)
    flux = (y / scale - 1) * 1e6
    sigma = err / scale * 1e6
    design = np.column_stack([control, -z])
    op = np.linalg.pinv(design / sigma[:, None]) / sigma
    beta = op @ flux
    residual = flux - design @ beta
    formal = np.linalg.norm(op[-1] * sigma) * max(1, np.std(residual / sigma))
    blocks = np.floor((t - start) * 1440 / 98.77).astype(int)
    errors = []
    for shift in [0.0, 0.5]:
        group = np.floor((t - start) * 1440 / 98.77 + shift).astype(int)
        pieces = np.bincount(group, weights=residual * op[-1])
        errors.append(np.linalg.norm(pieces) * np.sqrt(len(pieces) / (len(pieces) - 1)))
    added = (y * (1 - z * LEVEL / 1e6) / scale - 1) * 1e6
    gain = (op[-1] @ added - beta[-1]) / LEVEL
    return {
        "samples": len(t),
        "in_samples": sum(z > 0),
        "in_blocks": len(np.unique(blocks[z > 0])),
        "before": sum(dt < -TRIAL[2] / 2),
        "after": sum(dt > TRIAL[2] / 2),
        "depth_ppm": beta[-1],
        "gain": gain,
        "formal_ppm": formal,
        "cluster_ppm": max(errors),
        "error_ppm": max(formal, *errors),
    }


def run():
    data = visits()
    rows = []
    combined = []
    for mode in ["fixed", "quadratic", "one_roll"]:
        values = []
        for key in MAIN + [EXTRA]:
            visit = data[key]
            start = visit[0]
            center = start - phase(start, TRIAL) / 24
            item = measure(visit, center, mode)
            assert item is not None
            null = []
            for obs, other in data.items():
                if obs in MAIN + [EXTRA] or np.ptp(other[1]) * 24 < 8:
                    continue
                sample = measure(other, other[0] + (center - start), mode)
                if sample is not None:
                    null.append(sample["depth_ppm"])
            item["controls"] = len(null)
            item["control_sd"] = np.std(null, ddof=1) if len(null) >= 3 else np.nan
            if key != EXTRA:
                values.append(item)
            rows.append(dict(mode=mode, obs=key, **item))
        tab = pd.DataFrame(values)
        errors = tab[["error_ppm", "control_sd"]].max(axis=1).to_numpy()
        w = errors**-2
        w /= w.sum()
        y = tab.depth_ppm.to_numpy()
        depth = w @ y
        leave = (depth - w * y) / (1 - w)
        err = np.linalg.norm(w * errors)
        spread = np.std(y, ddof=1) / np.sqrt(len(y))
        combined.append(
            {
                "mode": mode,
                "depth_ppm": depth,
                "error_ppm": max(err, spread),
                "propagated_ppm": err,
                "scatter_ppm": spread,
                "equal_mean": np.mean(y),
                "leave_min": min(leave),
                "leave_max": max(leave),
            }
        )
    for name, records in [("cheops", rows), ("joint", combined)]:
        table = pd.DataFrame(records)
        print(table.round(2).to_string(index=False))
        table.to_csv("legacy34_" + name + ".csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
