"""Test the fixed Keck position in historical Gaia samples under two motions."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from gaia669_images import fetch, selected
from gaia_scan import ANGLES, compute
from nirc2_inputs import frames, load, raw
from nirc2_stack import SCALE
from toi669_feros import TARGET

BASE = Path(__file__).resolve().parents[1] / "measurements"
# Gaia DR3 3777506754255516800, I/355/gaiadr3, east/north in mas per yr and mas.
PM = np.array([9.723, 72.189])
PLX = 7.018


def prediction():
    peak = pd.read_csv(BASE / "nirc2_peak.csv").iloc[0]
    theta = np.deg2rad(peak.detector_angle_deg)
    pixel = np.array([np.cos(theta), np.sin(theta)]) * peak.separation_as / SCALE
    offsets = []
    dates = []
    for r in frames():
        h = fits.getheader(raw / r["koaid"])
        if h["NPIXSAT"] != 0 or "Jcont" in h["FILTER"]:
            continue
        cd = np.array([[h["CD1_1"], h["CD1_2"]], [h["CD2_1"], h["CD2_2"]]])
        offsets.append(cd @ pixel * 3.6e6)
        dates.append(h["MJD-OBS"] + h["ITIME"] / 172800)
    assert len(dates) == 18 and np.ptp(offsets, axis=0).max() < 0.5
    return np.mean(offsets, axis=0), Time(np.mean(dates), format="mjd", scale="utc")


def change(times, reference):
    # Observer parallax of a distant source relative to the nearby primary.
    # The L2 baseline relative to Earth contributes about 0.07 mas.
    dt = (times.tcb.jd - reference.tcb.jd) / 365.25
    ra, dec = TARGET.ra.rad, TARGET.dec.rad
    basis = np.array(
        [
            [-np.sin(ra), np.cos(ra), 0],
            [-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)],
        ]
    )
    observer = get_body_barycentric("earth", times).xyz.to_value("AU").T
    origin = get_body_barycentric("earth", reference).xyz.to_value("AU")
    return -dt[:, None] * PM + PLX * ((observer - origin) @ basis.T)


def align(d, ref, delta):
    # Map the nominal vector to the prescribed relative position on each
    # crossing. Rotated vectors then trace group-wise rotation nulls.
    a = (ref + delta) @ ref / (ref @ ref)
    b = (ref + delta) @ np.array([-ref[1], ref[0]]) / (ref @ ref)
    q = np.array([[a, -b], [b, a]]).transpose(2, 0, 1)
    np.testing.assert_allclose(q @ ref, ref + delta, atol=1.0e-7)
    out = d.copy()
    out["T"] = list(np.stack(d["T"]) @ q)
    return out


def fit(d, ref, delta):
    # Fixed direction, plus 8 offsets on a 25 mas uncertainty circle.
    # Rotate each full trajectory. Only the first location is tested.
    phi = np.deg2rad(ANGLES)
    rotation = np.array(
        [[np.cos(phi), -np.sin(phi)], [np.sin(phi), np.cos(phi)]]
    ).transpose(2, 0, 1)
    shifts = np.vstack([np.zeros(2), 25 * rotation[::3, :, 0]])
    predictions = []
    for shift in shifts:
        pos = ref + shift
        trials = rotation @ pos
        sample = align(d, pos, delta)
        rng = np.random.default_rng(31669)
        parts = [compute(half, trials, 3999, rng) for _, half in sample.groupby("half")]
        # Report single-position scores at the prescribed angle only.
        z = np.array([r[:, 0] for r, _ in parts])
        response = np.array([m[0, 0] for _, m in parts])
        assert np.min(response) > 0
        predictions.append((z, response))
    return predictions


def run():
    load()
    fetch("gaia669_images.tsv")
    d, info = selected()
    assert len(d) == 411 and info["groups"] == 32
    ref, epoch = prediction()
    t = Time(2455197.5, d.time.to_numpy(), format="jd", scale="tcb")
    motions = {"comoving": np.zeros((len(d), 2)), "background": change(t, epoch)}
    print("Keck east and north (mas)", ref, "epoch", epoch.mjd)
    fits_by_key = {k: fit(d, ref, delta) for k, delta in motions.items()}
    # The same random group rotations across both trajectories preserve their
    # correlation. Compare both against a maximum across the two hypotheses.
    joint = np.max([v[0][0].min(axis=0) for v in fits_by_key.values()], axis=0)
    cutoff = np.quantile(joint[1:], 0.99, method="higher")
    table = []
    for key, results in fits_by_key.items():
        dist = np.linalg.norm(ref + motions[key], axis=1)
        score, response = results[0]
        weak = score.min(axis=0)
        row = {
            "model": key,
            "east_mas": ref[0],
            "north_mas": ref[1],
            "min_mas": min(dist),
            "max_mas": max(dist),
            "half_A": score[0, 0],
            "half_B": score[1, 0],
            "score": weak[0],
            "cutoff": cutoff,
            "tail": (1 + sum(joint[1:] >= weak[0])) / len(joint),
            "fixed_ppm": 1.0e6 * max((cutoff - score[:, 0]) / response),
        }
        for ppm in [484, 968, 3000, 6000, 10000]:
            sim = np.array(
                [min(r[:, 0] + ppm * 1.0e-6 * effect) for r, effect in results]
            )
            row[f"score_{ppm}"] = sim[0]
            row[f"recovered_{ppm}"] = sum(sim > cutoff)
        table.append(row)
    out = pd.DataFrame(table)
    print(out.round(4).to_string(index=False))
    out.to_csv("nirc2_gaia.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    run()
