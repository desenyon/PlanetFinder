"""Test Gaia shape consistency on the same orbits as the astrometric and APOGEE models."""

from pathlib import Path

import numpy as np
import pandas as pd

import kcompanion as k
from imaging.angles import SID, proj


def setup():
    d = pd.read_csv("target_visits.csv")
    s = pd.read_csv("scan3.csv", index_col=0)
    controls = s[
        (s.index != SID)
        & (s.n >= 45)
        & (s.ruwe < 1.25)
        & (s.mp == 0)
        & (s.mag < 15.2)
        & s.color.between(0.35, 1.3)
    ]
    xy = controls[["c", "s"]].values
    bias = np.median(xy, axis=0)
    threshold = np.linalg.norm(xy - bias, axis=1).max()
    source = s.loc[SID, ["c", "s"]].values - bias
    a = (
        pd.read_parquet(path / "astrometry.parquet")
        .set_index("transit_id")
        .loc[d.transit_id]
    )
    time = (np.stack(a.obs_time_tcb)[:, 4] + a.obs_time_bary_corr.values) / 8.64e13
    dates = k.Time(k.J2010 + time, format="jd", scale="tcb").tdb.jd
    return np.radians(d.theta.values), dates, d.step.values, source, threshold


path = Path("../k4/9412623")


def joint(ecc):
    rng = np.random.default_rng(1618)
    n = 4096
    node, phase = rng.uniform(0, 2 * np.pi, (2, n, 1))
    cosi = rng.uniform(-1, 1, (n, 1))
    sini = np.sqrt(1 - cosi**2)
    peri = rng.uniform(0, 2 * np.pi, (n, 1)) if ecc else 0.0
    cp, sp = np.cos(peri), np.sin(peri)
    theta, d, pix, source, threshold = setup()
    proj2 = proj(theta)
    t, x, y, err = k.astrometry(path / "astrometry.parquet")
    v, z, speed, sigma = k.velocities(path / "visits.tsv")
    sky = k.residual_operator(x, y, err)
    rv = k.residual_operator(z, speed, sigma)
    rows = []
    for q in [0.25, 0.5, 0.7, 0.9, 1.0]:
        beta = q / (1 + q) - q**4 / (1 + q**4)
        for au in [10, 15, 20, 30, 45, 60, 80, 100]:
            omega = 2 * np.pi / 365.25 * np.sqrt(k.MASS * (1 + q) / au**3)

            def motion(times, east, north, omega=omega, au=au):
                a, b, _, _ = k.ellipse((times - k.J2010) * omega + phase, ecc)
                return (
                    au
                    * k.PARALLAX
                    * (
                        (east * np.cos(node) + north * np.sin(node)) * (cp * a - sp * b)
                        + (north * np.cos(node) - east * np.sin(node))
                        * cosi
                        * (sp * a + cp * b)
                    )
                )

            cost = k.penalty(sky, y, motion(t, x[:, 0], x[:, 1]) * beta)
            _, _, da, db = k.ellipse((v - k.J2010) * omega + phase, ecc)
            vel = au * omega * 149597870.7 / 86400 * sini * (sp * da + cp * db)
            cost += k.penalty(rv, speed, vel * beta)
            offset = motion(d, np.sin(theta), np.cos(theta)) / pix

            def power(h, q=q, offset=offset):
                return np.log(
                    np.maximum(
                        1e-10,
                        1
                        - 4
                        * q**4
                        / (1 + q**4) ** 2
                        * np.sin(np.pi * h * offset / 18) ** 2,
                    )
                )

            model = (power(3) - power(1)) @ proj2.T
            shape = np.linalg.norm(source - model, axis=1) > threshold
            rows.append(
                (
                    ecc,
                    q,
                    au,
                    np.mean(cost > 25),
                    np.mean(shape),
                    np.mean(shape | (cost > 25)),
                )
            )
    return pd.DataFrame(rows, columns=["ecc", "q", "au", "motion", "shape", "either"])


if __name__ == "__main__":
    a = pd.concat([joint(0.0), joint(0.6)])
    print(a.query("q==.7 or (q==1 and ecc==0)").round(4).to_string(index=False))
    a.to_csv("joint.csv", index=False)
